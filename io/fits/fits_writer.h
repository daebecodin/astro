/** @file
 * Write particles and trajectories as FITS tables, all at once or frame by frame during a run.
 */
#pragma once

#include "core/cleanup.h"
#include "core/particle/particle_batch.h"
#include "core/simulation/trajectory/trajectory.h"
#include "fits_file.h"
#include "fits_settings.h"
#include "fits_table.h"
#include "io/files.h"
#include "io/namespaces.h"
#include "io/run_fields.h"
#include "io/tables/columns.h"
#include "math/throw_if.h"

#include <algorithm>
#include <array>
#include <cstddef>
#include <cstdint>
#include <filesystem>
#include <memory>
#include <optional>
#include <ranges>
#include <span>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

namespace io
{
struct fits_options
{
    bool overwrite = false;
};

namespace detail
{
/** FITS files always store 64-bit IDs, whatever the width of std::size_t. */
[[nodiscard]] inline std::vector<std::uint64_t> stored_ids(std::span<const particle::particle_id> ids)
{
    return ids | std::views::transform(&particle::particle_id::value) | std::ranges::to<std::vector<std::uint64_t>>();
}

/** Call `visit(name, numbers)` for x, y and z. The names are those of the position or the velocity. */
void for_each_axis(const std::array<std::string_view, 3> &names, const auto &vectors, const auto &visit)
{
    const auto &[x, y, z] = vectors;
    visit(fits_name(names[0]), x);
    visit(fits_name(names[1]), y);
    visit(fits_name(names[2]), z);
}

/** Add the table PARTICLES. All other columns can follow. */
template <math::floating_point R>
[[nodiscard]] const elefits::BintableColumns &append_particles(const fits_file &file,
                                                               std::span<const particle::particle_id> ids,
                                                               const std::vector<std::string> &names,
                                                               const std::vector<R> &masses,
                                                               const std::vector<R> &radii, const unit_symbols &symbols)
{
    return file.get()
        .append_bintable(fits_schema::particles, {}, fits_column(fits_name(table_schema::id), "", 1, stored_ids(ids)),
                         fits_column(fits_name(table_schema::name), names),
                         fits_column(fits_name(table_schema::mass), to_fits_unit(symbols.mass), 1, masses),
                         fits_column(fits_name(table_schema::radius), to_fits_unit(symbols.length), 1, radii))
        .columns();
}

/**
 * Write a batch as a table with one row per particle and the columns of a CSV file.
 *
 * Without the settings of a run, only the units of the columns tell what the numbers mean. The table
 * therefore names all units or none, as a CSV file does.
 */
template <math::floating_point R> void write_particles(fits_file &file, const particle::particle_batch<R> &bodies)
{
    const auto copy = [](const auto &values) { return values | std::ranges::to<std::vector>(); };
    const auto known = symbols_of(bodies.resolved_units());
    const auto symbols = known.mass.empty() ? unit_symbols{} : known;
    const auto &[positions, velocities] = bodies.initial_state();
    constexpr std::size_t row_numbers = 9; /* ID, mass, radius, position and velocity. */
    file.write(bodies.size() * row_numbers * sizeof(double), [&] {
        const auto &columns = append_particles<R>(file, bodies.ids(), copy(bodies.names()), copy(bodies.masses()),
                                                  copy(bodies.radii()), symbols);
        const auto append = [&](std::string_view unit) {
            return [&columns, unit = to_fits_unit(unit)](const std::string &name, const auto &numbers) {
                columns.append(fits_column(name, unit, 1, numbers | std::ranges::to<std::vector<R>>()));
            };
        };
        for_each_axis(table_schema::position, positions, append(symbols.length));
        for_each_axis(table_schema::velocity, velocities, append(symbols.velocity));
    });
}

/**
 * A recording destination that writes to a FITS file.
 *
 * Frames are collected and written in batches, because single rows take 14 times as long. TRAJECTORY is
 * the last table while it grows, since FITS would have to move everything behind it. The step data
 * therefore stays in memory until the end.
 */
template <math::floating_point R> class fits_writer
{
    using chunk_type = nbody::detail::chunk_type<R>;

    std::shared_ptr<const nbody::run_settings<R>> settings_;
    unit_symbols symbols_;
    fits_file file_;
    std::vector<particle::particle_id> ids_;
    bool velocities_ = false;
    chunk_type chunk_;
    const elefits::BintableColumns *run_columns_ = nullptr;
    const elefits::BintableColumns *frame_columns_ = nullptr;
    nbody::diagnostic_history<R> steps_;
    nbody::run_metadata<R> written_; /**< Describes the frames that are in the file. */
    std::optional<nbody::run_metadata<R>> run_;
    bool finished_ = false;

    /** Write or update the only row of the table RUN. */
    void write_run(const nbody::run_metadata<R> &run) const
    {
        const auto group = [&](std::string_view name) { return fits_setting_writer{*run_columns_, name}; };
        visit_run_fields(group, *settings_, run);
    }

    void create_run()
    {
        /* A table needs a first column. This one also lets later versions tell the formats apart. */
        const std::vector version{fits_schema::current_version};
        run_columns_ =
            &file_.get()
                 .append_bintable(fits_schema::run, {}, fits_column(fits_schema::format_version, "", 1, version))
                 .columns();
        write_run(written_);
    }

    void create_trajectory()
    {
        const elefits::ColumnInfo<R> time(fits_name(table_schema::time), to_fits_unit(symbols_.time));
        frame_columns_ = &file_.get().append_bintable_header(fits_schema::trajectory, {}, time).columns();
        const auto add = [&](const auto &names, std::string_view unit) {
            for (const auto name : names)
            {
                frame_columns_->append_null(
                    elefits::ColumnInfo<R>(fits_name(name), to_fits_unit(unit), static_cast<long>(ids_.size())));
            }
        };
        add(table_schema::position, symbols_.length);
        if (velocities_)
        {
            add(table_schema::velocity, symbols_.velocity);
        }
    }

    void write_batch(const chunk_type &chunk)
    {
        const auto &[times, positions, velocities] = chunk;
        std::vector columns{fits_column(fits_name(table_schema::time), "", 1, times)};
        const auto add = [&](const std::string &name, const std::vector<R> &numbers) {
            columns.push_back(fits_column(name, "", ids_.size(), numbers));
        };
        for_each_axis(table_schema::position, positions, add);
        if (velocities_)
        {
            for_each_axis(table_schema::velocity, velocities, add);
        }
        file_.write(times.size() * chunk_type::frame_bytes(ids_.size(), velocities_), [&] {
            frame_columns_->write_n_segments(elefits::FileMemSegments(static_cast<long>(written_.samples)), columns);
            if (written_.samples == 0)
            {
                written_.start_time = times.front();
            }
            written_.end_time = times.back();
            written_.samples += times.size();
            if (settings_)
            {
                /*
                 * If the disk is full later or the program is killed, the frames so far still have settings
                 * that match. The frames have to be in the file before anything there counts them.
                 */
                file_.flush();
                write_run(written_);
            }
        });
    }

    void drain()
    {
        if (!chunk_.times.empty())
        {
            write_batch(chunk_);
            chunk_.clear();
        }
    }

    void write_steps()
    {
        const auto &options = settings_->diagnostics;
        const auto &[times, timesteps, evaluations, rejections] = steps_;
        const auto counts = [](const auto &values) { return values | std::ranges::to<std::vector<std::uint64_t>>(); };
        const auto unit = to_fits_unit(symbols_.time);
        constexpr std::size_t row_numbers = 4;
        file_.write(times.size() * row_numbers * sizeof(double), [&] {
            const auto &columns = file_.get()
                                      .append_bintable(fits_schema::diagnostics, {},
                                                       fits_column(fits_name(table_schema::time), unit, 1, times))
                                      .columns();
            if (options.timesteps)
            {
                columns.append(fits_column(fits_name(table_schema::timestep), unit, 1, timesteps));
            }
            if (options.evaluations)
            {
                columns.append(fits_column(fits_name(table_schema::evaluations), "", 1, counts(evaluations)));
            }
            if (options.rejections)
            {
                columns.append(fits_column(fits_name(table_schema::rejections), "", 1, counts(rejections)));
            }
        });
    }

    void write_tables()
    {
        drain();
        if (settings_)
        {
            file_.write(0, [&] { write_run(run_.value_or(written_)); });
            if (settings_->diagnostics.save_every)
            {
                write_steps();
            }
        }
    }

  public:
    /** `settings` can be null. The scales then come from the trajectory itself. */
    fits_writer(const std::filesystem::path &path, std::shared_ptr<const nbody::run_settings<R>> settings,
                const std::optional<nbody::physical_scales> &scales = {})
        : settings_(std::move(settings)), file_(fits_file::create(path)),
          written_{.settings = settings_, .interrupted = true}
    {
        if (const auto &known = settings_ ? settings_->references : scales)
        {
            symbols_ = symbols_of(known->system());
        }
    }

    /* The columns belong to the file of this object, so it stays where it is. */
    fits_writer(const fits_writer &) = delete;
    fits_writer &operator=(const fits_writer &) = delete;

    ~fits_writer()
    {
        try
        {
            close();
        }
        catch (...)
        { /* An explicit close() reports the problem. */
        }
    }

    void initialize(std::span<const particle::particle_id> ids, bool velocities)
    {
        ids_.assign_range(ids);
        velocities_ = velocities;
        file_.write(settings_ ? settings_bytes(*settings_) : ids.size() * sizeof(std::uint64_t), [&] {
            if (settings_)
            {
                const auto column = [&](auto member) {
                    return settings_->particles | std::views::transform(member) | std::ranges::to<std::vector>();
                };
                using body = nbody::recorded_particle<R>;
                (void)append_particles<R>(file_, ids_, column(&body::name), column(&body::mass), column(&body::radius),
                                          symbols_);
                create_run();
            }
            else
            {
                file_.get().append_bintable(fits_schema::particles, {},
                                            fits_column(fits_name(table_schema::id), "", 1, stored_ids(ids_)));
            }
            create_trajectory();
        });
    }

    void append(R time, const ode::state<R> &state)
    {
        const auto capacity = chunk_type::capacity(ids_.size(), velocities_);
        if (!chunk_.times.capacity())
        {
            chunk_.reserve(capacity, ids_.size(), velocities_);
        }
        chunk_.append(time, state, velocities_);
        if (chunk_.times.size() == capacity)
        {
            drain();
        }
    }

    void append_diagnostic(R time, R dt, const nbody::run_counts &counts, const nbody::diagnostic_options &options)
    {
        steps_.append(time, dt, counts, options);
    }

    /** Keep the latest summary. close() writes it. */
    void set_metadata(const nbody::run_metadata<R> &run)
    {
        run_ = run;
    }

    /** Write a complete trajectory. Invalid data is refused before the first row. */
    void write(const nbody::trajectory<R> &history)
    {
        if (settings_)
        {
            steps_ = history.diagnostics();
            nbody::detail::check_diagnostic_columns(steps_, settings_->diagnostics);
            nbody::detail::check_recorded_run(*history.metadata(), history.frame_count(), history.has_velocities(),
                                              steps_.times.size());
            set_metadata(*history.metadata());
        }
        initialize(history.ids(), history.has_velocities());
        for (const auto &chunk : nbody::detail::trajectory_access::chunks(history))
        {
            write_batch(chunk);
        }
    }

    /** Write what is still in memory and report every error that came late. */
    void close()
    {
        if (!is_open())
        {
            return;
        }
        /* After a failure the destructor calls this again, and then only closes the file. */
        if (frame_columns_ && !std::exchange(finished_, true))
        {
            write_tables();
        }
        file_.close();
    }

    [[nodiscard]] bool is_open() const
    {
        return file_.is_open();
    }
    [[nodiscard]] std::span<const particle::particle_id> ids() const
    {
        return ids_;
    }
    [[nodiscard]] bool has_velocities() const
    {
        return velocities_;
    }
};

/**
 * Let `write(path)` create the file under a temporary name.
 *
 * A failure leaves no partial file behind, and an existing file stays as it was. `bytes` is about the
 * size of the file, which is checked before anything is created.
 */
void save_fits(const std::filesystem::path &path, fits_options options, std::uintmax_t bytes, const auto &write)
{
    const unfinished_file file(path, options.overwrite);
    check_new_file(file.path(), bytes, false);
    const auto save = [&] {
        write(file.path());
        file.finish();
    };
    astro::detail::cleanup_on_failure(save, [&] { file.remove(); });
}
} // namespace detail
} // namespace io
