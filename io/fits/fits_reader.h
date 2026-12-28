/** @file
 * Read trajectories from FITS tables. Frames are read on request.
 */
#pragma once

#include "core/simulation/recording/record_validation.h"
#include "core/simulation/trajectory/trajectory.h"
#include "fits_file.h"
#include "fits_settings.h"
#include "fits_table.h"
#include "io/namespaces.h"
#include "io/run_fields.h"
#include "io/tables/file_units.h"
#include "io/tables/number_columns.h"
#include "math/throw_if.h"

#include <algorithm>
#include <array>
#include <cstddef>
#include <cstdint>
#include <filesystem>
#include <format>
#include <functional>
#include <memory>
#include <optional>
#include <ranges>
#include <span>
#include <stdexcept>
#include <string>
#include <string_view>
#include <type_traits>
#include <utility>
#include <vector>

namespace io::detail
{
/** An open FITS file with the table TRAJECTORY, and with the settings of the run if it has them. */
template <math::floating_point R> class fits_reader
{
    using chunk_type = nbody::detail::chunk_type<R>;

  public:
    struct frame_type
    {
        R time;
        astro::vec3_soa<R> positions;
        std::optional<astro::vec3_soa<R>> velocities;
    };

  private:
    fits_file file_;
    const elefits::BintableColumns *columns_ = nullptr;
    std::vector<elefits::ColumnKey> keys_; /**< The columns of names() by position, because names ignore case. */
    std::vector<particle::particle_id> ids_;
    std::size_t frames_ = 0;
    std::size_t number_size_ = 0;
    bool velocities_ = false;
    std::optional<nbody::run_metadata<R>> metadata_;
    nbody::diagnostic_history<R> diagnostics_;
    std::optional<astro::unit_system> units_;      /**< Only without settings, which have their own. */
    std::vector<std::function<R(R)>> conversions_; /**< One for each column of names(), or empty. */

    /** Time, position and velocity, in the order in which they are read. */
    [[nodiscard]] std::vector<std::string_view> names() const
    {
        std::vector result{table_schema::time};
        result.append_range(table_schema::position);
        if (velocities_)
        {
            result.append_range(table_schema::velocity);
        }
        return result;
    }

    /** Check the shape and the number type. Reading doubles into floats could merge two times. */
    void open_trajectory()
    {
        const elefits::BintableHdu &hdu = file_.table(fits_schema::trajectory);
        columns_ = &hdu.columns();
        const fits_table labels(file_, fits_schema::trajectory);
        velocities_ =
            std::ranges::any_of(table_schema::velocity, [&](auto name) { return labels.find(name).has_value(); });
        frames_ = static_cast<std::size_t>(columns_->read_row_count());
        for (const auto name : names())
        {
            const auto index = labels.require(name);
            const auto &key = keys_.emplace_back(static_cast<long>(index));
            const auto format =
                without_padding(hdu.header().parse<std::string>(std::format("TFORM{}", index + 1)).value);
            const auto width = name == table_schema::time ? 1 : ids_.size();
            const bool is_float = format.ends_with('E');
            if (!is_float && !format.ends_with('D'))
            {
                labels.fail("Expected floating-point numbers", index);
            }
            const auto size = is_float ? sizeof(float) : sizeof(double);
            astro::throw_if(size > sizeof(R), "Incompatible trajectory precision");
            number_size_ = std::max(number_size_, size);
            if (std::cmp_not_equal(columns_->template read_info<R>(key).repeat_count(), width))
            {
                labels.fail(std::format("Expected {} numbers in each row", width), index);
            }
        }
    }

    /** A table of another program names its own units, exactly as a CSV file does. */
    void read_units()
    {
        const fits_table labels(file_, fits_schema::trajectory);
        check_labels(labels, table_schema::trajectory_columns);
        units_ = trajectory_units(labels);
        const auto add = [&](const auto &axes) {
            for (const auto &axis : axes)
            {
                conversions_.push_back(axis.to_batch);
            }
        };
        add(std::array{make_column<R>(labels, labels.require(table_schema::time), *units_, time_conversion)});
        add(make_axes<R>(labels, table_schema::position, *units_, length_conversion));
        if (velocities_)
        {
            add(make_axes<R>(labels, table_schema::velocity, *units_, velocity_conversion));
        }
    }

    void read_diagnostics(const nbody::diagnostic_options &options)
    {
        if (!options.save_every || !file_.has(fits_schema::diagnostics))
        {
            return;
        }
        const auto &columns = file_.table(fits_schema::diagnostics).columns();
        const auto read = [&]<class T>(bool selected, std::string_view name, std::type_identity<T>) {
            return selected ? columns.template read<T>(fits_name(name)).container() : std::vector<T>{};
        };
        const auto times = read(true, table_schema::time, std::type_identity<R>{});
        const auto steps = read(options.timesteps, table_schema::timestep, std::type_identity<R>{});
        const auto evaluations =
            read(options.evaluations, table_schema::evaluations, std::type_identity<std::uint64_t>{});
        const auto rejections = read(options.rejections, table_schema::rejections, std::type_identity<std::uint64_t>{});
        const auto value = [](const auto &column, std::size_t i) { return column.empty() ? 0 : column.at(i); };
        for (std::size_t i = 0; i < times.size(); ++i)
        {
            diagnostics_.append(times[i], value(steps, i),
                                {.rejected = value(rejections, i), .evaluations = value(evaluations, i)}, options);
        }
    }

    /** Join the settings with the particles, which have a table of their own. */
    void read_settings(fits_particles<R> &particles)
    {
        nbody::run_settings<R> settings{};
        nbody::run_metadata<R> run{};
        const auto &columns = file_.table(fits_schema::run).columns();
        const auto version = columns.has(fits_schema::format_version)
                                 ? columns.template read<std::uint64_t>(fits_schema::format_version)(0)
                                 : 0;
        astro::throw_if(version != fits_schema::current_version, "Unsupported version of the FITS format");
        const auto group = [&](std::string_view name) { return fits_setting_reader{columns, name}; };
        visit_run_fields(group, settings, run);

        const auto id = particles.require(table_schema::id);
        const auto name = particles.require(table_schema::name);
        const auto mass = particles.require(table_schema::mass);
        const auto radius = particles.require(table_schema::radius);
        while (particles.next())
        {
            settings.particles.push_back({.id = read_id(particles, id),
                                          .name = std::string(particles.text(name)),
                                          .mass = read_plain_number<R>(particles, mass),
                                          .radius = read_plain_number<R>(particles, radius)});
        }
        nbody::detail::check_settings(settings);
        read_diagnostics(settings.diagnostics);
        run.settings = std::make_shared<const nbody::run_settings<R>>(std::move(settings));
        nbody::detail::check_recorded_run(run, frames_, velocities_, diagnostics_.times.size());
        metadata_ = std::move(run);
    }

    void read_ids()
    {
        fits_particles<R> particles(file_);
        const auto id = particles.require(table_schema::id);
        while (particles.next())
        {
            ids_.push_back(read_id(particles, id));
        }
        (void)nbody::detail::build_slot_index(std::span<const particle::particle_id>(ids_));
    }

    /** Read consecutive frames straight into their arrays. */
    [[nodiscard]] chunk_type batch(std::size_t offset, std::size_t rows) const
    {
        chunk_type chunk;
        auto &[times, positions, velocities] = chunk;
        std::vector<elefits::PtrColumn<R>> targets;
        const auto add = [&](std::string_view name, std::size_t width, std::vector<R> &numbers) {
            numbers.resize(rows * width);
            const elefits::ColumnInfo<R> info(fits_name(name), "", static_cast<long>(width));
            targets.push_back(elefits::make_column(info, static_cast<long>(rows), numbers.data()));
        };
        const auto add_axes = [&](const auto &names, astro::vec3_soa<R> &vectors) {
            add(names[0], ids_.size(), vectors.x);
            add(names[1], ids_.size(), vectors.y);
            add(names[2], ids_.size(), vectors.z);
        };
        add(table_schema::time, 1, times);
        add_axes(table_schema::position, positions);
        if (velocities_)
        {
            add_axes(table_schema::velocity, velocities);
        }
        columns_->read_n_segments_to(elefits::FileMemSegments(static_cast<long>(offset)), keys_, targets);
        for (std::size_t i = 0; i < conversions_.size(); ++i)
        {
            std::ranges::transform(targets[i], targets[i].begin(), conversions_[i]);
        }
        return chunk;
    }

  public:
    explicit fits_reader(const std::filesystem::path &path) : file_(fits_file::open(path))
    {
        read_ids();
        open_trajectory();
        if (file_.has(fits_schema::run))
        {
            fits_particles<R> particles(file_);
            read_settings(particles);
        }
        else
        {
            read_units();
        }
    }

    [[nodiscard]] const auto &metadata() const noexcept
    {
        return metadata_;
    }
    [[nodiscard]] std::span<const particle::particle_id> ids() const noexcept
    {
        return ids_;
    }
    [[nodiscard]] bool has_velocities() const noexcept
    {
        return velocities_;
    }
    [[nodiscard]] std::size_t particle_count() const noexcept
    {
        return ids_.size();
    }
    [[nodiscard]] std::size_t frame_count() const noexcept
    {
        return frames_;
    }

    /** Bytes of one stored number. A double reader also opens files that were saved as float. */
    [[nodiscard]] std::size_t number_size() const noexcept
    {
        return number_size_;
    }

    /** Read one frame, counted from zero, without the others. */
    [[nodiscard]] frame_type frame(std::size_t index) const
    {
        nbody::detail::check_frame(index, frames_);
        auto [times, positions, velocities] = batch(index, 1);
        nbody::detail::check_times<R>(times);
        return {times.front(), std::move(positions), velocities_ ? std::optional(std::move(velocities)) : std::nullopt};
    }

    /** Read the complete trajectory. */
    [[nodiscard]] nbody::trajectory<R> read() const
    {
        using access = nbody::detail::trajectory_access;
        nbody::trajectory<R> history(ids_, velocities_);
        const auto capacity = chunk_type::capacity(ids_.size(), velocities_);
        for (std::size_t offset = 0; offset < frames_; offset += capacity)
        {
            access::append(history, batch(offset, std::min(capacity, frames_ - offset)));
        }
        if (metadata_)
        {
            history.set_metadata(*metadata_);
            access::set_diagnostics(history, auto(diagnostics_), history.diagnostic_settings());
        }
        else
        {
            access::set_scales(history, nbody::detail::recording_scales(*units_));
        }
        return history;
    }
};
} // namespace io::detail
