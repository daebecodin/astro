/** @file
 * Write a trajectory with its settings and step data, all at once or frame by frame during a run.
 */
#pragma once

#include "core/simulation/trajectory/trajectory.h"
#include "csv_writer.h"
#include "io/namespaces.h"
#include "io/tables/columns.h"
#include "settings_file.h"
#include "trajectory_writer.h"

#include <cstddef>
#include <filesystem>
#include <memory>
#include <optional>
#include <span>
#include <string>
#include <utility>
#include <vector>

namespace io::detail
{
/** Writes the solver statistics that a run saves between its frames. */
template <math::floating_point R> class diagnostic_rows
{
    text_file file_;
    std::optional<decltype(row_writer(std::declval<std::ostream &>()))> rows_;

    /** One line has the time and the selected columns, in this order. */
    void write_line(const nbody::diagnostic_options &options, std::string time, std::string timestep,
                    std::string evaluations, std::string rejections)
    {
        std::vector fields{std::move(time)};
        const auto add = [&](bool selected, std::string &text) {
            if (selected)
            {
                fields.push_back(std::move(text));
            }
        };
        add(options.timesteps, timestep);
        add(options.evaluations, evaluations);
        add(options.rejections, rejections);
        rows_->write_row(fields);
        file_.check();
    }

  public:
    diagnostic_rows(const std::filesystem::path &path, const nbody::diagnostic_options &options, std::string_view unit)
        : file_(path), rows_(row_writer(file_.stream))
    {
        write_line(options, column_label(table_schema::time, unit), column_label(table_schema::timestep, unit),
                   std::string(table_schema::evaluations), std::string(table_schema::rejections));
    }

    void write(R time, R dt, const nbody::run_counts &counts, const nbody::diagnostic_options &options)
    {
        write_line(options, exact_text(time), exact_text(dt), exact_text(counts.evaluations),
                   exact_text(counts.rejected));
    }

    void close()
    {
        /* The row writer passes on its last lines only when it is destroyed. */
        rows_.reset();
        file_.close();
    }
};

/**
 * A recording destination that writes to CSV files.
 *
 * The frames go to `path` as they arrive. The settings follow when the writer is closed, because they
 * include the counters of the finished run. A trajectory without settings is only the one file.
 */
template <math::floating_point R> class run_writer
{
    std::filesystem::path path_;
    std::shared_ptr<const nbody::run_settings<R>> settings_;
    std::optional<nbody::physical_scales> scales_;
    text_file file_;
    std::vector<particle::particle_id> ids_;
    bool velocities_ = false;
    std::optional<trajectory_rows<R>> frames_;
    std::optional<diagnostic_rows<R>> diagnostics_;
    std::optional<nbody::run_metadata<R>> run_;

    void write_frame(R time, const auto &positions, const auto &velocities)
    {
        frames_->write(time, positions, velocities_ ? &velocities : nullptr);
        file_.check();
    }

  public:
    /** `settings` can be null. The scales then come from the trajectory itself. */
    run_writer(const std::filesystem::path &path, std::shared_ptr<const nbody::run_settings<R>> settings,
               std::optional<nbody::physical_scales> scales = {})
        : path_(path), settings_(std::move(settings)), scales_(settings_ ? settings_->references : std::move(scales)),
          file_(path)
    {
    }

    /* The parts borrow the streams of each other, so the writer stays where it is. */
    run_writer(const run_writer &) = delete;
    run_writer &operator=(const run_writer &) = delete;

    ~run_writer()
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
        const trajectory_layout<R> layout{ids_, velocities, settings_ ? &settings_->particles : nullptr, scales_};
        frames_.emplace(file_.stream, layout);
        if (settings_ && settings_->diagnostics.save_every)
        {
            diagnostics_.emplace(companion_path(path_, csv_schema::diagnostics_file), settings_->diagnostics,
                                 trajectory_symbols(layout).time);
        }
        file_.check();
    }

    void append(R time, const ode::state<R> &state)
    {
        const auto &[positions, velocities] = state;
        write_frame(time, positions, velocities);
    }

    void append_diagnostic(R time, R dt, const nbody::run_counts &counts, const nbody::diagnostic_options &options)
    {
        diagnostics_.value().write(time, dt, counts, options);
    }

    /** Keep the latest summary. close() writes it. */
    void set_metadata(const nbody::run_metadata<R> &run)
    {
        run_ = run;
    }

    /** Write a complete trajectory. Invalid data is refused before the first line. */
    void write(const nbody::trajectory<R> &history)
    {
        const auto &[times, timesteps, evaluations, rejections] = history.diagnostics();
        if (settings_)
        {
            nbody::detail::check_diagnostic_columns(history.diagnostics(), settings_->diagnostics);
            nbody::detail::check_recorded_run(*history.metadata(), history.frame_count(), history.has_velocities(),
                                              times.size());
            set_metadata(*history.metadata());
        }
        initialize(history.ids(), history.has_velocities());
        for (std::size_t i = 0; i < history.frame_count(); ++i)
        {
            const auto &[time, positions, velocities] = history.frame(i);
            write_frame(time, positions, velocities.value_or(positions));
        }
        for (std::size_t i = 0; diagnostics_ && i < times.size(); ++i)
        {
            const auto value = [i](const auto &column) { return column.empty() ? 0 : column[i]; };
            append_diagnostic(times[i], value(timesteps),
                              {.rejected = value(rejections), .evaluations = value(evaluations)},
                              settings_->diagnostics);
        }
    }

    /** Write the settings and report every error that came late. */
    void close()
    {
        if (!file_.stream.is_open())
        {
            return;
        }
        frames_.reset();
        file_.close();
        if (diagnostics_)
        {
            diagnostics_->close();
        }
        if (run_)
        {
            write_run(companion_path(path_, csv_schema::run_file), *run_);
        }
    }

    [[nodiscard]] bool is_open() const
    {
        return file_.stream.is_open() && file_.stream.good();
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
} // namespace io::detail
