/** @file
 * Read a trajectory together with its settings and step data.
 */
#pragma once

#include "core/simulation/trajectory/trajectory.h"
#include "csv_reader.h"
#include "io/files.h"
#include "io/initial_state.h"
#include "io/namespaces.h"
#include "io/tables/columns.h"
#include "io/tables/number_columns.h"
#include "settings_file.h"
#include "trajectory_reader.h"

#include <cstddef>
#include <filesystem>
#include <format>
#include <memory>
#include <optional>
#include <ranges>
#include <span>
#include <stdexcept>
#include <string>
#include <string_view>
#include <utility>
#include <vector>

namespace io::detail
{
/** A file with a time column holds a trajectory. Without one it holds particles. */
[[nodiscard]] inline bool holds_trajectory(const std::filesystem::path &path)
{
    return csv_reader(path).find(table_schema::time).has_value();
}

/** The units that the numbers of a run have. */
template <math::floating_point R> [[nodiscard]] astro::unit_system run_units(const nbody::run_settings<R> &settings)
{
    return settings.references ? settings.references->system() : units::normalized(settings.gravity.G);
}

/** Read the step data. `units` are those of the run. */
template <math::floating_point R>
[[nodiscard]] nbody::diagnostic_history<R> read_diagnostics(const std::filesystem::path &path,
                                                            const nbody::diagnostic_options &options,
                                                            const astro::unit_system &units)
{
    csv_reader file(path);
    check_labels(file, table_schema::diagnostic_columns);
    const auto time_column = [&](std::string_view name) {
        return make_column<R>(file, file.require(name), units, time_conversion);
    };
    const auto column = [&](bool selected, std::string_view name) {
        return selected ? std::optional(file.require(name)) : std::nullopt;
    };
    const auto time = time_column(table_schema::time);
    const auto timestep = options.timesteps ? std::optional(time_column(table_schema::timestep)) : std::nullopt;
    const auto evaluations = column(options.evaluations, table_schema::evaluations);
    const auto rejections = column(options.rejections, table_schema::rejections);
    const auto count = [&](const auto &index) { return index ? read_plain_number<std::size_t>(file, *index) : 0; };

    nbody::diagnostic_history<R> result;
    while (file.next())
    {
        result.append(read_number(file, time), timestep ? read_number(file, *timestep) : R{0},
                      {.rejected = count(rejections), .evaluations = count(evaluations)}, options);
    }
    return result;
}

/**
 * An open trajectory with its settings, if it has any.
 *
 * It keeps the settings and the first frame. Lines have different lengths, so any later frame means
 * reading all lines before it.
 */
template <math::floating_point R> class run_reader
{
  public:
    struct frame_type
    {
        R time;
        astro::vec3_soa<R> positions;
        std::optional<astro::vec3_soa<R>> velocities;
    };

  private:
    std::filesystem::path path_;
    std::filesystem::path run_path_ = companion_path(path_, csv_schema::run_file);
    std::string number_type_;
    std::optional<nbody::run_metadata<R>> metadata_;
    std::optional<astro::unit_system> units_; /**< From the settings, or else from the file. */
    std::vector<particle::particle_id> ids_;
    frame_type first_;

    [[nodiscard]] static frame_type current_frame(const frame_reader<R> &frames)
    {
        const auto &[positions, velocities] = frames.state();
        return {frames.time(), positions, frames.has_velocities() ? std::optional(velocities) : std::nullopt};
    }

    /** Anybody can edit, move or replace one of the files, so say which ones do not match. */
    void require_match(bool same, std::string_view problem) const
    {
        if (!same)
        {
            throw std::invalid_argument(
                std::format("{} and {} do not belong together: {}", path_.string(), run_path_.string(), problem));
        }
    }

    /** Join the settings with the particles, which are in the main file. */
    void read_settings()
    {
        auto [settings, run, type] = read_run<R>(run_path_);
        const auto units = run_units(settings);
        const frame_reader<R> frames(path_, units);
        require_match(frames.has_properties(), "the particles need a name, a mass and a radius");
        require_match(frames.has_velocities() == settings.velocities, "only one of them has velocities");
        settings.particles = frames.particles();
        nbody::detail::check_settings(settings);
        require_match(!settings.initial || frames.time() == run.start_time, "the first time differs");
        run.settings = std::make_shared<const nbody::run_settings<R>>(std::move(settings));
        nbody::detail::check_run(run, run.samples, frames.has_velocities());
        metadata_ = std::move(run);
        number_type_ = std::move(type);
        units_ = units;
        keep_first(frames);
    }

    void keep_first(const frame_reader<R> &frames)
    {
        ids_ = frames.particles() | std::views::transform(&nbody::recorded_particle<R>::id) |
               std::ranges::to<std::vector>();
        first_ = current_frame(frames);
    }

    /** Call `visit(time, state)` for all frames, and compare them with the settings. */
    void for_each_frame(const auto &visit) const
    {
        frame_reader<R> frames(path_, units_);
        std::size_t count = 0;
        do
        {
            visit(frames.time(), frames.state());
            ++count;
        } while (frames.next());
        if (metadata_)
        {
            require_match(count == metadata_->samples, "the number of saved times differs");
            require_match(!metadata_->settings->final || frames.time() == metadata_->end_time, "the last time differs");
        }
    }

    [[nodiscard]] nbody::diagnostic_history<R> diagnostics() const
    {
        const auto &options = metadata_->settings->diagnostics;
        auto result = options.save_every
                          ? read_diagnostics<R>(companion_path(path_, csv_schema::diagnostics_file), options, *units_)
                          : nbody::diagnostic_history<R>{};
        nbody::detail::check_diagnostic_count(*metadata_, result.times.size());
        return result;
    }

  public:
    explicit run_reader(std::filesystem::path path) : path_(std::move(path))
    {
        if (std::filesystem::exists(run_path_))
        {
            read_settings();
        }
        else
        {
            const frame_reader<R> frames(path_);
            units_ = frames.units();
            keep_first(frames);
        }
    }

    /** Throw unless the file has its settings. Reading the frames works without them. */
    void require_settings() const
    {
        if (!metadata_)
        {
            throw std::invalid_argument(std::format("{} holds a trajectory without its settings, because {} is missing",
                                                    path_.string(), run_path_.string()));
        }
    }

    [[nodiscard]] const auto &metadata() const
    {
        return metadata_;
    }
    [[nodiscard]] std::span<const particle::particle_id> ids() const
    {
        return ids_;
    }
    [[nodiscard]] bool has_velocities() const
    {
        return first_.velocities.has_value();
    }

    [[nodiscard]] std::size_t particle_count() const
    {
        return ids_.size();
    }

    /** The number of frames according to the settings. Only read() and check_complete() count them. */
    [[nodiscard]] std::size_t frame_count() const
    {
        require_settings();
        return metadata_->samples;
    }

    /** Bytes of the numbers that the run used. The text itself does not show them. */
    [[nodiscard]] std::size_t number_size() const
    {
        return number_type_ == number_type<float> ? sizeof(float) : sizeof(double);
    }

    /** Read one frame, counted from zero, and all lines before it. */
    [[nodiscard]] frame_type frame(std::size_t index) const
    {
        if (index == 0)
        {
            return first_;
        }
        frame_reader<R> frames(path_, units_);
        frames.move_to(index);
        return current_frame(frames);
    }

    /** Read every line of every file, and throw if something is missing or does not match. */
    void check_complete() const
    {
        for_each_frame([](R, const ode::state<R> &) {});
        (void)diagnostics();
    }

    [[nodiscard]] nbody::trajectory<R> read() const
    {
        nbody::trajectory<R> history(ids_, has_velocities());
        for_each_frame([&](R time, const ode::state<R> &state) { history.append(time, state); });
        if (metadata_)
        {
            history.set_metadata(*metadata_);
            nbody::detail::trajectory_access::set_diagnostics(history, diagnostics(), history.diagnostic_settings());
        }
        else
        {
            nbody::detail::trajectory_access::set_scales(history, nbody::detail::recording_scales(*units_));
        }
        return history;
    }
};
} // namespace io::detail
