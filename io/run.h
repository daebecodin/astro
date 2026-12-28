/** @file
 * Run a simulation into a file, or find out that the file already holds the same run.
 *
 * Nothing here depends on a file format. A format supplies one function that opens a saved run and one
 * that creates a new file.
 */
#pragma once

#include "core/cleanup.h"
#include "core/simulation/simulation.h"
#include "files.h"
#include "io/namespaces.h"
#include "io/text.h"
#include "math/throw_if.h"

#include <cstddef>
#include <filesystem>
#include <format>
#include <memory>
#include <stdexcept>
#include <string_view>
#include <utility>
#include <vector>

namespace io::detail
{
/** A file that was opened for reading and can show its run settings and single frames. */
template <class File>
concept saved_run = requires(const File &file, std::size_t index) {
    file.metadata()->settings;
    file.has_velocities();
    file.frame_count();
    file.ids();
    file.frame(index).positions;
};

/** The requested run in simulation units. Making one checks the request before any file is touched. */
template <math::floating_point R> struct run_plan
{
    nbody::recorder<R> capture;
    std::shared_ptr<const nbody::run_settings<R>> settings;
    ode::endpoint endpoint;
    R target;
};

/**
 * Require a complete first frame: every particle with its position and velocity.
 *
 * A file without it could neither restart the run nor show later that it holds the same one.
 */
inline void check_complete_start(const nbody::run_options &sampling, bool every_particle)
{
    astro::throw_if(!sampling.initial || !sampling.save_velocities || !every_particle,
                    "A run into a file needs its complete start: the initial frame, velocities and every particle");
}

template <math::floating_point R, class Solver>
[[nodiscard]] run_plan<R> plan_run(const nbody::simulation<R, Solver> &sim, astro::time_input duration,
                                   nbody::run_options sampling)
{
    const auto target = ode::detail::target_time(sim.time(), sim.system().time_value(duration));
    /* A recorder accepts no endpoint, because it does not know the duration. */
    const auto endpoint = std::exchange(sampling.endpoint, {}).value_or(ode::endpoint::exact);
    nbody::detail::resolve_endpoint<R, Solver>(endpoint);
    nbody::recorder<R> capture(std::move(sampling));
    capture.initialize(sim.system());
    check_complete_start(capture.options(), capture.ids().size() == sim.system().particles().size());
    auto settings = nbody::detail::make_run_settings(sim.system(), sim.solver(), capture);
    return {std::move(capture), std::make_shared<const nbody::run_settings<R>>(std::move(settings)), endpoint, target};
}

/** Where a fixed method stops if it takes full steps only. This repeats the additions of the solver. */
template <math::floating_point R> [[nodiscard]] R last_full_step(R time, R dt, R target, ode::endpoint policy)
{
    while (time < target && !ode::detail::stop_before_step(time, dt, target, policy))
    {
        time = ode::detail::next_time(time, dt);
    }
    return time;
}

/**
 * Check that a saved run stops where the requested one would.
 *
 * An exact end is compared with the solvers' own roundoff rule, because a run of full steps can miss
 * its target by accumulated roundoff. That rule needs a step. The configured first step is unsuitable:
 * it can exceed the whole run, and very different durations would then look equal. The average step
 * cannot.
 */
template <math::floating_point R>
[[nodiscard]] bool ends_as_planned(const nbody::run_metadata<R> &run, const run_plan<R> &plan)
{
    if (plan.endpoint != ode::endpoint::exact)
    {
        return run.end_time == last_full_step(run.start_time, run.settings->initial_dt, plan.target, plan.endpoint);
    }
    if (run.counts.accepted == 0)
    {
        return false;
    }
    const auto average_step = (run.end_time - run.start_time) / static_cast<R>(run.counts.accepted);
    return ode::detail::solve_done(run.end_time, average_step, plan.target);
}

/** Compare the saved start with the current state. A file can list its particles in another order. */
template <math::floating_point R, class Solver>
[[nodiscard]] bool starts_from(const saved_run auto &file, const nbody::simulation<R, Solver> &sim)
{
    const auto &[time, positions, velocities] = file.frame(0);
    const auto &[current_positions, current_velocities] = sim.state();
    const auto ids = file.ids();
    for (std::size_t i = 0; i < ids.size(); ++i)
    {
        const auto slot = sim.system().particles().slot_for(ids[i]);
        if (positions.at(i) != current_positions.at(slot) || velocities->at(i) != current_velocities.at(slot))
        {
            return false;
        }
    }
    return time == sim.time();
}

/** The settings with the names that every format can keep. Spaces around a name do not make another run. */
template <math::floating_point R> [[nodiscard]] nbody::run_settings<R> with_saved_names(nbody::run_settings<R> settings)
{
    for (auto &body : settings.particles)
    {
        body.name = saved_name(std::move(body.name));
    }
    return settings;
}

/** Without a cadence, the choice of columns has no effect and a file does not store it. */
[[nodiscard]] inline bool same_diagnostics(const nbody::diagnostic_options &a, const nbody::diagnostic_options &b)
{
    return a == b || (a.save_every == 0 && b.save_every == 0);
}

/**
 * Require that `file` holds exactly the requested run, and that this run is finished.
 *
 * Otherwise this throws std::invalid_argument, names the difference and leaves the file alone.
 */
template <math::floating_point R, class Solver>
void check_same_run(const std::filesystem::path &path, const saved_run auto &file,
                    const nbody::simulation<R, Solver> &sim, const run_plan<R> &plan)
{
    const auto require = [&](bool same, std::string_view problem) {
        if (!same)
        {
            throw std::invalid_argument(
                std::format("{} {}. Set .overwrite = true to replace it", path.string(), problem));
        }
    };
    const auto &metadata = file.metadata();
    require(metadata && metadata->settings->method != nbody::initial_state_method, "does not hold a run");
    if constexpr (requires { file.number_size(); })
    {
        require(file.number_size() == sizeof(R), "holds a run with another number type");
    }

    const auto saved = with_saved_names(*metadata->settings);
    const auto wanted = with_saved_names(*plan.settings);
    require(saved.solver() == wanted.solver(), "holds a run with another integrator or other solver settings");
    require(saved.source() == wanted.source(), "holds a run with other particles, units or gravity settings");
    const bool same_sampling = saved.cadence() == wanted.cadence() && saved.contents() == wanted.contents() &&
                               same_diagnostics(saved.diagnostics, wanted.diagnostics);
    require(same_sampling, "holds a run that was saved with other sampling options");

    require(metadata->start_time == sim.time(), "holds a run from another start time");
    require(!metadata->interrupted && ends_as_planned(*metadata, plan), "holds an unfinished run or another duration");

    /* The request includes the complete start and the settings match, so the file has it as well. */
    require(file.frame_count() != 0 && starts_from(file, sim), "holds a run from other positions or velocities");

    /* A format with several files, or one that anybody can edit, has to look at every line. */
    if constexpr (requires { file.check_complete(); })
    {
        file.check_complete();
    }
}

/**
 * Integrate a copy of `sim` and write its frames straight to disk.
 *
 * The file has a temporary name until the run is complete. If the run fails, the frames saved so far
 * stay under that name. Without a single finished step there is nothing to keep, so it is removed.
 */
template <math::floating_point R, class Solver>
void record_run(const std::filesystem::path &path, nbody::simulation<R, Solver> sim, astro::time_input duration,
                run_plan<R> plan, bool overwrite, std::vector<std::string_view> companions, const auto &create)
{
    const unfinished_file file(path, overwrite, std::move(companions));
    auto writer = create(file.path(), plan.settings);
    const auto first_step = sim.solver().get_nstep();
    const auto record = [&] {
        sim.record(duration, plan.capture, *writer, plan.endpoint);
        writer->close();
    };
    const auto keep_only_results = [&] {
        writer.reset();
        if (sim.solver().get_nstep() == first_step)
        {
            file.remove();
        }
    };
    astro::detail::cleanup_on_failure(record, keep_only_results);
    writer.reset();
    file.finish();
}

/**
 * Make sure that `path` holds the requested run.
 *
 * `open(path)` returns a saved run. `create(path, settings)` returns a pointer to a new recording
 * destination. `companions` names the additional files of the format, as in unfinished_file.
 */
template <math::floating_point R, class Solver>
void run_to_file(const std::filesystem::path &path, const nbody::simulation<R, Solver> &sim, astro::time_input duration,
                 nbody::run_options sampling, bool overwrite, std::vector<std::string_view> companions,
                 const auto &open, const auto &create)
{
    auto plan = plan_run(sim, duration, std::move(sampling));
    if (!overwrite && std::filesystem::exists(path))
    {
        return check_same_run(path, open(path), sim, plan);
    }
    record_run(path, sim, duration, std::move(plan), overwrite, std::move(companions), create);
}
} // namespace io::detail
