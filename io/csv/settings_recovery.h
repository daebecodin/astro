/** @file
 * Write the settings of a run again, for a trajectory that has lost them.
 */
#pragma once

#include "core/cleanup.h"
#include "io/files.h"
#include "io/namespaces.h"
#include "io/run.h"
#include "run_reader.h"
#include "run_writer.h"
#include "trajectory_reader.h"

#include <algorithm>
#include <cstddef>
#include <filesystem>
#include <format>
#include <fstream>
#include <iterator>
#include <memory>
#include <stdexcept>
#include <string_view>
#include <utility>

namespace io::detail
{
/** Throw because a trajectory without settings cannot come from the requested run. */
[[noreturn]] inline void refuse_other_run(const std::filesystem::path &path, std::string_view problem)
{
    throw std::invalid_argument(
        std::format("{} {}, and {} is missing. Set .overwrite = true to run again and replace the file", path.string(),
                    problem, companion_path(path, csv_schema::run_file).string()));
}

/**
 * A recording destination that accepts only the frames that a file already has.
 *
 * The first difference throws, so a run that does not match stops there and not at its end.
 */
template <math::floating_point R> class matching_writer : public run_writer<R>
{
    std::filesystem::path saved_path_;
    frame_reader<R> saved_;
    bool first_ = true;

    [[nodiscard]] bool same_frame(R time, const ode::state<R> &state) const
    {
        const auto &[positions, velocities] = state;
        const auto &[saved_positions, saved_velocities] = saved_.state();
        bool same = time == saved_.time();
        for (std::size_t i = 0; same && i < saved_.particles().size(); ++i)
        {
            same = positions.at(i) == saved_positions.at(i) && velocities.at(i) == saved_velocities.at(i);
        }
        return same;
    }

    void require(bool same) const
    {
        if (!same)
        {
            refuse_other_run(saved_path_, "holds other results than this run");
        }
    }

  public:
    /** Compare with the file `saved_path` and write to `path`. */
    matching_writer(const std::filesystem::path &path, std::shared_ptr<const nbody::run_settings<R>> settings,
                    const std::filesystem::path &saved_path)
        : run_writer<R>(path, settings), saved_path_(saved_path), saved_(saved_path, run_units(*settings))
    {
        require(saved_.particles() == with_saved_names(*settings).particles && saved_.has_velocities());
    }

    void append(R time, const ode::state<R> &state)
    {
        require(std::exchange(first_, false) || saved_.next());
        require(same_frame(time, state));
        run_writer<R>::append(time, state);
    }

    void close()
    {
        run_writer<R>::close();
        require(!saved_.next());
    }
};

[[nodiscard]] inline bool same_text(const std::filesystem::path &a, const std::filesystem::path &b)
{
    using iterator = std::istreambuf_iterator<char>;
    const auto first = open_file(a), second = open_file(b);
    return std::equal(iterator(*first), iterator(), iterator(*second), iterator());
}

/**
 * Run again and compare, because nothing else proves which run a file without settings holds.
 *
 * If all results agree, the missing files are added. The existing ones never change. Any difference
 * throws std::invalid_argument and leaves everything as it was.
 */
template <math::floating_point R, class Solver>
void recover_settings(const std::filesystem::path &path, nbody::simulation<R, Solver> sim, astro::time_input duration,
                      run_plan<R> plan)
{
    const auto step_path = companion_path(path, csv_schema::diagnostics_file);
    const auto saves_steps = plan.settings->diagnostics.save_every != 0;
    if (!holds_trajectory(path))
    {
        refuse_other_run(path, "holds only particles");
    }
    if (!saves_steps && std::filesystem::exists(step_path))
    {
        refuse_other_run(path, "was saved with step data");
    }

    /* Nothing ever gets the name `orbit.check.csv`. It only keeps `orbit.partial.csv` out of this. */
    const unfinished_file file(companion_path(path, "check"), true,
                               {csv_schema::run_file, csv_schema::diagnostics_file});
    const auto compare = [&] {
        matching_writer<R> writer(file.path(), plan.settings, path);
        sim.record(duration, plan.capture, writer, plan.endpoint);
        writer.close();

        const auto new_steps = companion_path(file.path(), csv_schema::diagnostics_file);
        if (saves_steps && std::filesystem::exists(step_path))
        {
            if (!same_text(new_steps, step_path))
            {
                refuse_other_run(path, "has other step data than this run");
            }
        }
        else if (saves_steps)
        {
            std::filesystem::rename(new_steps, step_path);
        }
        /* The settings come last, because they make the recording complete. */
        std::filesystem::rename(companion_path(file.path(), csv_schema::run_file),
                                companion_path(path, csv_schema::run_file));
    };
    astro::detail::cleanup_on_failure(compare, [&] { file.remove(); });
    file.remove();
}
} // namespace io::detail
