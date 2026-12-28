/** @file
 * Build a trajectory from a CSV file with one line per particle and time.
 */
#pragma once

#include "columns.h"
#include "core/simulation/trajectory/trajectory.h"
#include "csv_reader.h"
#include "file_units.h"
#include "io/namespaces.h"
#include "number_columns.h"

#include <algorithm>
#include <cstddef>
#include <filesystem>
#include <format>
#include <optional>
#include <string>
#include <string_view>
#include <unordered_map>
#include <vector>

namespace io::detail
{
/** Where a file keeps each part of a trajectory, and the units that the numbers get. */
template <math::floating_point R> struct trajectory_columns
{
    astro::unit_system units;
    std::size_t time; /**< Its unit is always the one of the trajectory, so it needs no conversion. */
    std::optional<std::size_t> id;
    std::optional<std::size_t> name;
    axis_columns<R> position;
    std::optional<axis_columns<R>> velocity;
};

/** Find every column in the first line. One velocity column requires the other two. */
template <math::floating_point R> [[nodiscard]] trajectory_columns<R> find_trajectory_columns(const csv_reader &file)
{
    check_labels(file, csv_schema::trajectory_columns);
    const auto units = trajectory_units(file);
    const auto exists = [&](std::string_view name) { return file.find(name).has_value(); };
    trajectory_columns<R> result{.units = units,
                                 .time = file.require(csv_schema::time),
                                 .id = file.find(csv_schema::id),
                                 .name = file.find(csv_schema::name),
                                 .position = make_axes<R>(file, csv_schema::position, units, length_conversion),
                                 .velocity = {}};
    if (std::ranges::any_of(csv_schema::velocity, exists))
    {
        result.velocity = make_axes<R>(file, csv_schema::velocity, units, velocity_conversion);
    }
    return result;
}

/**
 * Reads a trajectory file one time after another.
 *
 * The first time decides which particles the trajectory has, and in which order. Later times can list
 * them in another order, but need each of them exactly once.
 */
template <math::floating_point R> class frame_reader
{
    csv_reader file_;
    trajectory_columns<R> columns_;
    bool more_lines_;
    bool first_time_ = true;

    R time_{};
    std::string time_text_; /**< The time as written in the file, for messages. */
    ode::state<R> state_;

    /* One entry per particle, in the same order as the state. */
    std::vector<particle::particle_id> ids_;
    std::vector<std::string> names_;
    std::vector<std::size_t> lines_; /**< The line that has the particle at this time, or zero. */

    std::unordered_map<std::size_t, std::size_t> slots_; /**< Finds the entry of an ID. */

    [[nodiscard]] R read_time() const
    {
        return read_plain_number<R>(file_, columns_.time);
    }

    void add_particle(particle::particle_id id, std::string_view name)
    {
        ids_.push_back(id);
        names_.emplace_back(name);
        lines_.push_back(0);
        state_.pos.push_back({});
        state_.vel.push_back({});
    }

    /** Find the entry of a particle. The first time adds all particles. */
    [[nodiscard]] std::size_t find_slot(particle::particle_id id, std::string_view name)
    {
        const auto [known, is_new] = slots_.try_emplace(id.value, ids_.size());
        if (is_new && !first_time_)
        {
            file_.fail(std::format("ID {} does not appear at the first time", id.value), columns_.id);
        }
        if (is_new)
        {
            add_particle(id, name);
        }
        return known->second;
    }

    /**
     * Each particle has one line per time and keeps its name. Without an ID column, only the name
     * shows that two particles have changed places.
     */
    void check_particle(std::size_t slot, std::string_view name) const
    {
        const auto id = ids_[slot].value;
        if (lines_[slot] != 0)
        {
            file_.fail(std::format("Line {} already has ID {} at this time", lines_[slot], id), columns_.id);
        }
        if (names_[slot] != name)
        {
            file_.fail(std::format("ID {} is '{}' at the first time", id, names_[slot]), columns_.name);
        }
    }

    /** Store the current line. Without an ID column, its `index` within this time is the ID. */
    void read_sample(std::size_t index)
    {
        const auto id = columns_.id ? read_id(file_, *columns_.id) : particle::particle_id{index};
        const auto name = columns_.name ? file_.text(*columns_.name) : "";
        const auto slot = find_slot(id, name);
        check_particle(slot, name);
        lines_[slot] = file_.line();
        state_.pos.set(slot, read_vector(file_, columns_.position));
        if (columns_.velocity)
        {
            state_.vel.set(slot, read_vector(file_, *columns_.velocity));
        }
    }

    /** Every particle needs a line at the current time. */
    void check_complete() const
    {
        const auto missing = std::ranges::find(lines_, 0uz);
        if (missing != lines_.end())
        {
            const auto id = ids_[static_cast<std::size_t>(missing - lines_.begin())];
            file_.fail(std::format("ID {} is missing at time {}", id.value, time_text_));
        }
    }

    /** Read all lines that have the time of the current one. */
    void read_frame()
    {
        time_ = read_time();
        time_text_ = file_.text(columns_.time);
        std::ranges::fill(lines_, 0uz);
        for (std::size_t i = 0; more_lines_ && read_time() == time_; ++i)
        {
            read_sample(i);
            more_lines_ = file_.next();
        }
        check_complete();
    }

  public:
    /** Open a file and read its first time. */
    explicit frame_reader(const std::filesystem::path &path)
        : file_(path), columns_(find_trajectory_columns<R>(file_)), more_lines_(file_.next())
    {
        if (!more_lines_)
        {
            file_.fail("The file has no samples");
        }
        read_frame();
        first_time_ = false;
    }

    [[nodiscard]] const std::vector<particle::particle_id> &ids() const
    {
        return ids_;
    }

    [[nodiscard]] bool has_velocities() const
    {
        return columns_.velocity.has_value();
    }

    [[nodiscard]] const astro::unit_system &units() const
    {
        return columns_.units;
    }

    [[nodiscard]] R time() const
    {
        return time_;
    }

    /** All particles at the current time, in the order of ids(). */
    [[nodiscard]] const ode::state<R> &state() const
    {
        return state_;
    }

    /** Move to the next time. Return false at the end of the file. */
    bool next()
    {
        if (!more_lines_)
        {
            return false;
        }
        if (read_time() <= time_)
        {
            file_.fail("The times must increase. Sort the lines by time", columns_.time);
        }
        read_frame();
        return true;
    }
};

/** Load all times of a file. */
template <math::floating_point R> [[nodiscard]] nbody::trajectory<R> load_trajectory(const std::filesystem::path &path)
{
    frame_reader<R> frames(path);
    nbody::trajectory<R> history(frames.ids(), frames.has_velocities());
    nbody::detail::trajectory_access::set_scales(history, nbody::detail::recording_scales(frames.units()));
    do
    {
        history.append(frames.time(), frames.state());
    } while (frames.next());
    return history;
}
} // namespace io::detail
