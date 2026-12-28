/** @file
 * Build a trajectory from a CSV file with one line per particle and time.
 */
#pragma once

#include "core/simulation/simulation.h"
#include "core/simulation/trajectory/trajectory.h"
#include "csv_reader.h"
#include "io/namespaces.h"
#include "io/tables/columns.h"
#include "io/tables/file_units.h"
#include "io/tables/number_columns.h"
#include "math/throw_if.h"

#include <algorithm>
#include <cstddef>
#include <filesystem>
#include <format>
#include <optional>
#include <ranges>
#include <stdexcept>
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
    number_column<R> time;
    std::optional<std::size_t> id;
    std::optional<std::size_t> name;
    std::optional<number_column<R>> mass;
    std::optional<number_column<R>> radius;
    axis_columns<R> position;
    std::optional<axis_columns<R>> velocity;
};

/**
 * Find every column in the first line. One velocity column requires the other two.
 *
 * `known_units` come from the settings of the run. Without them, the file decides.
 */
template <math::floating_point R>
[[nodiscard]] trajectory_columns<R> find_trajectory_columns(const csv_reader &file,
                                                            const std::optional<astro::unit_system> &known_units)
{
    check_labels(file, table_schema::trajectory_columns);
    const auto units = known_units ? *known_units : trajectory_units(file);
    const auto column = [&](std::string_view name, const auto &conversion) {
        return file.find(name).transform(
            [&](std::size_t index) { return make_column<R>(file, index, units, conversion); });
    };
    const auto exists = [&](std::string_view name) { return file.find(name).has_value(); };
    trajectory_columns<R> result{.units = units,
                                 .time = make_column<R>(file, file.require(table_schema::time), units, time_conversion),
                                 .id = file.find(table_schema::id),
                                 .name = file.find(table_schema::name),
                                 .mass = column(table_schema::mass, mass_conversion),
                                 .radius = column(table_schema::radius, length_conversion),
                                 .position = make_axes<R>(file, table_schema::position, units, length_conversion),
                                 .velocity = {}};
    if (std::ranges::any_of(table_schema::velocity, exists))
    {
        result.velocity = make_axes<R>(file, table_schema::velocity, units, velocity_conversion);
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
    std::vector<nbody::recorded_particle<R>> particles_;
    std::vector<std::size_t> lines_; /**< The line that has the particle at this time, or zero. */

    std::unordered_map<std::size_t, std::size_t> slots_; /**< Finds the entry of an ID. */

    [[nodiscard]] R read_time() const
    {
        return read_number(file_, columns_.time);
    }

    /** The particle in the current line. Without an ID column, its `index` within this time is the ID. */
    [[nodiscard]] nbody::recorded_particle<R> read_properties(std::size_t index) const
    {
        const auto number = [&](const auto &column) { return column ? read_number(file_, *column) : R{0}; };
        return {.id = columns_.id ? read_id(file_, *columns_.id) : particle::particle_id{index},
                .name = std::string(columns_.name ? file_.text(*columns_.name) : ""),
                .mass = number(columns_.mass),
                .radius = number(columns_.radius)};
    }

    void add_particle(const nbody::recorded_particle<R> &body)
    {
        particles_.push_back(body);
        lines_.push_back(0);
        state_.pos.push_back({});
        state_.vel.push_back({});
    }

    /** Find the entry of a particle. The first time adds all particles. */
    [[nodiscard]] std::size_t find_slot(const nbody::recorded_particle<R> &body)
    {
        const auto id = body.id.value;
        const auto [known, is_new] = slots_.try_emplace(id, particles_.size());
        if (is_new && !first_time_)
        {
            file_.fail(std::format("ID {} does not appear at the first time", id), columns_.id);
        }
        if (is_new)
        {
            add_particle(body);
        }
        return known->second;
    }

    /**
     * Each particle has one line per time and keeps its name, mass and radius. Without an ID column,
     * only these show that two particles have changed places.
     */
    void check_particle(std::size_t slot, const nbody::recorded_particle<R> &body) const
    {
        const auto &[known_id, name, mass, radius] = particles_[slot];
        const auto id = known_id.value;
        if (lines_[slot] != 0)
        {
            file_.fail(std::format("Line {} already has ID {} at this time", lines_[slot], id), columns_.id);
        }
        if (body.name != name)
        {
            file_.fail(std::format("ID {} is '{}' at the first time", id, name), columns_.name);
        }
        if (body.mass != mass || body.radius != radius)
        {
            const auto changed = body.mass != mass ? columns_.mass : columns_.radius;
            file_.fail(std::format("ID {} has another value at the first time", id), changed->index);
        }
    }

    /** Store the current line. */
    void read_sample(std::size_t index)
    {
        const auto body = read_properties(index);
        const auto slot = find_slot(body);
        check_particle(slot, body);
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
            const auto id = particles_[static_cast<std::size_t>(missing - lines_.begin())].id;
            file_.fail(std::format("ID {} is missing at time {}", id.value, time_text_));
        }
    }

    /** Read all lines that have the time of the current one. */
    void read_frame()
    {
        time_ = read_time();
        time_text_ = file_.text(columns_.time.index);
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
    explicit frame_reader(const std::filesystem::path &path, const std::optional<astro::unit_system> &units = {})
        : file_(path), columns_(find_trajectory_columns<R>(file_, units)), more_lines_(file_.next())
    {
        if (!more_lines_)
        {
            file_.fail("The file has no samples");
        }
        read_frame();
        first_time_ = false;
    }

    /** The particles in the order of state(). Without their columns, the properties are empty or zero. */
    [[nodiscard]] const std::vector<nbody::recorded_particle<R>> &particles() const
    {
        return particles_;
    }

    /** Whether the file has the name, mass and radius of its particles. */
    [[nodiscard]] bool has_properties() const
    {
        return columns_.name && columns_.mass && columns_.radius;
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

    /** All particles at the current time, in the order of particles(). */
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
            file_.fail("The times must increase. Sort the lines by time", columns_.time.index);
        }
        read_frame();
        return true;
    }

    /** Move from the first time to the one with this index, counted from zero. */
    void move_to(std::size_t index)
    {
        for (std::size_t i = 0; i < index; ++i)
        {
            astro::throw_if<std::out_of_range>(!next(), "Unknown trajectory frame");
        }
    }

    /** The current state, ready for a simulation. The file has no gravity settings, so they are the default. */
    [[nodiscard]] nbody::initial_conditions<R> restart_state() const
    {
        const auto particle_at = [&](std::size_t i) {
            const auto &[id, name, mass, radius] = particles_[i];
            return particle::particle<R>{name, mass, radius, state_.pos.at(i), state_.vel.at(i)};
        };
        const auto ids =
            particles_ | std::views::transform(&nbody::recorded_particle<R>::id) | std::ranges::to<std::vector>();
        return {.particles = particle::particle_batch<R>::restore(columns_.units, ids, particle_at), .epoch = time_};
    }
};

/**
 * Load one state from a trajectory without run settings.
 *
 * Masses, velocities and units decide the physics, so they must be in the file. Only the units can
 * come from the caller, as for a file of particles.
 */
template <math::floating_point R>
[[nodiscard]] nbody::initial_conditions<R> load_frame(const std::filesystem::path &path,
                                                      const std::optional<astro::unit_system> &units, std::size_t index)
{
    {
        const csv_reader file(path);
        (void)file.require(table_schema::mass);
        (void)file.require(table_schema::velocity[0]);
        const auto plain = find_unit_usage(file).plain;
        if (plain && !units)
        {
            file.fail("The column names no unit. Choose the units, as in load(units::astronomical)", *plain);
        }
    }
    frame_reader<R> frames(path, units);
    frames.move_to(index);
    return frames.restart_state();
}
} // namespace io::detail
