/** @file
 * The names of all run settings, shared by every file format and by reading and writing.
 *
 * A format supplies an object that stores or finds one value:
 *
 *     fields("rtol", value);              write the value, or read it into `value`
 *     fields.contains("rtol")             whether the file has it already
 *     decltype(fields)::reading           which of the two it does
 *
 * The settings return references with the constness of the object. A writer passes const settings and
 * a reader passes mutable ones, so each name is written only once.
 */
#pragma once

#include "core/simulation/recording/metadata.h"
#include "io/namespaces.h"
#include "math/throw_if.h"

#include <algorithm>
#include <array>
#include <string>
#include <type_traits>
#include <utility>

namespace io::detail
{
/**
 * Names used in more than one place. Changing one makes older files unreadable. Names used once are
 * written directly in the functions below.
 */
namespace field
{
inline constexpr auto name = "name";
inline constexpr auto mass = "mass";
inline constexpr auto radius = "radius";
inline constexpr auto absolute_tolerance = "atol"; /**< Marks an adaptive solver. */
inline constexpr auto save_interval = "save_interval";
inline constexpr auto interrupted = "interrupted";
inline constexpr auto gravity_solver = "solver";
inline constexpr auto opening_angle = "opening_angle";

/** Values of gravity_solver. */
inline constexpr auto direct = "Direct";
inline constexpr auto barnes_hut = "BarnesHut";

/** Physical references. A file stores either all four or none. */
inline constexpr auto meters = "meters";
inline constexpr auto gm = "gm";
inline constexpr auto seconds = "seconds";
inline constexpr auto mode = "mode";
inline constexpr std::array references{meters, gm, seconds, mode};
} // namespace field

/** An optional setting must exist before it can be filled in. When writing, it is there already. */
void prepare_optional(const auto &fields, const char *key, auto &setting)
{
    if constexpr (std::remove_cvref_t<decltype(fields)>::reading)
    {
        if (fields.contains(key))
        {
            setting.emplace();
        }
    }
}

inline void solver_fields(auto fields, auto &settings)
{
    prepare_optional(fields, field::absolute_tolerance, settings.adaptive);
    auto [name, method, dt, adaptive] = settings.solver();
    fields("name", name);
    fields("method", method);
    fields("initial_dt", dt);
    if (!adaptive)
    {
        return;
    }
    auto &[atol, rtol, min_dt, max_dt, max_retries, controller] = *adaptive;
    fields(field::absolute_tolerance, atol);
    fields("rtol", rtol);
    fields("min_dt", min_dt);
    fields("max_dt", max_dt);
    fields("max_retries", max_retries);
    fields("controller", controller);
}

/** The times of an explicit schedule are a list, which each format stores in its own way. */
inline void recording_fields(auto fields, auto &settings)
{
    prepare_optional(fields, field::save_interval, settings.save_interval);
    auto [velocities, initial, final] = settings.contents();
    fields("system_size", settings.system_size);
    fields("save_every", settings.save_every);
    fields("initial", initial);
    fields("final", final);
    fields("velocities", velocities);
    if (settings.save_interval)
    {
        fields(field::save_interval, *settings.save_interval);
    }
}

inline void statistics(auto fields, auto &run)
{
    auto &[accepted, rejected, evaluations] = run.counts;
    fields("start_time", run.start_time);
    fields("end_time", run.end_time);
    fields("samples", run.samples);
    fields("accepted", accepted);
    fields("rejected", rejected);
    fields("evaluations", evaluations);
    if (run.interrupted || fields.contains(field::interrupted))
    {
        fields(field::interrupted, run.interrupted);
    }
}

/** Older HDF5 recordings used direct gravity and have neither the solver nor the opening angle. */
inline void gravity_method(auto fields, auto &config)
{
    if constexpr (decltype(fields)::reading)
    {
        const bool method = fields.contains(field::gravity_solver);
        astro::throw_if(method != fields.contains(field::opening_angle), "Incomplete gravity settings");
        if (!method)
        {
            return;
        }
        std::string name;
        fields(field::gravity_solver, name);
        astro::throw_if(name != field::barnes_hut && name != field::direct, "Unknown gravity solver");
        config.gravity = name == field::barnes_hut ? nbody::gravity_solver::barnes_hut : nbody::gravity_solver::direct;
    }
    else
    {
        const bool tree = config.gravity == nbody::gravity_solver::barnes_hut;
        fields(field::gravity_solver, std::string(tree ? field::barnes_hut : field::direct));
    }
    fields(field::opening_angle, config.opening_angle);
}

/** All four references are optional as a group, for older files and for plain numerical units. */
inline void reference_fields(auto fields, auto &references)
{
    using enum astro::unit_system_mode;
    if constexpr (decltype(fields)::reading)
    {
        const auto count = std::ranges::count_if(field::references, [&](auto key) { return fields.contains(key); });
        if (count == 0)
        {
            return;
        }
        astro::throw_if(std::cmp_not_equal(count, field::references.size()), "Incomplete physical references");
        references.emplace();
    }
    if (!references)
    {
        return;
    }
    auto &[meters, gm, seconds, mode] = *references;
    fields(field::meters, meters);
    fields(field::gm, gm);
    fields(field::seconds, seconds);
    bool normalized = mode == normalized_physical;
    fields(field::mode, normalized);
    if constexpr (decltype(fields)::reading)
    {
        mode = normalized ? normalized_physical : physical;
    }
}

inline void physical_fields(auto gravity, auto units, auto &settings)
{
    auto &[length, mass, time] = settings.units;
    gravity("G", settings.gravity.G);
    gravity("softening", settings.gravity.softening);
    gravity_method(gravity, settings.gravity);
    units("length", length);
    units("mass", mass);
    units("time", time);
    reference_fields(units, settings.references);
}
} // namespace io::detail
