#pragma once

#include "core/system/system.h"
#include "math/throw_if.h"
#include "save_schedule.h"

#include <memory>
#include <optional>
#include <ranges>
#include <span>
#include <string>
#include <string_view>
#include <tuple>
#include <vector>

namespace astro::nbody
{
/** Labels describe the supplied numerical values. Empty labels mean unspecified. */
struct unit_labels
{
    std::string length, mass, time;

    bool operator==(const unit_labels &) const = default;
};

template <math::floating_point real> struct recorded_particle
{
    particle::particle_id id;
    std::string name;
    real mass, radius;

    /** Exact match, including the ID and name. */
    bool operator==(const recorded_particle &) const = default;
};

template <math::floating_point real> struct adaptive_settings
{
    real atol, rtol, min_dt, max_dt;
    std::size_t max_retries;
    std::string controller;

    bool operator==(const adaptive_settings &) const = default;
};

/** Zero disables sampling. Enabled columns share one accepted-step cadence. */
struct diagnostic_options
{
    std::size_t save_every = 0;
    bool timesteps = true;
    bool evaluations = true;
    bool rejections = true;

    bool operator==(const diagnostic_options &) const = default;
};

/** Physical references for interpreting recorded coordinates independently of labels. */
struct physical_scales
{
    long double meters, gm, seconds;
    unit_system_mode mode;

    /** Labels are display metadata. Only stored reference values define the conversion. */
    [[nodiscard]] constexpr unit_system system() const
    {
        throw_if(mode != unit_system_mode::physical && mode != unit_system_mode::normalized_physical,
                 "Invalid physical unit mode");
        const unit_system result{{meters, "L0"}, {gm, "M0"}, {seconds, "T0"}, mode};
        (void)result.G<long double>();
        return result;
    }

    /** Compare the stored reference values exactly. Display labels are not part of the scales. */
    constexpr bool operator==(const physical_scales &) const = default;
};

/** Method label of a file that holds one starting state instead of an integration. Part of the file format. */
inline constexpr std::string_view initial_state_method = "initial_conditions";

/** Immutable settings shared by a recorder and its output without retaining the system. */
template <math::floating_point real> struct run_settings
{
    std::string name, method;
    real initial_dt;
    std::optional<adaptive_settings<real>> adaptive{};
    system_config<real> gravity;
    unit_labels units;
    std::optional<physical_scales> references{};
    std::size_t system_size;
    std::vector<recorded_particle<real>> particles;
    std::size_t save_every;
    std::optional<real> save_interval{};
    std::vector<real> save_times{};
    bool velocities, initial, final;
    diagnostic_options diagnostics{};

    /**
     * Answer whether two runs were set up identically.
     *
     * Every field must match exactly, including names, labels and the recording cadence. For a
     * narrower question, compare one group, as in `a.solver() == b.solver()`.
     */
    bool operator==(const run_settings &) const = default;

    /*
     * Borrow a group of related fields, for code that uses all of them:
     *
     *   const auto &[name, method, dt, adaptive] = settings.solver();
     *
     * Code that needs only one or two names the fields, as in settings.initial_dt.
     *
     * Each function returns a tuple of references and copies nothing. The explicit object
     * parameter (C++23) lets one definition serve both mutable and const settings: `self`
     * takes the constness of the object, and so do the references. Temporaries are rejected
     * because the references would outlive them.
     */

    /** Integrator label, method identifier, first timestep and adaptive controls, if any. */
    [[nodiscard]] constexpr auto solver(this auto &self) noexcept
    {
        return std::tie(self.name, self.method, self.initial_dt, self.adaptive);
    }
    /** Gravity, display labels, physical scales, full particle count and recorded particles. */
    [[nodiscard]] constexpr auto source(this auto &self) noexcept
    {
        return std::tie(self.gravity, self.units, self.references, self.system_size, self.particles);
    }
    /** Step interval, physical-time interval and explicit schedule. At most one replaces every step. */
    [[nodiscard]] constexpr auto cadence(this auto &self) noexcept
    {
        return std::tie(self.save_every, self.save_interval, self.save_times);
    }
    /** Whether frames hold velocities and whether the initial and final states are forced. */
    [[nodiscard]] constexpr auto contents(this auto &self) noexcept
    {
        return std::tie(self.velocities, self.initial, self.final);
    }
};

struct run_counts
{
    std::size_t accepted{}, rejected{}, evaluations{};

    constexpr bool operator==(const run_counts &) const = default;

    /** Add another segment's work to these totals. */
    constexpr run_counts &operator+=(const run_counts &other) noexcept
    {
        const auto &[more_accepted, more_rejected, more_evaluations] = other;
        accepted += more_accepted;
        rejected += more_rejected;
        evaluations += more_evaluations;
        return *this;
    }

    /**
     * Work done between two readings of the same cumulative counters.
     * Subtract the earlier reading from the later one. The counters are unsigned, so the
     * opposite order wraps around to a huge value.
     */
    [[nodiscard]] friend constexpr run_counts operator-(const run_counts &later, const run_counts &earlier) noexcept
    {
        const auto &[accepted_now, rejected_now, evaluations_now] = later;
        const auto &[accepted_before, rejected_before, evaluations_before] = earlier;
        return {accepted_now - accepted_before, rejected_now - rejected_before, evaluations_now - evaluations_before};
    }
};

/** Times bound the recorded run, even if boundary samples are disabled. */
template <math::floating_point real> struct run_metadata
{
    std::shared_ptr<const run_settings<real>> settings;
    real start_time, end_time;
    run_counts counts{};
    std::size_t samples{};
    bool interrupted{};
};

namespace detail
{
/**
 * Visit the optional diagnostic columns together with the option that selects each one.
 *
 *     visit_columns(history, options, [](bool selected, auto &column) { ... });
 *
 * Times are not visited, because every diagnostic history has them.
 */
constexpr void visit_columns(auto &history, const diagnostic_options &options, auto &&visit)
{
    visit(options.timesteps, history.timesteps);
    visit(options.evaluations, history.evaluations);
    visit(options.rejections, history.rejections);
}

inline run_counts solver_counts(const auto &solver)
{
    run_counts counts{solver.get_nstep(), 0, solver.get_neval()};
    if constexpr (requires { solver.get_nreject(); })
    {
        counts.rejected = solver.get_nreject();
    }
    return counts;
}

inline std::string controller_name(const auto &solver)
{
    if constexpr (requires { solver.get_controller(); })
    {
        using controller = decltype(solver.get_controller());
        return solver.get_controller() == controller::prs23 ? "PRS23" : "Global";
    }
    return {};
}

template <math::floating_point real>
auto make_adaptive_settings(const auto &solver) -> std::optional<adaptive_settings<real>>
{
    if constexpr (requires { solver.get_atol(); })
    {
        return adaptive_settings<real>{.atol = solver.get_atol(),
                                       .rtol = solver.get_rtol(),
                                       .min_dt = solver.get_dt_min(),
                                       .max_dt = solver.get_dt_max(),
                                       .max_retries = solver.get_max_retries(),
                                       .controller = controller_name(solver)};
    }
    return std::nullopt;
}

template <math::floating_point real>
auto recorded_particles(const particle::particle_batch<real> &bodies, std::span<const particle::particle_id> ids)
{
    const auto describe = [&bodies](particle::particle_id id) {
        const auto i = bodies.slot_for(id);
        return recorded_particle<real>{id, bodies.names()[i], bodies.masses()[i], bodies.radii()[i]};
    };
    return ids | std::views::transform(describe) | std::ranges::to<std::vector>();
}

inline std::optional<physical_scales> recording_scales(const unit_system &scales)
{
    if (!scales.has_physical_scale())
    {
        return std::nullopt;
    }
    const auto &[length, mass, time, mode] = scales;
    return physical_scales{length.meters, mass.gm, time.seconds, mode};
}

/** A label override must agree with the physical units used to compute gravity. */
inline unit_labels recording_units(std::optional<astro::unit_system> units, const unit_labels &labels)
{
    if (!units || !units->has_physical_scale())
    {
        return labels;
    }

    unit_labels result{std::string(units->length.symbol), std::string(units->mass.symbol),
                       std::string(units->time.symbol)};
    throw_if(labels != unit_labels{} && labels != result, "Recording labels conflict with particle units");
    return result;
}

template <math::floating_point real>
auto make_run_settings(const system<real> &system, const auto &solver, const auto &recorder)
{
    const auto &options = recorder.options();
    const auto &bodies = system.particles();
    return run_settings<real>{.name = solver.get_name(),
                              .method = solver.get_method(),
                              .initial_dt = solver.get_dt(),
                              .adaptive = make_adaptive_settings<real>(solver),
                              .gravity = system.config(),
                              .units = recording_units(bodies.units(), options.units),
                              .references = recording_scales(system.units()),
                              .system_size = bodies.size(),
                              .particles = recorded_particles(bodies, recorder.ids()),
                              .save_every = step_interval(options.save),
                              .save_interval = recorder.save_interval(),
                              .save_times = recorder.save_times(),
                              .velocities = options.save_velocities,
                              .initial = options.initial,
                              .final = options.final,
                              .diagnostics = options.diagnostics};
}
} // namespace detail
} // namespace astro::nbody
