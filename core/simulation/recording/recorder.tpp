#pragma once

#include "math/numeric/numerical.h"
#include "record_validation.h"
#include "recorder.h"
#include "units/quantity/quantity_input.h"

#include <algorithm>
#include <stdexcept>
#include <utility>

namespace astro::nbody
{
namespace detail
{
/** Validate a sorted copy so the requested output order stays intact. */
inline void check_record_options(const record_options &options)
{
    const auto &[every, spacing, schedule, selected, velocities, include_start, include_end, labels, cadence,
                 diagnostics] = options;
    std::optional<double> interval;
    if (spacing)
    {
        interval = spacing->value;
    }
    check_cadence(every, interval, !schedule.empty());

    if (cadence && diagnostics.save_every)
    {
        throw std::invalid_argument("Select one diagnostic interval");
    }
    if (options.diagnostic_interval())
    {
        check_diagnostic_options(options.resolved_diagnostics());
    }

    auto sorted = selected;
    std::ranges::sort(sorted);
    const bool duplicate = std::ranges::adjacent_find(sorted) != sorted.end();
    if (duplicate)
    {
        throw std::invalid_argument("Duplicate recording particle ID");
    }
}

template <typename Storage, typename real>
concept diagnostic_storage = requires(Storage &storage, real t, diagnostic_options options) {
    storage.append_diagnostic(t, t, run_counts{}, options);
};

/** Plain append-only destinations can handle their own schema. */
void check_destination(const auto &storage, std::span<const particle::particle_id> ids, bool velocities)
{
    if constexpr (requires {
                      { storage.is_open() } -> std::convertible_to<bool>;
                  })
    {
        if (!storage.is_open())
        {
            throw std::logic_error("Recording storage is unavailable");
        }
    }
    if constexpr (requires { storage.ids(); })
    {
        if (!std::ranges::equal(storage.ids(), ids))
        {
            throw std::invalid_argument("Recording particle order differs from storage");
        }
    }
    if constexpr (requires { storage.has_velocities(); })
    {
        if (storage.has_velocities() != velocities)
        {
            throw std::invalid_argument("Recording velocity setting differs from storage");
        }
    }
}
} // namespace detail

template <math::floating_point real> recorder<real>::recorder(record_options options) : options_(std::move(options))
{
    detail::check_record_options(options_);
    if (options_.save_interval)
    {
        const auto &[value, physical] = *options_.save_interval;
        if (!physical)
        {
            sampler_.emplace(numeric::checked_cast<real>(value));
        }
    }
}

template <math::floating_point real>
recorder<real>::recorder(record_options options, std::vector<real> save_times) : recorder(std::move(options))
{
    const auto &[every, spacing, schedule, selected, velocities, include_start, include_end, labels, cadence,
                 diagnostics] = options_;
    if (every != 1 || spacing || !schedule.empty())
    {
        throw std::invalid_argument("Select one recording cadence");
    }
    sampler_.emplace(std::move(save_times));
}

template <math::floating_point real> const std::vector<real> &recorder<real>::save_times() const noexcept
{
    static const std::vector<real> empty;
    return sampler_ ? sampler_->times() : empty;
}

template <math::floating_point real> std::span<const particle::particle_id> recorder<real>::ids() const noexcept
{
    return options_.particles.empty() ? all_ids_ : options_.particles;
}

template <math::floating_point real> void recorder<real>::reset() noexcept
{
    source_size_ = steps_ = samples_ = 0;
    metadata_.reset();
    source_.reset();
    run_id_ = 0;
    last_time_.reset();
    observed_time_.reset();
    if (sampler_)
    {
        sampler_->reset();
    }
    all_ids_.clear();
    slots_.clear();
}

template <math::floating_point real>
void recorder<real>::begin_run(const std::shared_ptr<const system<real>> &system, const auto &solver,
                               std::uint64_t run_id)
{
    if (metadata_ && run_id_ != run_id)
    {
        throw std::invalid_argument("Reset recorder before changing simulation runs");
    }
    const bool changed = metadata_ && (source_.lock() != system || metadata_->settings->method != solver.get_method());
    if (!system || changed)
    {
        throw std::invalid_argument("Reset recorder before changing system or solver");
    }
    baseline_ = detail::solver_counts(solver);
    if (!metadata_)
    {
        start_session(system, solver);
        run_id_ = run_id;
    }
}

template <math::floating_point real>
void recorder<real>::start_session(const std::shared_ptr<const system<real>> &system, const auto &solver)
{
    initialize(*system);
    auto settings = std::make_shared<const run_settings<real>>(detail::make_run_settings(*system, solver, *this));
    metadata_.emplace(
        run_metadata<real>{.settings = settings, .start_time = solver.get_t(), .end_time = solver.get_t()});
    source_ = system;
}

/** Count only work done during recording, excluding ordinary solve calls between segments. */
template <math::floating_point real> run_counts recorder<real>::current_counts(const auto &solver) const
{
    auto counts = metadata_.value().counts;
    auto &[accepted, rejected, evaluations] = counts;
    const auto &[steps, retries, calls] = detail::solver_counts(solver);
    const auto &[first_step, first_retry, first_call] = baseline_;
    accepted += steps - first_step;
    rejected += retries - first_retry;
    evaluations += calls - first_call;
    return counts;
}

template <math::floating_point real>
void recorder<real>::end_run(const auto &solver, recording_storage<real> auto &storage, bool interrupted)
{
    auto &[settings, start, end, counts, samples, stopped] = metadata_.value();
    counts = current_counts(solver);
    end = solver.get_t();
    samples = samples_;
    stopped |= interrupted;
    if constexpr (requires { storage.set_metadata(*metadata_); })
    {
        storage.set_metadata(*metadata_);
    }
}

/** Reuse the selected-state buffers and resolve each requested ID once per session. */
template <math::floating_point real> void recorder<real>::initialize(const system<real> &system)
{
    const auto &[every, spacing, schedule, selected, velocities, include_start, include_end, labels, cadence,
                 diagnostics] = options_;
    const auto &particles = system.particles();
    if (numeric::nonzero(source_size_))
    {
        return check_source(particles);
    }

    if (spacing && spacing->physical)
    {
        sampler_.emplace(astro::resolve<real>(*spacing, system.units()));
    }
    if (!schedule.empty())
    {
        std::vector<real> times;
        times.reserve(schedule.size());
        for (const auto t : schedule)
        {
            times.push_back(astro::resolve<real>(t, system.units()));
        }
        sampler_.emplace(std::move(times));
    }

    const auto source = particles.ids();
    if (selected.empty())
    {
        all_ids_.assign(source.begin(), source.end());
    }
    else
    {
        resolve_particles(particles);
    }
    source_size_ = source.size();
}

template <math::floating_point real>
void recorder<real>::resolve_particles(const particle::particle_batch<real> &particles)
{
    slots_.clear();
    slots_.reserve(options_.particles.size());
    for (const auto id : options_.particles)
    {
        slots_.push_back(particles.slot_for(id));
    }
    selected_.resize(slots_.size());
}

/** Reject a changed particle layout before reusing cached slots. */
template <math::floating_point real>
void recorder<real>::check_source(const particle::particle_batch<real> &particles) const
{
    const auto source = particles.ids();
    const auto selected = ids();
    if (source.size() != source_size_)
    {
        throw std::invalid_argument("Reset recorder after changing systems");
    }
    for (std::size_t i = 0; i < selected.size(); ++i)
    {
        if (source[slots_.empty() ? i : slots_[i]] != selected[i])
        {
            throw std::invalid_argument("Recorded particle order changed");
        }
    }
}

template <math::floating_point real> void recorder<real>::check_state(real time, const ode::state<real> &state) const
{
    if (numeric::zero(source_size_))
    {
        throw std::logic_error("Initialize recorder before sampling");
    }
    const bool compatible = state.valid_size() && state.size() == source_size_;
    if (!compatible)
    {
        throw std::invalid_argument("Recording state does not match system");
    }
    const bool rewind = observed_time_ && time < *observed_time_;
    if (!numeric::finite(time) || rewind)
    {
        throw std::invalid_argument("Invalid recording time or missing recorder reset");
    }
}

template <math::floating_point real> const ode::state<real> &recorder<real>::selection(const ode::state<real> &state)
{
    if (slots_.empty())
    {
        return state;
    }
    const auto &[pos, vel] = state;
    auto &[selected_pos, selected_vel] = selected_;
    for (std::size_t i = 0; i < slots_.size(); ++i)
    {
        selected_pos.set(i, pos.at(slots_[i]));
        if (options_.save_velocities || sampler_)
        {
            selected_vel.set(i, vel.at(slots_[i]));
        }
    }
    return selected_;
}

/** Skip a shared boundary and publish counters only after the destination succeeds. */
template <math::floating_point real>
void recorder<real>::publish(real time, const ode::state<real> &state, recording_storage<real> auto &storage)
{
    if (last_time_ && numeric::equal_to(time, *last_time_))
    {
        return;
    }
    storage.append(time, state);
    last_time_ = time;
    ++samples_;
}

template <math::floating_point real>
void recorder<real>::initial(real time, const ode::state<real> &state, recording_storage<real> auto &storage)
{
    const auto &[every, spacing, schedule, selected, velocities, include_start, include_end, labels, cadence,
                 diagnostics] = options_;
    check_state(time, state);
    if constexpr (!detail::diagnostic_storage<decltype(storage), real>)
    {
        if (options_.diagnostic_interval())
        {
            throw std::invalid_argument("This destination cannot store solver diagnostics");
        }
    }

    /* Set up storage before the first sample, even when the initial frame is disabled. */
    if constexpr (requires { storage.initialize(ids(), velocities); })
    {
        if (!observed_time_)
        {
            storage.initialize(ids(), velocities);
        }
    }
    detail::check_destination(storage, ids(), velocities);
    const auto &source = selection(state);
    const bool scheduled = sampler_ && sampler_->begin(time, source);
    const bool first = include_start && !observed_time_;
    if (scheduled || first)
    {
        publish(time, source, storage);
    }
    observed_time_ = time;
}

/** Only accepted steps advance the cadence. Boundary samples leave it unchanged. */
template <math::floating_point real>
void recorder<real>::sample(real time, const ode::state<real> &state, recording_storage<real> auto &storage)
{
    check_state(time, state);
    ++steps_;
    auto emit = [&](real t, const auto &data) { publish(t, data, storage); };
    if (sampler_)
    {
        sampler_->sample(time, selection(state), emit);
    }
    else if (numeric::zero(steps_ % options_.save_every))
    {
        publish(time, selection(state), storage);
    }
    observed_time_ = time;
}

template <math::floating_point real>
void recorder<real>::sample(const auto &solver, recording_storage<real> auto &storage)
{
    sample(solver.get_t(), solver.get_sol(), storage);
    if constexpr (detail::diagnostic_storage<decltype(storage), real>)
    {
        const auto every = options_.diagnostic_interval();
        if (every && steps_ % every == 0)
        {
            storage.append_diagnostic(solver.get_t(), solver.get_last_dt(), current_counts(solver),
                                      options_.resolved_diagnostics());
        }
    }
}

template <math::floating_point real>
void recorder<real>::final(real time, const ode::state<real> &state, recording_storage<real> auto &storage)
{
    check_state(time, state);
    if (options_.final)
    {
        publish(time, selection(state), storage);
    }
    observed_time_ = time;
}
} // namespace astro::nbody
