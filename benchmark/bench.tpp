/** @file
 * Expand method sweeps and separate monotonic solve timing from state capture.
 */
#pragma once

namespace astro
{
/// Retain the immutable source and validate trial counts and sampling intervals.
template <math::floating_point R>
bench<R>::bench(source initial, bench_options options) : system_(std::move(initial)), options_(options)
{
    const auto &[trials, warmup, every, interval, diagnostics] = options;
    if (!system_ || !trials || !every || warmup >= SIZE_MAX - trials)
    {
        throw std::invalid_argument("Expected system, positive trials and sampling cadence");
    }
    if (interval)
    {
        ode::check_timestep(system_->time_value(*interval));
    }
}

/// Expand the fixed-size sweep into independent solver settings.
template <math::floating_point R>
template <std::size_t I, std::size_t S, std::size_t T>
bench<R>::bench(source initial, const astro::methods<I, S, T> &methods, bench_options options)
    : bench(std::move(initial), options)
{
    const auto &[ids, sizes, errors] = methods;
    const auto &[solvers] = ids;
    const auto &[times] = sizes;
    const auto &[settings] = errors;
    for (auto id : solvers)
    {
        for (auto dt : times)
        {
            register_method(id, system_->time_value(dt), settings);
        }
    }
}

/// Dispatch a solver identifier and expand tolerance choices for adaptive methods.
template <math::floating_point R>
void bench<R>::register_method(integrator id, R step, std::span<const tolerance> errors)
{
    using F = ode::fixed<R>;
    using A = ode::adaptive<R>;
    auto adaptive_method = [&]<class Solver>() {
        if (errors.empty())
        {
            add<Solver>(step, {});
        }
        for (auto error : errors)
        {
            add<Solver>(step, error);
        }
    };
    using enum integrator;
    switch (id)
    {
    case euler:
        return add<typename F::euler>(step, {});
    case euler_cromer:
        return add<typename F::euler_cromer>(step, {});
    case leapfrog:
        return add<typename F::leapfrog>(step, {});
    case rk4:
        return add<typename F::rk4>(step, {});
    case adams_bashforth:
        return add<typename F::adams_bashforth>(step, {});
    case whfast:
        return add<typename F::whfast>(step, {});
    case rkf45:
        return adaptive_method.template operator()<typename A::rkf45>();
    case dopri54:
        return adaptive_method.template operator()<typename A::dopri54>();
    case rkf78:
        return adaptive_method.template operator()<typename A::rkf78>();
    case vern65:
        return adaptive_method.template operator()<typename A::vern65>();
    case gr15:
        return adaptive_method.template operator()<typename A::gr15>();
    }
    throw std::invalid_argument("Unknown integrator");
}

/// Select a numerical comparison solution sampled on the same physical grid.
template <math::floating_point R>
template <class Solver>
bench<R> &bench<R>::reference(time_input step, std::optional<tolerance> error)
{
    const auto &[count, warmup, every, interval, diagnostics] = options_;
    if (!interval)
    {
        throw std::invalid_argument("Reference comparison needs a common save_interval");
    }
    add<Solver>(system_->time_value(step), error);
    reference_ = std::move(jobs_.back());
    jobs_.pop_back();
    return *this;
}

/// Register a fresh solver configuration for each supplied step and tolerance.
template <math::floating_point R>
template <class Solver, std::size_t S, std::size_t T>
bench<R> &bench<R>::against(const steps<S> &sizes, const tolerances<T> &errors)
{
    const auto &[times] = sizes;
    const auto &[settings] = errors;
    for (auto dt : times)
    {
        if constexpr (T == 0)
        {
            against<Solver>(dt);
        }
        for (auto error : settings)
        {
            against<Solver>(dt, error);
        }
    }
    return *this;
}

/** Dispatch once per trial. No erased callback runs inside the force loop. */
template <math::floating_point R> template <class Solver> void bench<R>::add(R step, std::optional<tolerance> error)
{
    Solver prototype(step);
    if (error)
    {
        if constexpr (requires { prototype.get_atol(); })
        {
            const auto &[relative, absolute] = *error;
            prototype.set_tolerances(absolute.value_or(prototype.get_atol()), relative);
        }
        else
        {
            throw std::invalid_argument("Fixed integrators do not accept tolerances");
        }
    }
    result entry{prototype.get_method(), step, error};
    jobs_.emplace_back(std::move(entry),
                       [initial = system_, options = options_, prototype](result &row, R duration, bool trace) {
                           nbody::simulation sim(initial, prototype);
                           if (trace)
                           {
                               return profile(row, sim, initial, duration, options);
                           }
                           using clock = std::chrono::steady_clock;
                           const auto start = clock::now();
                           if constexpr (std::derived_from<Solver, ode::ode_fixed<Solver, R>>)
                           {
                               sim.solve(duration, ode::endpoint_policy::exact);
                           }
                           else
                           {
                               sim.solve(duration);
                           }
                           const std::chrono::duration<double> elapsed = clock::now() - start;
                           if (!ode::detail::solve_done(sim.time(), sim.solver().get_last_dt(), duration))
                           {
                               throw std::runtime_error("Incomplete timed solve");
                           }
                           ode::check_sol_integrity(sim.state());
                           row.add_trial(elapsed.count());
                       });
}

/** Inclusive timestamps precede copying. Interpolated samples have no wall clock. */
template <math::floating_point R>
template <class Solver>
void bench<R>::profile(result &row, nbody::simulation<R, Solver> &sim, const source &initial, R duration,
                       const bench_options &options)
{
    using clock = std::chrono::steady_clock;
    auto [path, grid, wall] = row.recordings();
    const auto &[count, warmup, every, interval, diagnostics] = options;
    std::optional<nbody::recorder<R>> sampler;
    if (interval)
    {
        sampler.emplace(nbody::record_options{.save_interval = interval, .velocities = true});
        grid.emplace(initial->particles().ids(), true);
        sampler->begin_run(initial, sim.solver());
        sampler->initial(sim.time(), sim.state(), *grid);
    }
    wall.push_back(0);
    double last{};
    const auto start = clock::now();
    path = sim.profile(duration,
                       {.save_every = every, .velocities = true, .diagnostics_every = diagnostics ? every : 0}, [&] {
                           last = std::chrono::duration<double>(clock::now() - start).count();
                           if (sim.solver().get_nstep() % every == 0)
                           {
                               wall.push_back(last);
                           }
                           if (sampler)
                           {
                               sampler->sample(sim.solver(), *grid);
                           }
                       });
    if (wall.size() < path->frame_count())
    {
        wall.push_back(last);
    }
    if (wall.size() != path->frame_count() ||
        !ode::detail::solve_done(sim.time(), sim.solver().get_last_dt(), duration))
    {
        throw std::runtime_error("Incomplete benchmark trace");
    }
    ode::check_sol_integrity(sim.state());
    if (sampler)
    {
        sampler->final(sim.time(), sim.state(), *grid);
        sampler->end_run(sim.solver(), *grid);
    }
    row.summarize();
}

/// Interleave warmups and trials before recording one separate profile per setting.
template <math::floating_point R> auto bench<R>::run(time_input span) const -> std::vector<result>
{
    const R duration = system_->time_value(span);
    ode::detail::target_time(R{}, duration);
    if (jobs_.empty())
    {
        throw std::invalid_argument("Register at least one method");
    }
    const auto &[trials, warmup, every, interval, diagnostics] = options_;
    std::vector<result> rows;
    for (const auto &[entry, execute] : jobs_)
    {
        rows.push_back(entry);
    }
    std::shared_ptr<result> baseline;
    if (reference_)
    {
        const auto &[entry, execute] = *reference_;
        baseline = std::make_shared<result>(entry);
        execute(*baseline, duration, true);
    }
    for (std::size_t round = 0; round <= warmup + trials; ++round)
    {
        for (std::size_t j = 0; j < rows.size(); ++j)
        {
            const auto i = (round + j) % rows.size();
            const auto &[entry, execute] = jobs_[i];
            auto [times, failure] = rows[i].status();
            if (!failure.empty())
            {
                continue;
            }
            try
            {
                execute(rows[i], duration, round == warmup + trials);
                if (round < warmup)
                {
                    times.clear();
                }
                if (baseline && round == warmup + trials)
                {
                    rows[i].compare(baseline);
                }
            }
            catch (const std::exception &error)
            {
                failure = error.what();
            }
        }
    }
    return rows;
}
} // namespace astro
