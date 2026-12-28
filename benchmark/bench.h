/** @file
 * Register solver configurations and run independent timed trials and instrumented traces.
 */
#pragma once

#include "results.h"
#include <chrono>
#include <functional>
#include <memory>
#include <optional>
#include <utility>
#include <vector>

namespace astro
{
struct bench_options
{
    std::size_t trials = 5;
    std::size_t warmup = 1;
    std::size_t save_every = 1;
    std::optional<time_input> save_interval{};
    bool diagnostics = true;
};

template <math::floating_point R = double> class bench
{
    using source = std::shared_ptr<const nbody::system<R>>;
    using result = bench_result<R>;
    using task = std::function<void(result &, R, bool)>;
    source system_;
    bench_options options_;
    using job = std::pair<result, task>;
    std::vector<job> jobs_;
    std::optional<job> reference_;

    /// Register an independent solver factory outside the timed integration loop.
    template <class Solver> void add(R step, std::optional<tolerance> error);
    /**
     * Register one row per tolerance, in the order given, or a single row with the solver's
     * default tolerances when the list is empty. against() and method sweeps both use this, so
     * the same settings always produce the same rows. A fixed solver rejects any tolerance.
     */
    template <class Solver> void add_each(R step, std::span<const tolerance> errors);
    /// Dispatch a solver identifier. Fixed methods ignore the tolerances of a mixed sweep.
    void register_method(integrator id, R step, std::span<const tolerance> errors);
    /// What one round of the benchmark measures.
    enum class round_type
    {
        warmup,
        timed,
        profile
    };
    /// Warmups come first, then the timed trials, then one profile.
    round_type round_at(std::size_t index) const;
    /// Run one method once and keep only what this round is meant to measure.
    static void run_once(const task &execute, result &row, R duration, round_type round,
                         const std::shared_ptr<const result> &baseline);
    /// Profile the reference solver, if one was selected. An error here ends the benchmark.
    std::shared_ptr<const result> run_reference(R duration) const;
    /// Capture wall timestamps at accepted steps and optionally resample on a physical grid.
    template <class Solver>
    static void profile(result &row, nbody::simulation<R, Solver> &sim, const source &initial, R duration,
                        const bench_options &options);

  public:
    /// Start an empty comparison with an immutable source and a validated trial policy.
    explicit bench(source initial, bench_options options = {});
    /// Expand the fixed-size sweep into independent solver settings.
    template <std::size_t I, std::size_t S, std::size_t T>
    bench(source initial, const astro::methods<I, S, T> &methods, bench_options options = {});

    /// Copy a named particle batch or take ownership of a temporary for incremental registration.
    explicit bench(particle::particle_batch<R> bodies, bench_options options = {})
        : bench(nbody::make_system(bodies), options)
    {
    }

    /// Build one immutable default system for all requested settings.
    template <std::size_t I, std::size_t S, std::size_t T>
    bench(particle::particle_batch<R> bodies, const astro::methods<I, S, T> &methods, bench_options options = {})
        : bench(nbody::make_system(bodies), methods, options)
    {
    }

    /// Register a solver with its default controller and the supplied initial step.
    template <class Solver> bench &against(time_input step)
    {
        add<Solver>(system_->time_value(step), {});
        return *this;
    }
    /// Register an adaptive solver with explicit error tolerances.
    template <class Solver> bench &against(time_input step, tolerance error)
    {
        add<Solver>(system_->time_value(step), error);
        return *this;
    }
    /// Select a numerical comparison solution sampled on the same physical grid.
    template <class Solver> bench &reference(time_input step, std::optional<tolerance> error = {});
    /**
     * Register one row for every combination of step and tolerance.
     *
     * Rows follow the order of the arguments: all tolerances for the first step, then all
     * tolerances for the next one. Each row starts from its own fresh solver.
     *
     *   compare.against<fixed::rk4>(steps{.02, .01});                              // 2 rows
     *   compare.against<adaptive::dopri54>(steps{.02, .01}, tolerances{1e-6, 1e-8}); // 4 rows
     *
     * @param sizes  Fixed timesteps, or the initial timesteps of an adaptive solver.
     * @param errors Tolerances for an adaptive solver. Leave them out to register one row per
     *               step with the solver's default tolerances. Fixed solvers must leave them out.
     * @return This benchmark, so that calls can be chained.
     * @throws std::invalid_argument if a fixed solver is given tolerances.
     *
     * The default is written as tolerances<T>{} because that constructor is explicit, and a
     * plain {} cannot call an explicit constructor.
     */
    template <class Solver, std::size_t S, std::size_t T = 0>
    bench &against(const steps<S> &sizes, const tolerances<T> &errors = tolerances<T>{});
    /// Interleave warmups and trials before recording one separate profile per setting.
    [[nodiscard]] std::vector<result> run(time_input span) const;
};
} // namespace astro

#include "bench.tpp"
