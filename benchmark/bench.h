/** @file
 * Register solver configurations and run independent timed trials and instrumented traces.
 */
#pragma once

#include "results.h"
#include <chrono>
#include <functional>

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

    template<math::floating_point R = double>
    class bench
    {
        using source = std::shared_ptr<const nbody::system<R>>;
        using result = bench_result<R>;
        using task = std::function<void(result&, R, bool)>;
        source system_;
        bench_options options_;
        using job = std::pair<result, task>;
        std::vector<job> jobs_;
        std::optional<job> reference_;

        /// Register an independent solver factory outside the timed integration loop.
        template<class Solver>
        void add(R step, std::optional<tolerance> error);
        /// Dispatch a solver identifier and expand tolerance choices for adaptive methods.
        void register_method(integrator id, R step, std::span<const tolerance> errors);
        /// Capture wall timestamps at accepted steps and optionally resample on a physical grid.
        template<class Solver>
        static void profile(result& row, nbody::simulation<R, Solver>& sim, const source& initial,
                            R duration, const bench_options& options);

        public:
            /// Start an empty comparison with an immutable source and a validated trial policy.
            explicit bench(source initial, bench_options options = {});
            /// Expand the fixed-size sweep into independent solver settings.
            template<std::size_t I, std::size_t S, std::size_t T>
            bench(source initial, const astro::methods<I,S,T>& methods, bench_options options = {});

            /// Copy a named particle batch or take ownership of a temporary for incremental registration.
            explicit bench(particle::particle_batch<R> bodies, bench_options options = {})
                : bench(nbody::make_system(bodies), options) {}

            /// Build one immutable default system for all requested settings.
            template<std::size_t I, std::size_t S, std::size_t T>
            bench(particle::particle_batch<R> bodies, const astro::methods<I,S,T>& methods,
                  bench_options options = {})
                : bench(nbody::make_system(bodies), methods, options) {}

            /// Register a solver with its default controller and the supplied initial step.
            template<class Solver>
            bench& against(time_input step)
            {
                add<Solver>(system_->time_value(step), {});
                return *this;
            }
            /// Register an adaptive solver with explicit error tolerances.
            template<class Solver>
            bench& against(time_input step, tolerance error)
            {
                add<Solver>(system_->time_value(step), error);
                return *this;
            }
            /// Select a numerical comparison solution sampled on the same physical grid.
            template<class Solver>
            bench& reference(time_input step, std::optional<tolerance> error = {});
            /// Register a fresh solver configuration for each supplied step and tolerance.
            template<class Solver, std::size_t S, std::size_t T = 0>
            bench& against(const steps<S>& sizes, const tolerances<T>& errors = {});
            /// Interleave warmups and trials before recording one separate profile per setting.
            [[nodiscard]] std::vector<result> run(time_input span) const;
    };
}

#include "bench.tpp"
