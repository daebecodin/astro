/** @file
 * Adapt recorded energies, conservation errors, orbital elements and solver diagnostics.
 */
#pragma once

#include "trajectory.h"
#include "core/analysis/system/conservation.h"
#include "core/analysis/orbit/orbital.h"

namespace astro::io
{
    template<math::floating_point R> class hdf5_reader;
}

namespace plots
{
    /** Borrows an immutable history. Returned datasets independently own their samples. */
    template<astro::math::floating_point R>
    class measurements
    {
        using history = astro::nbody::trajectory<R>;
        std::shared_ptr<const history> owned_;
        const history& source_;
        std::string length_, time_, momentum_, angular_, energy_;
        mutable series clock_;
        mutable bool computed_energy_{};
        mutable std::vector<astro::analysis::measurements<R>> frames_;

        /// Project a scalar quantity over frames in their original recorded order.
        series column(std::string name, std::string unit, auto project) const;
        /// Compare each frame with the recorded run start using the requested conservation metric.
        series drift(std::string name, std::string unit, auto project) const;
        /// Split a vector quantity into a shared XYZ group with common units.
        group components(std::string name, std::string unit, auto project) const;
        /// Resolve the recorded base symbols and derive labels for physical measurements.
        void initialize();
        /// Require the first frame to coincide with the run start for drift calculations.
        void check_baseline() const;
        /// Cache per-frame reductions without evaluating the pair potential.
        const auto& frames() const;
        /// Evaluate and cache the softened pair potential once per frame on first use.
        void compute_energy() const;

        public:
            /// Borrow a nonempty trajectory and resolve units without computing energies.
            explicit measurements(const history& source);
            /// Prevent a borrowed adapter from outliving a temporary trajectory.
            measurements(const history&&) = delete;
            /** Reading once restores selected masses, reference scales and all frames. */
            explicit measurements(const astro::io::hdf5_reader<R>& file)
                : owned_(std::make_shared<const history>(file.read())), source_(*owned_)
            {
                initialize();
            }
            /// Return the original saved epochs in simulation units.
            series time() const;
            /// Return the sum of one half mass times speed squared in the recorded frame.
            series kinetic_energy() const;
            /// Return the pair potential with the recorded gravitational constant and softening.
            series potential_energy() const;
            /// Return kinetic plus potential energy at each saved epoch.
            series total_energy() const;
            /// Return signed (E − E₀) / |E₀| and reject a missing or zero baseline.
            series energy_error() const;
            /// Return the XYZ components of the sum of mass times velocity.
            group linear_momentum() const;
            /// Return angular momentum components about the center of mass.
            group angular_momentum() const;
            /// Return the magnitude of the linear momentum change since the initial frame.
            series momentum_error() const;
            /// Return the magnitude of the angular momentum change since the initial frame.
            series angular_momentum_error() const;
            /// Measure displacement from the expected inertial path R₀ + V₀ (t − t₀).
            series center_of_mass_drift() const;
    };

    namespace detail
    {
        /// Convert numerical samples to plotting precision and preserve missing values as gaps.
        inline series numeric_column(std::string name, const auto& values, std::string unit = {})
        {
            if (values.empty()) throw std::invalid_argument("No recorded samples for " + name);
            std::vector<double> data;
            data.reserve(values.size());
            for (const auto& value : values)
            {
                if constexpr (requires { value.has_value(); })
                    data.push_back(value ? trajectory::detail::coordinate(*value)
                                         : std::numeric_limits<double>::quiet_NaN());
                else data.push_back(trajectory::detail::coordinate(value));
            }
            return series(std::move(name), data, std::move(unit));
        }
    }

    /** The solver clock is independent of the trajectory sampling grid. */
    struct diagnostics
    {
        series time, timestep, evaluations, rejections;
        /// Extract solver counters and step sizes on their independent accepted-step clock.
        explicit diagnostics(const auto& history)
        {
            const auto& [times, steps, calls, rejected] = history.diagnostics();
            const auto [length, mass, unit] = detail::labels(history);
            time = detail::numeric_column("Diagnostic time", times, unit);
            if (!steps.empty()) timestep = detail::numeric_column("Step size", steps, unit);
            if (!calls.empty()) evaluations = detail::numeric_column("Force evaluations", calls);
            if (!rejected.empty()) rejections = detail::numeric_column("Rejected attempts", rejected);
        }
    };

    struct orbit
    {
        series time, semi_major_axis, eccentricity, inclination, longitude_of_ascending_node,
               argument_of_periapsis, true_anomaly, period;

        /** Recover target elements relative to the primary, using radians and gaps for undefined values. */
        template<class R>
        orbit(const astro::nbody::trajectory<R>& history, astro::particle::particle_id primary,
              astro::particle::particle_id target);
    };
}

#include "measurements.tpp"
