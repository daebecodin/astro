/** @file
 * Project and cache numerical histories while retaining undefined orbital samples as gaps.
 */
#pragma once

namespace plots
{
    /// Borrow a nonempty trajectory and resolve units without computing energies.
    template<astro::math::floating_point R>
    measurements<R>::measurements(const history& source) : source_(source)
    {
        initialize();
    }

    /// Resolve the recorded base symbols and derive labels for physical measurements.
    template<astro::math::floating_point R>
    void measurements<R>::initialize()
    {
        if (!source_.frame_count()) throw std::invalid_argument("Expected recorded frames");
        const auto labels = detail::labels(source_);
        const auto& [length, mass, time] = labels;
        length_ = length;
        time_ = time;
        if (!mass.empty() && !length.empty() && !time.empty())
        {
            momentum_ = mass + " " + length + "/" + time;
            angular_ = mass + " " + length + "^2/" + time;
            energy_ = detail::energy_unit(labels);
        }
    }

    /// Return the original saved epochs in simulation units.
    template<astro::math::floating_point R>
    series measurements<R>::time() const
    {
        if (clock_.empty())
        {
            std::vector<double> t;
            t.reserve(source_.frame_count());
            for (std::size_t i = 0; i < source_.frame_count(); ++i)
                t.push_back(trajectory::detail::coordinate(source_.time(i)));
            clock_ = series("Time", t, time_);
        }
        return clock_;
    }

    /// Cache per-frame reductions without evaluating the pair potential.
    template<astro::math::floating_point R>
    const auto& measurements<R>::frames() const
    {
        if (!frames_.empty()) return frames_;
        if (!source_.has_velocities())
            throw std::invalid_argument("Use sim.run() or record with velocities = true");
        const astro::analysis::detail::recorded_system system(source_);
        decltype(frames_) result;
        result.reserve(source_.frame_count());
        for (std::size_t i = 0; i < source_.frame_count(); ++i)
        {
            const auto sample = system.at(i);
            result.push_back({source_.time(i), sample.kinetic_energy(), R{}, sample.linear_momentum(),
                              sample.angular_momentum(), sample.center_of_mass(),
                              sample.center_of_mass_velocity()});
        }
        frames_ = std::move(result);
        return frames_;
    }

    /** Keep the quadratic pair potential out of momentum and center-only queries. */
    template<astro::math::floating_point R>
    void measurements<R>::compute_energy() const
    {
        if (computed_energy_) return;
        (void)frames();
        const astro::analysis::detail::recorded_system system(source_);
        for (std::size_t i = 0; i < frames_.size(); ++i)
        {
            auto& [t,k,u,p,l,c,v] = frames_[i];
            u = system.at(i).potential_energy();
        }
        computed_energy_ = true;
    }

    /// Project a scalar quantity over frames in their original recorded order.
    template<astro::math::floating_point R>
    series measurements<R>::column(std::string name, std::string unit, auto project) const
    {
        return detail::numeric_column(std::move(name), frames() | std::views::transform(project), unit);
    }

    /// Require the first frame to coincide with the run start for drift calculations.
    template<astro::math::floating_point R>
    void measurements<R>::check_baseline() const
    {
        const auto& [settings, start, end, counts, samples, interrupted] = *source_.metadata();
        if (source_.time(0) != start)
            throw std::invalid_argument("Drift requires the run start. Record with initial = true");
    }

    /// Compare each frame with the recorded run start using the requested conservation metric.
    template<astro::math::floating_point R>
    series measurements<R>::drift(std::string name, std::string unit, auto project) const
    {
        check_baseline();
        return column(std::move(name), unit, [&](const auto& frame) {
            return project(astro::analysis::conservation(frames().front(), frame));
        });
    }

    /// Split a vector quantity into a shared XYZ group with common units.
    template<astro::math::floating_point R>
    group measurements<R>::components(std::string name, std::string unit, auto project) const
    {
        auto component = [&](std::string axis, auto select) {
            return column(axis, unit, [&](const auto& frame) { return select(project(frame)); });
        };
        return group(name, {
            component("X", [](auto v) { const auto [x,y,z] = v; return x; }),
            component("Y", [](auto v) { const auto [x,y,z] = v; return y; }),
            component("Z", [](auto v) { const auto [x,y,z] = v; return z; })});
    }

    /// Return the sum of one half mass times speed squared in the recorded frame.
    template<astro::math::floating_point R>
    series measurements<R>::kinetic_energy() const
    {
        return column("Kinetic energy", energy_, &astro::analysis::measurements<R>::kinetic);
    }

    /// Return the pair potential with the recorded gravitational constant and softening.
    template<astro::math::floating_point R>
    series measurements<R>::potential_energy() const
    {
        compute_energy();
        return column("Potential energy", energy_, &astro::analysis::measurements<R>::potential);
    }

    /// Return kinetic plus potential energy at each saved epoch.
    template<astro::math::floating_point R>
    series measurements<R>::total_energy() const
    {
        compute_energy();
        return column("Total energy", energy_, [](const auto& frame) { return frame.energy(); });
    }

    /// Return signed (E − E₀) / |E₀| and reject a missing or zero baseline.
    template<astro::math::floating_point R>
    series measurements<R>::energy_error() const
    {
        compute_energy();
        check_baseline();
        const R initial = frames().front().energy();
        if (astro::numeric::zero(initial))
            throw std::domain_error("Relative energy error requires nonzero initial energy");
        return column("Signed relative energy error", {}, [initial](const auto& frame) {
            return (frame.energy() - initial) / std::abs(initial);
        });
    }

    /// Return the XYZ components of the sum of mass times velocity.
    template<astro::math::floating_point R>
    group measurements<R>::linear_momentum() const
    {
        return components("Linear momentum", momentum_, [](const auto& frame) {
            const auto& [t,k,u,p,l,c,v] = frame;
            return p;
        });
    }

    /// Return angular momentum components about the center of mass.
    template<astro::math::floating_point R>
    group measurements<R>::angular_momentum() const
    {
        return components("Angular momentum", angular_, [](const auto& frame) {
            const auto& [t,k,u,p,l,c,v] = frame;
            return l;
        });
    }

    /// Return the magnitude of the linear momentum change since the initial frame.
    template<astro::math::floating_point R>
    series measurements<R>::momentum_error() const
    {
        return drift("Linear momentum drift", momentum_, [](const auto& error) {
            const auto& [t,e,r,p,l,c] = error;
            return p;
        });
    }

    /// Return the magnitude of the angular momentum change since the initial frame.
    template<astro::math::floating_point R>
    series measurements<R>::angular_momentum_error() const
    {
        return drift("Angular momentum drift", angular_, [](const auto& error) {
            const auto& [t,e,r,p,l,c] = error;
            return l;
        });
    }

    /// Measure displacement from the expected inertial path R₀ + V₀ (t − t₀).
    template<astro::math::floating_point R>
    series measurements<R>::center_of_mass_drift() const
    {
        return drift("Center of mass drift", length_, [](const auto& error) {
            const auto& [t,e,r,p,l,c] = error;
            return c;
        });
    }

    /** Recover target elements relative to the primary, using radians and gaps for undefined values. */
    template<class R>
    orbit::orbit(const astro::nbody::trajectory<R>& history, astro::particle::particle_id primary,
                 astro::particle::particle_id target)
    {
        const auto [length, mass, unit] = detail::labels(history);
        using element = astro::math::orbit::orbital_elements<R>;
        const astro::analysis::detail::recorded_pair pair(history, primary, target);
        std::vector<element> elements;
        elements.reserve(history.frame_count());
        const auto gap = std::numeric_limits<R>::quiet_NaN();
        for (std::size_t i = 0; i < history.frame_count(); ++i)
        {
            const auto sample = pair.at(i);
            const auto mu = sample.mu();
            try
            {
                auto values = astro::math::orbit::cartesian_to_keplerian(
                    sample.position(), sample.velocity(), mu);
                auto& [a,e,inc,node,peri,phase,period] = values;
                if (!std::isfinite(a)) a = gap;
                if (astro::numeric::zero(e)) peri = gap;
                if (inc == 0 || inc == std::numbers::pi_v<R>) node = gap;
                elements.push_back(values);
            }
            catch (const std::domain_error&)
            {
                // A collision or degenerate orbit leaves a gap at this epoch.
                elements.push_back({gap, gap, gap, gap, gap, gap, std::nullopt});
            }
        }
        auto field = [&](std::string name, auto member, std::string label = {}) {
            return detail::numeric_column(name, elements | std::views::transform(member), label);
        };
        time = measurements(history).time();
        semi_major_axis = field("Semimajor axis", &element::semi_major_axis, length);
        eccentricity = field("Eccentricity", &element::eccentricity);
        inclination = field("Inclination", &element::inclination, "rad");
        longitude_of_ascending_node = field("Ascending node", &element::longitude_of_ascending_node, "rad");
        argument_of_periapsis = field("Argument of periapsis", &element::argument_of_periapsis, "rad");
        true_anomaly = field("True anomaly", &element::true_anomaly, "rad");
        period = field("Orbital period", &element::orbital_period, unit);
    }
}
