#pragma once

#include "core/units/system/output.h"
#include "core/particle/particle_id.h"

namespace astro::nbody
{
    /** Borrow current solver state, including changes after construction of this view. */
    template<typename Simulation>
    class physical_simulation
    {
        const Simulation& source_;
        unit_system scales_;
        friend Simulation;
        explicit physical_simulation(const Simulation& source) : source_(source), scales_(source.units()) {}

    public:
        [[nodiscard]] auto time() const { return units::restore<units::second_t>(scales_, source_.time()); }
        [[nodiscard]] auto timestep() const { return units::restore<units::second_t>(scales_, source_.timestep()); }
        [[nodiscard]] auto softening() const
        {
            return units::restore<units::meter_t>(scales_, source_.softening());
        }

        [[nodiscard]] auto position(particle::particle_id id) const
        {
            return units::restore<units::meter_t>(scales_, source_.position(id));
        }

        [[nodiscard]] auto velocity(particle::particle_id id) const
        {
            return units::restore<units::meter_per_second>(scales_, source_.velocity(id));
        }

        [[nodiscard]] auto mass(particle::particle_id id) const
        {
            return units::restore<units::kilogram_t>(scales_, source_.mass(id));
        }

        [[nodiscard]] auto radius(particle::particle_id id) const
        {
            return units::restore<units::meter_t>(scales_, source_.radius(id));
        }

        [[nodiscard]] auto mu(particle::particle_id id) const
        {
            return units::restore<units::meter_cubed_per_second_squared>(scales_, source_.mu(id));
        }
    };
}
