#pragma once

#include "physical_bodies.h"

namespace astro::nbody
{
/** Borrow current solver state, including changes after construction of this view. */
template <typename Simulation> class physical_simulation : public physical_bodies<Simulation>
{
    using bodies = physical_bodies<Simulation>;
    using bodies::scales_;
    using bodies::source_;

  public:
    using bodies::bodies;

    [[nodiscard]] auto time() const
    {
        return units::restore<units::second_t>(scales_, source_.time());
    }
    [[nodiscard]] auto timestep() const
    {
        return units::restore<units::second_t>(scales_, source_.timestep());
    }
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
};
} // namespace astro::nbody
