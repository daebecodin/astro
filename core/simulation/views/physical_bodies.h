#pragma once

#include "core/particle/particle_id.h"
#include "math/throw_if.h"
#include "units/system/output.h"

namespace astro::nbody
{
/**
 * The part that every physical view shares: a borrowed source, its scales, and the properties
 * of each body that stay fixed during a run.
 *
 * The view points to its source, so the source must stay alive. Temporaries are rejected.
 */
template <typename Source> class physical_bodies
{
  protected:
    const Source &source_;
    unit_system scales_;

    /** Check first, because a source without scales has no units() to return. */
    static unit_system required_scales(const Source &source)
    {
        throw_if(!source.has_physical_units(), "Physical access requires reference scales");
        return source.units();
    }

  public:
    explicit physical_bodies(const Source &source) : source_(source), scales_(required_scales(source))
    {
    }
    physical_bodies(const Source &&) = delete;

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
} // namespace astro::nbody
