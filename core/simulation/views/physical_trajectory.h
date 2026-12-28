#pragma once

#include "physical_bodies.h"
#include "physical_diagnostics.h"
#include "physical_frame.h"

namespace astro::nbody
{
/** Borrow the trajectory. Lazy ranges capture the source and scales independently of this view. */
template <typename History> class physical_trajectory : public physical_bodies<History>
{
    using bodies = physical_bodies<History>;
    using bodies::scales_;
    using bodies::source_;

    template <units::unit_type U, typename Get> auto samples(Get get) const
    {
        return std::views::iota(0uz, source_.frame_count()) |
               std::views::transform([source = &source_, scales = scales_, get](std::size_t i) {
                   return units::restore<U>(scales, get(*source, i));
               });
    }

  public:
    using bodies::bodies;

    [[nodiscard]] auto ids() const
    {
        return source_.ids();
    }
    [[nodiscard]] auto frame_count() const
    {
        return source_.frame_count();
    }
    [[nodiscard]] auto has_velocities() const
    {
        return source_.has_velocities();
    }
    [[nodiscard]] auto frame(std::size_t i) const
    {
        return physical_frame<History>{source_, scales_, i};
    }
    [[nodiscard]] auto time(std::size_t i) const
    {
        return units::restore<units::second_t>(scales_, source_.time(i));
    }
    [[nodiscard]] auto position(std::size_t i, particle::particle_id id) const
    {
        return units::restore<units::meter_t>(scales_, source_.position(i, id));
    }
    [[nodiscard]] auto velocity(std::size_t i, particle::particle_id id) const
    {
        return units::restore<units::meter_per_second>(scales_, source_.velocity(i, id));
    }
    [[nodiscard]] auto times() const
    {
        return samples<units::second_t>([](const auto &h, auto i) { return h.time(i); });
    }
    [[nodiscard]] auto path(particle::particle_id id) const
    {
        return samples<units::meter_t>(
            [slot = source_.slot_for(id)](const auto &h, auto i) { return h.coordinate(i, slot, false); });
    }
    [[nodiscard]] auto velocities(particle::particle_id id) const
    {
        detail::check_velocities(has_velocities());
        return samples<units::meter_per_second>(
            [slot = source_.slot_for(id)](const auto &h, auto i) { return h.coordinate(i, slot, true); });
    }
    [[nodiscard]] auto diagnostics() const
    {
        return physical_diagnostics{source_.diagnostics(), scales_, source_.diagnostic_settings().save_every};
    }
};
} // namespace astro::nbody
