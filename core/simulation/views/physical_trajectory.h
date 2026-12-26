#pragma once

#include "physical_frame.h"
#include "physical_diagnostics.h"

namespace astro::nbody
{
    /** Borrow the trajectory. Lazy ranges capture the source and scales independently of this view. */
    template<typename History>
    class physical_trajectory
    {
        const History& history_;
        unit_system scales_;
        friend History;
        explicit physical_trajectory(const History& history)
            : history_(history), scales_(history.units()) {}

        template<units::unit_type U, typename Get>
        auto samples(Get get) const
        {
            return std::views::iota(std::size_t{}, history_.frame_count())
                | std::views::transform([source = &history_, scales = scales_, get](std::size_t i) {
                    return units::restore<U>(scales, get(*source, i));
                });
        }

    public:
        [[nodiscard]] auto ids() const { return history_.ids(); }
        [[nodiscard]] auto frame_count() const { return history_.frame_count(); }
        [[nodiscard]] auto has_velocities() const { return history_.has_velocities(); }
        [[nodiscard]] auto frame(std::size_t i) const
        {
            return physical_frame<History>{history_, scales_, i};
        }
        [[nodiscard]] auto time(std::size_t i) const
        {
            return units::restore<units::second_t>(scales_, history_.time(i));
        }
        [[nodiscard]] auto position(std::size_t i, particle::particle_id id) const
        {
            return units::restore<units::meter_t>(scales_, history_.position(i, id));
        }
        [[nodiscard]] auto velocity(std::size_t i, particle::particle_id id) const
        {
            return units::restore<units::meter_per_second>(scales_, history_.velocity(i, id));
        }
        [[nodiscard]] auto mass(particle::particle_id id) const
        {
            return units::restore<units::kilogram_t>(scales_, history_.mass(id));
        }
        [[nodiscard]] auto radius(particle::particle_id id) const
        {
            return units::restore<units::meter_t>(scales_, history_.radius(id));
        }
        [[nodiscard]] auto mu(particle::particle_id id) const
        {
            return units::restore<units::meter_cubed_per_second_squared>(scales_, history_.mu(id));
        }
        [[nodiscard]] auto times() const
        {
            return samples<units::second_t>([](const auto& h, auto i) { return h.time(i); });
        }
        [[nodiscard]] auto path(particle::particle_id id) const
        {
            return samples<units::meter_t>([slot = history_.slot_for(id)](const auto& h, auto i) {
                return h.coordinate(i, slot, false);
            });
        }
        [[nodiscard]] auto velocities(particle::particle_id id) const
        {
            if (!has_velocities())
                throw std::logic_error("Trajectory velocities were not recorded");
            return samples<units::meter_per_second>([slot = history_.slot_for(id)](const auto& h, auto i) {
                return h.coordinate(i, slot, true);
            });
        }
        [[nodiscard]] auto diagnostics() const
        {
            return physical_diagnostics{history_.diagnostics(), scales_, history_.diagnostic_settings().save_every};
        }
    };
}
