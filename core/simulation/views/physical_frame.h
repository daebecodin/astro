#pragma once

#include "core/units/system/output.h"
#include "core/particle/particle_id.h"

#include <stdexcept>
#include <vector>

namespace astro::nbody
{
    /** Keep a frame index instead of retaining spans across trajectory growth. */
    template<typename History>
    class physical_frame
    {
        const History& history_;
        unit_system scales_;
        std::size_t index_;

        template<units::unit_type U, typename Field>
        auto materialize(const Field& field) const
        {
            using point = decltype(units::restore<U>(scales_, field.at(0)));
            std::vector<point> result;
            result.reserve(history_.particle_count());
            for (std::size_t i = 0; i < history_.particle_count(); ++i)
                result.push_back(units::restore<U>(scales_, field.at(i)));
            return result;
        }

        template<typename> friend class physical_trajectory;
        physical_frame(const History& history, unit_system scales, std::size_t index)
            : history_(history), scales_(scales), index_(index)
        {
            if (index >= history.frame_count())
                throw std::out_of_range("Unknown trajectory frame");
        }

    public:
        [[nodiscard]] auto ids() const { return history_.ids(); }
        [[nodiscard]] auto time() const
        {
            return units::restore<units::second_t>(scales_, history_.time(index_));
        }
        [[nodiscard]] auto position(particle::particle_id id) const
        {
            return units::restore<units::meter_t>(scales_, history_.position(index_, id));
        }
        [[nodiscard]] auto velocity(particle::particle_id id) const
        {
            return units::restore<units::meter_per_second>(scales_, history_.velocity(index_, id));
        }
        [[nodiscard]] auto positions() const
        {
            return materialize<units::meter_t>(history_.frame(index_).positions);
        }
        [[nodiscard]] auto velocities() const
        {
            const auto [time, positions, velocities] = history_.frame(index_);
            if (!velocities)
                throw std::logic_error("Trajectory velocities were not recorded");
            return materialize<units::meter_per_second>(*velocities);
        }
    };
}
