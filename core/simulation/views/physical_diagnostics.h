#pragma once

#include "core/simulation/recording/diagnostics.h"
#include "core/units/system/output.h"

#include <ranges>
#include <span>

namespace astro::nbody
{
    /** Borrow the recorded columns. Diagnostics follow accepted steps independently of frames. */
    template<math::floating_point R>
    class physical_diagnostics
    {
        const diagnostic_history<R>& data_;
        unit_system scales_;
        std::size_t cadence_;

        auto durations(const std::vector<R>& column) const
        {
            return column | std::views::transform([scales = scales_](R t) {
                return units::restore<units::second_t>(scales, t);
            });
        }

    public:
        physical_diagnostics(const diagnostic_history<R>&&, unit_system, std::size_t) = delete;
        physical_diagnostics(const diagnostic_history<R>& data, unit_system scales, std::size_t every)
            : data_(data), scales_(scales), cadence_(every) {}

        [[nodiscard]] auto times() const { return durations(data_.times); }
        [[nodiscard]] auto timesteps() const { return durations(data_.timesteps); }
        [[nodiscard]] auto evaluations() const { return std::span{data_.evaluations}; }
        [[nodiscard]] auto rejections() const { return std::span{data_.rejections}; }

        /** The first sample follows exactly save_every accepted steps in this recording. */
        [[nodiscard]] auto accepted_steps() const
        {
            return std::views::iota(std::size_t{}, data_.times.size())
                | std::views::transform([every = cadence_](std::size_t i) { return (i + 1) * every; });
        }
    };
}
