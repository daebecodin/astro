#pragma once

#include "core/simulation/views/access.h"
#include "physical.h"
#include "math/throw_if.h"

namespace astro::analysis
{
/** A borrowed physical analysis interface. Numerical functions remain available in astro::analysis. */
template <typename Source> class analysis_view
{
    const Source &source_;

  public:
    explicit analysis_view(const Source &source) : source_(source)
    {
        throw_if(!source.has_physical_units(), "Physical analysis requires reference scales");
    }
    analysis_view(const Source &&) = delete;

    [[nodiscard]] auto kinetic_energy(auto... args) const
    {
        return physical::kinetic_energy(source_, args...);
    }

    [[nodiscard]] auto potential_energy(auto... args) const
    {
        return physical::potential_energy(source_, args...);
    }

    [[nodiscard]] auto total_energy(auto... args) const
    {
        return physical::total_energy(source_, args...);
    }

    [[nodiscard]] auto linear_momentum(auto... args) const
    {
        return physical::linear_momentum(source_, args...);
    }

    [[nodiscard]] auto angular_momentum(auto... args) const
    {
        return physical::angular_momentum(source_, args...);
    }

    [[nodiscard]] auto center_of_mass(auto... args) const
    {
        return physical::center_of_mass(source_, args...);
    }

    [[nodiscard]] auto center_of_mass_velocity(auto... args) const
    {
        return physical::center_of_mass_velocity(source_, args...);
    }

    [[nodiscard]] auto relative_position(auto... args) const
    {
        return physical::relative_position(source_, args...);
    }

    [[nodiscard]] auto relative_velocity(auto... args) const
    {
        return physical::relative_velocity(source_, args...);
    }

    [[nodiscard]] auto distance(auto... args) const
    {
        return physical::distance(source_, args...);
    }

    [[nodiscard]] auto relative_speed(auto... args) const
    {
        return physical::relative_speed(source_, args...);
    }

    [[nodiscard]] auto radial_velocity(auto... args) const
    {
        return physical::radial_velocity(source_, args...);
    }

    [[nodiscard]] auto specific_angular_momentum(auto... args) const
    {
        return physical::specific_angular_momentum(source_, args...);
    }

    [[nodiscard]] auto specific_orbital_energy(auto... args) const
    {
        return physical::specific_orbital_energy(source_, args...);
    }

    [[nodiscard]] auto inclination(auto... args) const
    {
        return physical::inclination(source_, args...);
    }

    [[nodiscard]] auto longitude_of_ascending_node(auto... args) const
    {
        return physical::longitude_of_ascending_node(source_, args...);
    }

    [[nodiscard]] auto argument_of_periapsis(auto... args) const
    {
        return physical::argument_of_periapsis(source_, args...);
    }

    [[nodiscard]] auto true_anomaly(auto... args) const
    {
        return physical::true_anomaly(source_, args...);
    }

    [[nodiscard]] auto eccentricity(auto... args) const
    {
        return physical::eccentricity(source_, args...);
    }

    [[nodiscard]] auto semi_major_axis(auto... args) const
    {
        return physical::semi_major_axis(source_, args...);
    }

    [[nodiscard]] auto orbital_period(auto... args) const
    {
        return physical::orbital_period(source_, args...);
    }

    [[nodiscard]] auto orbital_elements(auto... args) const
    {
        return physical::orbital_elements(source_, args...);
    }

    [[nodiscard]] auto measure(auto... args) const
    {
        return physical::measure(source_, args...);
    }

    [[nodiscard]] auto conservation() const
        requires requires { physical::conservation(source_); }
    {
        return physical::conservation(source_);
    }
};
} // namespace astro::analysis

namespace astro
{
/**
 * Measure energies, momenta and orbits in physical units.
 *
 *     const auto energy = analyze(history).total_energy();
 *
 * The result borrows `source`, so keep `source` alive while using it. Throws
 * std::invalid_argument if the system has no reference scales.
 */
template <physical_source Source> [[nodiscard]] auto analyze(const Source &source)
{
    return analysis::analysis_view<Source>{source};
}
/** The result would outlive a temporary source. */
template <physical_source Source> auto analyze(const Source &&) = delete;
} // namespace astro
