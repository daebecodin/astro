#pragma once

#include "core/analysis/system/conservation.h"
#include "units/system/output.h"
#include "core/analysis/orbit/orbital.h"
#include "core/physics/orbit/quantity_kepler.h"

namespace astro::analysis::physical
{
    namespace detail
    {
        unit_system references(const auto& source)
        {
            if (!source.has_physical_units())
                throw std::invalid_argument("Physical measurements require reference scales");
            return source.units();
        }

        using units::output_real;
        using units::restore;

        /** Resolve the frame once per request. Convert each result directly into the output series. */
        template<typename Evaluate>
        struct projection
        {
            unit_system scales;
            Evaluate evaluate;

            auto timestamp(math::floating_point auto t) const { return detail::restore<units::second_t>(scales, t); }
            auto operator()(const auto& frame) const { return evaluate(scales, frame); }
        };

        template<template<typename> class Function, typename Evaluate>
        constexpr auto physical_function(Evaluate evaluate)
        {
            return [evaluate](const auto& source, auto... args) {
                using transform = projection<Evaluate>;
                return Function<transform>{{references(source), evaluate}}(source, args...);
            };
        }

        template<units::unit_type U, template<typename> class Function, typename Evaluate>
        constexpr auto measurement(Function<Evaluate> raw)
        {
            return physical_function<Function>([raw](const unit_system& scales, const auto& frame) {
                return restore<U>(scales, raw.evaluate(frame));
            });
        }

        constexpr auto angular(auto raw)
        {
            return physical_function<analysis::detail::orbital_function>(
                [raw](const unit_system&, const auto& pair) { return radians(raw.evaluate(pair)); });
        }
    }

    inline constexpr auto kinetic_energy = detail::measurement<units::joule>(analysis::kinetic_energy);
    inline constexpr auto potential_energy = detail::measurement<units::joule>(analysis::potential_energy);
    inline constexpr auto total_energy = detail::measurement<units::joule>(analysis::total_energy);
    inline constexpr auto linear_momentum = detail::measurement<units::linear_momentum_si>(analysis::linear_momentum);
    inline constexpr auto angular_momentum = detail::measurement<units::angular_momentum_si>(analysis::angular_momentum);
    inline constexpr auto center_of_mass = detail::measurement<units::meter_t>(analysis::center_of_mass);
    inline constexpr auto center_of_mass_velocity =
        detail::measurement<units::meter_per_second>(analysis::center_of_mass_velocity);

    inline constexpr auto relative_position = detail::measurement<units::meter_t>(analysis::relative_position);
    inline constexpr auto relative_velocity = detail::measurement<units::meter_per_second>(analysis::relative_velocity);
    inline constexpr auto distance = detail::measurement<units::meter_t>(analysis::distance);
    inline constexpr auto relative_speed = detail::measurement<units::meter_per_second>(analysis::relative_speed);
    inline constexpr auto radial_velocity = detail::measurement<units::meter_per_second>(analysis::radial_velocity);
    inline constexpr auto specific_angular_momentum =
        detail::measurement<units::specific_angular_momentum_si>(analysis::specific_angular_momentum);
    inline constexpr auto specific_orbital_energy =
        detail::measurement<units::joule_per_kilogram>(analysis::specific_orbital_energy);
    inline constexpr auto inclination = detail::angular(analysis::inclination);
    inline constexpr auto longitude_of_ascending_node = detail::angular(analysis::longitude_of_ascending_node);
    inline constexpr auto argument_of_periapsis = detail::angular(analysis::argument_of_periapsis);
    inline constexpr auto true_anomaly = detail::angular(analysis::true_anomaly);

    inline constexpr auto eccentricity = detail::physical_function<analysis::detail::orbital_function>(
        [](const unit_system&, const auto& pair) {
            return dimensionless<decltype(pair.time)>{pair.eccentricity()};
        });

    /** A parabola has no finite axis. Only bound orbits have a period. */
    inline constexpr auto semi_major_axis = detail::physical_function<analysis::detail::orbital_function>(
        [](const unit_system& scales, const auto& pair) {
            const auto axis = pair.axis();
            using length = quantity<units::meter_t, detail::output_real<decltype(pair.time)>>;
            return numeric::finite(axis) ? std::optional{detail::restore<units::meter_t>(scales, axis)}
                                         : std::optional<length>{};
        });

    inline constexpr auto orbital_period = detail::physical_function<analysis::detail::orbital_function>(
        [](const unit_system& scales, const auto& pair) {
            return pair.period().transform([&](auto t) { return detail::restore<units::second_t>(scales, t); });
        });

    inline constexpr auto orbital_elements = detail::physical_function<analysis::detail::orbital_function>(
        [](const unit_system& scales, const auto& pair) {
            return astro::cartesian_to_keplerian(scales.restore<units::meter>(pair.position()),
                scales.restore<units::meter_per_second>(pair.velocity()),
                scales.restore<units::meter_cubed_per_second_squared>(pair.mu()));
        });

    template<math::floating_point R>
    struct measurements
    {
        quantity<units::second_t, R> time;
        quantity<units::joule, R> kinetic, potential;
        vec3<quantity<units::linear_momentum_si, R>> momentum;
        vec3<quantity<units::angular_momentum_si, R>> angular_momentum;
        vec3<quantity<units::meter_t, R>> center;
        vec3<quantity<units::meter_per_second, R>> center_velocity;

        [[nodiscard]] constexpr auto energy() const { return kinetic + potential; }
    };

    inline constexpr auto measure = detail::physical_function<analysis::detail::measurement_function>(
        [](const unit_system& scales, const auto& frame) {
            const auto [time, kinetic, potential, momentum, angular_momentum, center, center_velocity]
                = frame.measure();
            return measurements<detail::output_real<decltype(time)>>{
                detail::restore<units::second_t>(scales, time),
                detail::restore<units::joule>(scales, kinetic),
                detail::restore<units::joule>(scales, potential),
                detail::restore<units::linear_momentum_si>(scales, momentum),
                detail::restore<units::angular_momentum_si>(scales, angular_momentum),
                detail::restore<units::meter_t>(scales, center),
                detail::restore<units::meter_per_second>(scales, center_velocity)};
        });

    template<math::floating_point R>
    struct conservation_error
    {
        quantity<units::second_t, R> time;
        quantity<units::joule, R> energy_error;
        std::optional<dimensionless<R>> relative_energy_error;
        quantity<units::linear_momentum_si, R> momentum_drift;
        quantity<units::angular_momentum_si, R> angular_momentum_drift;
        quantity<units::meter_t, R> center_of_mass_drift;
    };

    template<math::floating_point R>
    [[nodiscard]] auto conservation(const nbody::trajectory<R>& history)
    {
        const auto scales = detail::references(history);
        using real = detail::output_real<R>;
        return analysis::detail::conservation_series(history, [&](const auto& drift) {
            const auto& [time, energy_error, relative_energy_error, momentum_drift,
                         angular_momentum_drift, center_of_mass_drift] = drift;
            return conservation_error<real>{
                detail::restore<units::second_t>(scales, time),
                detail::restore<units::joule>(scales, energy_error),
                relative_energy_error.transform([](auto x) { return dimensionless<real>{x}; }),
                detail::restore<units::linear_momentum_si>(scales, momentum_drift),
                detail::restore<units::angular_momentum_si>(scales, angular_momentum_drift),
                detail::restore<units::meter_t>(scales, center_of_mass_drift)};
        });
    }
}
