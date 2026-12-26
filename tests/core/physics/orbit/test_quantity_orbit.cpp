#include "astro.h"

#include <gtest/gtest.h>
#include <numbers>

namespace
{
    using namespace astro;
    constexpr auto mu = meters_cubed_per_second_squared(4);
    constexpr auto radius = meters(1, 0, 0);
    constexpr auto velocity = meters_per_second(0, 2, 0);
    constexpr auto pi = std::numbers::pi_v<long double>;

    template<typename Out>
    concept speed_output = requires { circular_velocity<Out>(meters(1), mu); };

    template<typename A, typename B>
    concept period_inputs = requires(A a, B b) { orbital_period(a, b); };

    static_assert(!speed_output<units::day_t>);
    static_assert(!period_inputs<decltype(seconds(1)), decltype(mu)>);
    static_assert(!period_inputs<decltype(meters(1)), decltype(joules(1))>);
    static_assert(!orbital_pair<decltype(radius), decltype(meters_per_second(1, 2))>);
    static_assert(sizeof(decltype(degrees_per_second(1.0))) == sizeof(double));

    template<typename T>
    concept degree_input = requires(T x) { degrees(x); };

    template<typename T>
    concept rate_input = requires(T x) { degrees_per_day(x); };

    static_assert(!degree_input<decltype(radians_per_day(1))>);
    static_assert(!rate_input<decltype(radians(1))>);
    static_assert(!rate_input<decltype(inverse(seconds(1)))>);

    TEST(PhysicalOrbit, NamedOutputUnits)
    {
        const auto r = kilometers(7000);
        const auto v = kilometers_per_second(circular_velocity(r, constants::earth_gm));
        const auto period = minutes(orbital_period(r, constants::earth_gm));
        EXPECT_NEAR(v.value(), 7.54605, 1e-5);
        EXPECT_NEAR(period.value(), 97.142, 1e-3);
        EXPECT_EQ(period, orbital_period<units::minute_t>(r, constants::earth_gm));
    }

    TEST(PhysicalOrbit, NamedAngularConversions)
    {
        static_assert(degrees(arcminutes(-90)).value() == -1.5);
        static_assert(arcseconds(degrees(1)).value() == 3600);
        static_assert(std::same_as<decltype(radians(degrees(1.L))), angle<angle_unit::radian, long double>>);
        const auto rate = degrees_per_day(radians_per_second(pi));
        EXPECT_NEAR(rate.value(), 180 * 86400, 1e-8);
        EXPECT_NEAR(rate.si(), pi, 1e-14);
    }

    TEST(PhysicalOrbit, Gravity)
    {
        static_assert(gravitational_acceleration(meters(2), mu).value() == 1);
        static_assert(gravitational_potential(meters(2), mu).value() == -2);
        EXPECT_EQ(gravitational_acceleration(radius, mu), meters_per_second_squared(-4, 0, 0));
        EXPECT_EQ(gravitational_acceleration(meters(0, -2), mu), meters_per_second_squared(0, 1));
        EXPECT_EQ(gravitational_potential_energy(mu, kilograms(3), meters(2)), joules(-6));
        EXPECT_EQ(gravitational_potential_energy(kilograms(3), mu, meters(2)), joules(-6));
        EXPECT_DOUBLE_EQ(gravitational_potential_energy(kilograms(2), kilograms(3), meters(2)).si(),
                         -3 * constants::G.si());
    }

    TEST(PhysicalOrbit, SpeedsAndOutputUnits)
    {
        static_assert(circular_velocity(meters(1), mu) == meters_per_second(2));
        static_assert(escape_velocity_squared(meters(1), mu).value() == 8);
        EXPECT_DOUBLE_EQ(escape_velocity(meters(1), mu).value(), std::sqrt(8.0));
        EXPECT_DOUBLE_EQ(vis_viva(meters(1), meters(-2), mu).value(), std::sqrt(10.0));
        EXPECT_DOUBLE_EQ(vis_viva(meters(1), meters(1), mu).value(), 2);
        const auto speed = circular_velocity<units::kilometer_per_second>(kilometers(7000), earth_masses(1));
        EXPECT_NEAR(speed.value(), 7.54605, 1e-5);
        EXPECT_EQ(speed, circular_velocity<units::kilometer_per_second>(kilometers(7000), constants::earth_gm));
    }

    TEST(PhysicalOrbit, VelocityComponents)
    {
        const auto v = kilometers_per_second(-3, 4, 0);
        EXPECT_EQ(radial_velocity(radius, v).value(), -3);
        EXPECT_EQ(tangential_speed(radius, v).value(), 4);
        EXPECT_EQ(radial_velocity_vector(radius, v) + tangential_velocity(radius, v), v);
        EXPECT_EQ(tangential_velocity<units::meter_per_second>(radius, v).y.value(), 4000);
        EXPECT_EQ(radial_velocity(meters(0, 1), meters_per_second(2, -3)).value(), -3);
    }

    TEST(PhysicalOrbit, EnergyAndMomentum)
    {
        const auto m = kilograms(3);
        EXPECT_EQ(kinetic_energy(m, velocity), joules(6));
        EXPECT_EQ(linear_momentum(m, velocity).y.si(), 6);
        EXPECT_EQ(specific_angular_momentum(radius, velocity).z.si(), 2);
        EXPECT_EQ(angular_momentum(m, radius, velocity).z.si(), 6);
        EXPECT_EQ(angular_momentum(m, meters(1, 0), meters_per_second(0, -2)).si(), -6);
        EXPECT_EQ(specific_orbital_energy(radius, velocity, mu), joules_per_kilogram(-2));
        EXPECT_EQ(reduced_mass(m, kilograms(6)), kilograms(2));
        EXPECT_DOUBLE_EQ(orbital_energy(radius, velocity, m, kilograms(6)).value(), 4 - 18 * constants::G.si());
    }

    TEST(PhysicalOrbit, ConicsAndParabolicRoundTrip)
    {
        EXPECT_EQ(classify_orbit(radius, velocity, mu), orbit_type::circular);
        const auto ellipse = cartesian_to_keplerian(radius, velocity / 2, mu);
        EXPECT_EQ(ellipse.type, orbit_type::elliptic);
        EXPECT_EQ(ellipse.eccentricity.value(), 0.75);
        EXPECT_EQ(eccentricity_vector(radius, velocity / 2, mu).x, -0.75);
        EXPECT_EQ(eccentricity(radius, velocity / 2, mu), ellipse.eccentricity);
        const auto hyperbola = cartesian_to_keplerian(radius, velocity * 2, mu);
        EXPECT_EQ(hyperbola.type, orbit_type::hyperbolic);
        ASSERT_TRUE(hyperbola.semi_major_axis);
        EXPECT_LT(hyperbola.semi_major_axis->value(), 0);
        EXPECT_FALSE(hyperbola.orbital_period);
        const auto parabolic = cartesian_to_keplerian(radius, velocity * std::sqrt(2.), mu);
        EXPECT_EQ(parabolic.type, orbit_type::parabolic);
        EXPECT_FALSE(parabolic.semi_major_axis);
        EXPECT_FALSE(parabolic.orbital_period);
        EXPECT_DOUBLE_EQ(parabolic.semi_latus_rectum.value(), 2);
        const auto [r, v] = keplerian_to_cartesian(parabolic, mu);
        EXPECT_DOUBLE_EQ(r.x.value(), 1);
        EXPECT_DOUBLE_EQ(v.y.value(), std::sqrt(8.));
        particle_batch batch(units::si, {.mu = mu});
        const auto probe = get_particle(batch, batch.add({.name = "Probe"}, parabolic));
        EXPECT_DOUBLE_EQ(probe.velocity.y, std::sqrt(8.));
        EXPECT_EQ(classify_orbit(meters(1.f, 0.f), meters_per_second(0.f, std::sqrt(8.f)), mu),
                  orbit_type::parabolic);
        EXPECT_EQ(classify_orbit(radius, velocity * 1.414, mu), orbit_type::elliptic);
    }

    TEST(PhysicalOrbit, Geometry)
    {
        const auto e = dimensionless<>{0.5};
        static_assert(periapsis_distance(kilometers(10), 0.5).value() == 5);
        EXPECT_EQ(apoapsis_distance<units::meter_t>(kilometers(10), e).value(), 15000);
        EXPECT_EQ(periapsis_distance(kilometers(-10), 1.5).value(), 5);
        const auto p = semi_latus_rectum(kilometers(10), e);
        EXPECT_EQ(p.value(), 7.5);
        EXPECT_EQ(orbital_radius(p, e, degrees(0)).value(), 5);
        EXPECT_EQ(semi_latus_rectum(specific_angular_momentum(radius, velocity), mu).value(), 1);
        EXPECT_EQ(semi_latus_rectum(specific_angular_momentum(meters(1, 0), meters_per_second(0, 2)), mu).value(), 1);
        EXPECT_NEAR(hill_radius(au(3), mu, mu * 9).value(), 1, 1e-14);
    }

    TEST(PhysicalOrbit, PeriodAndAxis)
    {
        const auto period = orbital_period(meters(1), mu);
        EXPECT_DOUBLE_EQ(period.value(), pi);
        EXPECT_DOUBLE_EQ(orbital_period<units::day_t>(meters(1), mu).value(), pi / 86400);
        EXPECT_NEAR(semi_major_axis_from_period(period, mu).value(), 1, 1e-14);
        EXPECT_EQ(semi_major_axis(mu, joules_per_kilogram(-2)).value(), 1);
        EXPECT_EQ(semi_major_axis(radius, velocity, mu).value(), 1);
        EXPECT_DOUBLE_EQ(orbital_frequency(meters(1), mu).value(), 1 / pi);
        EXPECT_DOUBLE_EQ(mean_motion(meters(1), mu).si(), 2);
    }

    TEST(PhysicalOrbit, AngularRatesAndAnomalies)
    {
        constexpr auto spin = degrees(360) / hours(24);
        static_assert((spin * hours(6)).value() == 90);
        static_assert((hours(6) * spin).value() == 90);
        static_assert((degrees(180) / spin).value() == 12);
        static_assert((spin / degrees_per_day(360)).value() == 1);
        static_assert((2 * spin - spin + spin).value() == 30);
        const auto rate = degrees_per_second(36).convert<angle_unit::radian, units::day_t>();
        EXPECT_DOUBLE_EQ(rate.value(), 17280 * pi);
        EXPECT_DOUBLE_EQ(cyclic_frequency(angular_frequency(inverse(seconds(10)))).value(), 0.1);
        EXPECT_DOUBLE_EQ(radians_per_day(86400).si(), 1);
        EXPECT_DOUBLE_EQ(eccentric_anomaly(degrees(120), 0.5).value(), pi / 2);
        EXPECT_DOUBLE_EQ(mean_anomaly(degrees(120), 0.5).value(), pi / 2 - 0.5);
        EXPECT_DOUBLE_EQ(kepler_equation(degrees(90), dimensionless<>{0.5}).value(), pi / 2 - 0.5);
    }

    TEST(PhysicalOrbit, TaggedInputAndParticleInsertion)
    {
        const auto [r, v] = keplerian_to_cartesian(
            {.semi_major_axis = meters(1), .inclination = degrees(90)}, mu);
        EXPECT_DOUBLE_EQ(r.x.value(), 1);
        EXPECT_DOUBLE_EQ(v.z.value(), 2);
        const auto [q, w] = keplerian_to_cartesian({.orbital_period = seconds(pi)}, mu);
        EXPECT_NEAR(q.x.value(), 1, 1e-14);
        EXPECT_NEAR(w.y.value(), 2, 1e-14);
        EXPECT_THROW((void)keplerian_to_cartesian(
            {.semi_major_axis = meters(2), .orbital_period = seconds(pi)}, mu), std::invalid_argument);
        const auto orbit = cartesian_to_keplerian(r, v, mu);
        particle_batch bodies(units::si);
        const auto primary = bodies.set_primary({.mu = 3}, meters(10, 0, 0), meters_per_second(0, 0, 5));
        const auto a = get_particle(bodies, bodies.add({.mu = 1}, orbit));
        const auto b = get_particle(bodies, bodies.add(primary, {.mu = 6}, orbit));
        EXPECT_DOUBLE_EQ(a.position.x, 11);
        EXPECT_DOUBLE_EQ(a.velocity.z, 7);
        EXPECT_DOUBLE_EQ(b.velocity.z, 8);
    }

    TEST(PhysicalOrbit, InclinedRoundTrips)
    {
        for (const double e : {0., 0.4, 1.5})
        {
            const auto [r, v] = keplerian_to_cartesian(
                {.semi_major_axis = kilometers(e > 1 ? -10 : 10), .eccentricity = e,
                 .inclination = degrees(35), .longitude_of_ascending_node = degrees(72),
                 .argument_of_periapsis = degrees(20), .true_anomaly = degrees(30)}, mu);
            const auto orbit = cartesian_to_keplerian(r, v, mu);
            const auto [q, w] = keplerian_to_cartesian(orbit, mu);
            EXPECT_NEAR(distance(q, r).value(), 0, 1e-9);
            EXPECT_NEAR(distance(w, v).value(), 0, 1e-14);
        }
    }

    TEST(PhysicalOrbit, SignedKeplerPropagation)
    {
        const auto dt = seconds(pi / 4);
        const auto [r, v] = propagate_kepler(radius, velocity, mu, dt);
        EXPECT_NEAR(r.x.value(), 0, 1e-13);
        EXPECT_NEAR(r.y.value(), 1, 1e-13);
        EXPECT_NEAR(v.x.value(), -2, 1e-13);
        const auto [q, w] = propagate_kepler(r, v, mu, -dt);
        EXPECT_NEAR(distance(q, radius).value(), 0, 1e-13);
        EXPECT_NEAR(distance(w, velocity).value(), 0, 1e-13);
        const auto [planar, speed] = propagate_kepler(meters(1, 0), meters_per_second(0, 2), mu, dt);
        EXPECT_NEAR(planar.y.value(), 1, 1e-13);
        EXPECT_NEAR(speed.x.value(), -2, 1e-13);
    }

    TEST(PhysicalOrbit, DomainAndPrecision)
    {
        EXPECT_THROW((void)circular_velocity(meters(0), mu), std::domain_error);
        EXPECT_THROW((void)orbital_period(meters(-1), mu), std::domain_error);
        EXPECT_THROW((void)orbital_period(meters(1), kilograms(0)), std::domain_error);
        EXPECT_THROW((void)apoapsis_distance(meters(1), 1.5), std::domain_error);
        EXPECT_THROW((void)semi_major_axis(mu, joules_per_kilogram(0)), std::domain_error);
        EXPECT_THROW((void)cartesian_to_keplerian(radius, meters_per_second(1, 0, 0), mu), std::domain_error);
        EXPECT_THROW((void)mean_anomaly(degrees(1), 1), std::domain_error);
        EXPECT_THROW((void)(degrees(10) / seconds(0)), std::domain_error);
        EXPECT_THROW((void)reduced_mass(kilograms(0), kilograms(0)), std::domain_error);
        EXPECT_TRUE(std::isfinite(orbital_period(meters(1e140), mu).value()));
        const quantity<units::specific_angular_momentum_si> large_h{1e200};
        EXPECT_NEAR(semi_latus_rectum(large_h, meters_cubed_per_second_squared(1e300)).si() / 1e100,
                    1, 1e-14);
        EXPECT_TRUE(std::isfinite(reduced_mass(kilograms(1e300), kilograms(2e300)).si()));
    }
}
