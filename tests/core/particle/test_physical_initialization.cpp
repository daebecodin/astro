#include "astro.h"

#include <gtest/gtest.h>
#include <array>
#include <limits>

namespace
{
    using namespace astro;

    static_assert(!particle::cartesian_pair<decltype(seconds(1)), vec3<double>>);
    static_assert(!particle::cartesian_pair<decltype(meters(1, 2)), vec3<double>>);
    static_assert(!particle::cartesian_pair<vec2<double>, decltype(meters(1, 2))>);
    static_assert(!std::is_convertible_v<decltype(kilograms(1)), gm_input>);
    static_assert(!std::is_convertible_v<decltype(constants::earth_gm), mass_input>);

    TEST(PhysicalInput, NumericalAndTaggedMass)
    {
        particle_batch batch(units::astronomical);
        const auto id = batch.set_primary({"Star", solar_masses(2), kilometers(1000)});
        EXPECT_EQ(get_particle(batch, id).mass, 2);
        EXPECT_DOUBLE_EQ(get_particle(batch, id).radius, 1e6 / constants::au.si());
        const auto raw = batch.add({"Second", 0.5}, au(1, 0), vec2{0, 1});
        EXPECT_EQ(get_particle(batch, raw).mass, 0.5);
    }

    TEST(PhysicalInput, NumericalGmUsesBatchGravity)
    {
        particle_batch batch(units::normalized(2));
        const auto id = batch.set_primary({.name = "Star", .mu = 0.25});
        EXPECT_EQ(get_particle(batch, id).mass, 0.125);
        EXPECT_THROW(batch.set_primary({.mu = constants::solar_gm}), std::invalid_argument);
        EXPECT_THROW(batch.add({}, meters(0, 0), vec2{0, 0}), std::invalid_argument);
        EXPECT_EQ(batch.primary(), id);
        EXPECT_EQ(batch.size(), 1u);
    }

    TEST(PhysicalInput, EquivalentMassAndGm)
    {
        for (auto scales : {units::si, units::astronomical, units::galactic,
                            units::custom(kilometers(1), earth_masses(1), seconds(1)),
                            units::normalized(au(1), constants::solar_gm)})
        {
            particle_batch batch(scales);
            const auto a = batch.set_primary({.mass = earth_masses(1)});
            const auto b = batch.set_primary({.mu = constants::earth_gm});
            EXPECT_EQ(get_particle(batch, a).mass, get_particle(batch, b).mass);
        }
    }

    TEST(PhysicalInput, MissingConflictingAndInvalidSources)
    {
        particle_batch batch;
        const vec2 zero{0, 0};
        for (const auto& input : {body_properties{}, body_properties{.mass = 0}, body_properties{.mu = 0}})
        {
            const auto id = batch.add(input, zero, zero);
            EXPECT_EQ(get_particle(batch, id).mass, 0);
            EXPECT_THROW(batch.set_primary(input), std::invalid_argument);
        }
        EXPECT_THROW(batch.add({.mass = 0, .mu = 0}, zero, zero), std::invalid_argument);
        EXPECT_THROW(batch.add({.mu = -1}, zero, zero), std::invalid_argument);
        EXPECT_THROW(batch.add({.mu = std::numeric_limits<double>::infinity()}, zero, zero),
                     std::invalid_argument);
        EXPECT_THROW(batch.add({.mass = kilograms(-1)}, zero, zero), std::invalid_argument);
        EXPECT_THROW(batch.add({.radius = meters(-1)}, zero, zero), std::invalid_argument);
        EXPECT_EQ(batch.size(), 3u);
    }

    TEST(PhysicalInput, ReusableCartesianAndPlanarInputs)
    {
        const cartesian_body planet{.body = {.name = "Planet", .mass = kilograms(1)},
                                    .position = kilometers(-2, 3), .velocity = meters_per_second(1, 2, 3)};
        particle_batch batch;
        const auto a = get_particle(batch, batch.set_primary(planet));
        EXPECT_EQ(a.position, (vec3{-2000., 3000., 0.}));
        EXPECT_EQ(a.velocity, (vec3{1., 2., 3.}));
        const auto id = batch.add({}, vec2{1, 2}, kilometers_per_second(-1, 0));
        EXPECT_EQ(get_particle(batch, id).velocity, (vec3{-1000., 0., 0.}));
        particle_batch other(units::custom(kilometers(1), kilograms(1), seconds(1)));
        EXPECT_EQ(get_particle(other, other.add(planet)).position.x, -2);
    }

    TEST(PhysicalInput, MovingPrimaryAndMixedOrbit)
    {
        const auto scales = units::custom(meters(1), meters_cubed_per_second_squared(1), seconds(1));
        particle_batch batch(scales);
        batch.set_primary({.mu = meters_cubed_per_second_squared(3)}, meters(4, 0, 0),
                          meters_per_second(0, 7, 0));
        const auto id = batch.add({.mass = 1}, {.semi_major_axis = meters(4)});
        const auto orbit = get_particle(batch, id);
        EXPECT_DOUBLE_EQ(orbit.position.x, 8);
        EXPECT_DOUBLE_EQ(orbit.velocity.y, 8);
    }

    TEST(PhysicalInput, MixedBinaryBarycenter)
    {
        particle_batch batch(units::normalized(2));
        const auto [a, b] = batch.add_binary({.mass = 3}, {.mu = 2}, {.semi_major_axis = 8});
        const auto first = get_particle(batch, a);
        const auto second = get_particle(batch, b);
        EXPECT_DOUBLE_EQ(first.position.x, -2);
        EXPECT_DOUBLE_EQ(second.position.x, 6);
        EXPECT_DOUBLE_EQ(second.velocity.y - first.velocity.y, 1);
        EXPECT_DOUBLE_EQ(3 * first.velocity.y + second.velocity.y, 0);
    }

    TEST(PhysicalInput, CartesianCollectionRollsBackIds)
    {
        particle_batch batch(units::si, {"Star", 1});
        const auto primary = batch.primary();
        std::array input{cartesian_body{.body = {.name = "A"}, .position = kilometers(1, 2)},
                         cartesian_body{.body = {.name = "B", .mu = -1}}};
        EXPECT_THROW(batch.add(input), std::invalid_argument);
        EXPECT_EQ(batch.size(), 1u);
        EXPECT_EQ(batch.primary(), primary);
        input[1].body.mu = constants::earth_gm;
        const auto ids = batch.add(input);
        ASSERT_EQ(ids.size(), 2u);
        EXPECT_EQ(ids[0].value, 1u);
        EXPECT_EQ(get_particle(batch, ids[1]).name, "B");
    }

    TEST(PhysicalInput, SubsystemUsesDestinationScales)
    {
        const auto scales = units::custom(kilometers(1), kilograms(2), seconds(2));
        particle_batch source(scales);
        source.add({"A", 3, 1, {10, 0, 0}, {0, 4, 0}});
        source.add({"B", 1, 0, {14, 0, 0}, {0, 8, 0}});
        particle_batch parent(units::si, {"Star", 12});
        const auto ids = parent.add(source, {.semi_major_axis = kilometers(16)});
        const auto a = get_particle(parent, ids[0]);
        const auto b = get_particle(parent, ids[1]);
        EXPECT_DOUBLE_EQ(a.mass, 6);
        EXPECT_DOUBLE_EQ(b.mass, 2);
        EXPECT_DOUBLE_EQ(a.radius, 1000);
        EXPECT_DOUBLE_EQ(a.position.x, 15000);
        EXPECT_DOUBLE_EQ(b.position.x, 19000);
        EXPECT_DOUBLE_EQ(b.velocity.y - a.velocity.y, 2000);
        EXPECT_EQ(source.initial_state().pos.x[0], 10);

        const auto normalized = units::normalized(kilometers(1), seconds(2));
        particle_batch scaled(normalized, {"Star", 1});
        const auto scaled_ids = scaled.add(source, {.semi_major_axis = kilometers(16)});
        const auto first = get_particle(scaled, scaled_ids[0]);
        const auto second = get_particle(scaled, scaled_ids[1]);
        EXPECT_DOUBLE_EQ(normalized.restore<units::kilogram>(first.mass).value(), 6);
        EXPECT_DOUBLE_EQ(second.position.x - first.position.x, 4);
        EXPECT_DOUBLE_EQ(second.velocity.y - first.velocity.y, 4);

        particle_batch numerical(units::normalized(), {"Star", 1});
        EXPECT_THROW(numerical.add(source, {.semi_major_axis = 1}), std::invalid_argument);
        EXPECT_THROW(parent.add(numerical, {.semi_major_axis = 1}), std::invalid_argument);
    }

    TEST(PhysicalInput, PresetsAndPrecisionLimits)
    {
        EXPECT_TRUE(presets::bodies::earth.mu);
        EXPECT_FALSE(presets::bodies::earth.mass);
        EXPECT_TRUE(presets::bodies::makemake.mass);
        particle::particle_batch<float> batch;
        const auto earth = batch.set_primary(presets::bodies::earth);
        EXPECT_FLOAT_EQ(get_particle(batch, earth).mass, 398600.435436e9 / constants::G.si());
        EXPECT_THROW(batch.add({}, meters(1e40, 0), vec2{0, 0}), std::invalid_argument);
        EXPECT_THROW(batch.add({}, meters(1e-60, 0), vec2{0, 0}), std::invalid_argument);
        EXPECT_THROW(batch.add({}, vec2{0, 0}, vec2{0., std::numeric_limits<double>::quiet_NaN()}),
                     std::invalid_argument);
        EXPECT_EQ(batch.size(), 1u);
    }
}
