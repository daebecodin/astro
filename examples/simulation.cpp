/** @file
 * Inspect a binary system and report a simulation without graphical dependencies.
 */
#include "astro.h"
#include "io.h"

#include <print>

/// Run one physical year with a daily step and a ten-day recording interval.
int main()
{
    using namespace astro;

    const auto binary = presets::binary(
        {"A", solar_masses(1)},
        {"B", solar_masses(1)},
        {.semi_major_axis = au(2)},
        units::astronomical
    );

    io::print(binary);

    auto sim = make_sim(binary, fixed::leapfrog(days(1)));

    const auto history = sim.report(io::console{}).run(years(1), {

        .save_interval = days(10),
        .endpoint = ode::endpoint_policy::exact
    });

    io::print(history, 0);

    /* Quantities print with their units, here the period of the initial orbit. */
    const auto period = orbital_period(au(2), 2 * constants::solar_gm);
    std::println("Orbital period  {:.3f}", years(period));
}
