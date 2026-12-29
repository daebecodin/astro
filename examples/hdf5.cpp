/** @file
 * Compare a saved Leapfrog trajectory with DOPRI54 from the same initial state.
 */
#include "astro.h"
#include "io.h"
#include "plot.h"

/// Run the reference once, then reuse its file and its initial conditions.
int main()
{
    using namespace astro;

    const io::hdf5 file("binary.h5");
    file.run(make_sim(presets::binary(), fixed::leapfrog(.01)), {.duration = 20});
    const auto reference = file.read();
    io::print(file.load());

    auto dopri = make_sim(file.load(), adaptive::dopri54({

        .dt = .01,
        .rtol = 1e-10,
        .atol = 1e-12
    }));

    const auto history = dopri.run(20, {

        .save = every(.01)
    });

    const plots::comparison compare(reference, history);
    plots::matrix({compare.xy(), compare.energy_error()}).show({.toolbar = true, .hover = true});
}
