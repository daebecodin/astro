/** @file
 * Compare a saved Leapfrog trajectory with DOPRI54 from the same initial state.
 */
#include "astro.h"
#include "io.h"
#include "plot.h"

/// Create the reference recording once and reuse its initial conditions.
int main()
{
    using namespace astro;

    const io::hdf5 file("binary.h5");
    const auto reference = file.load_or_run(presets::binary(), fixed::leapfrog(.01), 20);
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
    plots::matrix({compare.xy(), compare.energy_error()}).interface().show();
}
