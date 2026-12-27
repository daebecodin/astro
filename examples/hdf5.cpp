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
    const auto reference = file.record(presets::binary(), fixed::leapfrog(.01), 20);
    file.initial();

    auto dopri = make_sim(file, adaptive::dopri54(.01, {

        .rtol = 1e-10,
        .atol = 1e-12
    }));

    const auto history = dopri.run(20, {

        .save_interval = .01
    });

    const plots::comparison compare(reference, history);
    plots::matrix({compare.xy(), compare.energy_error()}).interface().show();
}
