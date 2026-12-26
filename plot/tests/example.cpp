#include "render.h"
#include <cmath>
#include <vector>

int main()
{
    std::vector<double> t, x, y;
    for (int i = 0; i <= 500; ++i)
    {
        const double u = i * .025;
        t.push_back(u);
        x.push_back(std::cos(u));
        y.push_back(std::sin(u));
    }

    const plots::series time("Time", t, "s");
    const plots::series sine("sin(t)", y), cosine("cos(t)", x);
    auto wave = plots::figure::d2()
        .line(time, plots::group("Amplitude", {sine, cosine}))
        .ylim(-1.1, 1.1)
        .animate(time);
    auto helix = plots::figure::d3().title("Helix").equal().line("Curve", x, y, t).animate(time).focus("Curve", 3);
    plots::show(plots::pane::grid(1, 2, {wave, helix}));
}
