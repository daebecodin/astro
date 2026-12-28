/*
 * The digits of this table come from libode (https://github.com/markmbaum/libode), which asks for this notice:
 *
 * MIT License
 *
 * Copyright (c) 2021 Mark M. Baum
 *
 * Permission is hereby granted, free of charge, to any person obtaining a copy of this software and associated
 * documentation files (the "Software"), to deal in the Software without restriction, including without limitation
 * the rights to use, copy, modify, merge, publish, distribute, sublicense, and/or sell copies of the Software, and
 * to permit persons to whom the Software is furnished to do so, subject to the following conditions:
 *
 * The above copyright notice and this permission notice shall be included in all copies or substantial portions of
 * the Software.
 *
 * THE SOFTWARE IS PROVIDED "AS IS", WITHOUT WARRANTY OF ANY KIND, EXPRESS OR IMPLIED, INCLUDING BUT NOT LIMITED TO
 * THE WARRANTIES OF MERCHANTABILITY, FITNESS FOR A PARTICULAR PURPOSE AND NONINFRINGEMENT. IN NO EVENT SHALL THE
 * AUTHORS OR COPYRIGHT HOLDERS BE LIABLE FOR ANY CLAIM, DAMAGES OR OTHER LIABILITY, WHETHER IN AN ACTION OF
 * CONTRACT, TORT OR OTHERWISE, ARISING FROM, OUT OF OR IN CONNECTION WITH THE SOFTWARE OR THE USE OR OTHER
 * DEALINGS IN THE SOFTWARE.
 */
#pragma once

#include "core/ode/util/ode_tableau.h"

#include <type_traits>

namespace astro::ode::coefficients
{
template <math::floating_point real> struct vern98
{
    static constexpr unsigned lower_order = 8;

    /* Opposing weights up to 36 amplify rounding in single precision. */
    using weight = std::common_type_t<real, double>;

    /* J. Verner, RKV98.IIa.Efficient.000000349.081209. */

    // clang-format off
        static constexpr butcher_tableau<weight, 16> tableau {
            .a = {{
                {},
                {weight{0.03462L}},
                {-weight{0.0389335438857287327017L}, weight{0.13595789452450917865L}},
                {weight{0.03638413148954266723061L}, 0, weight{0.1091523944686280016918L}},
                {weight{2.025763914393969636806L}, 0, -weight{7.638023836496292020388L},
                 weight{6.173259922102322383582L}},
                {weight{0.05112275589406060872792L}, 0, 0, weight{0.177082379455502153793L},
                 weight{0.0008027762409222501453614L}},
                {weight{0.131600635797521627928L}, 0, 0, -weight{0.2957276252669636417685L},
                 weight{0.08781378035642952374211L}, weight{0.6213052975225274774321L}},
                {weight{0.07166666666666666666667L}, 0, 0, 0, 0, weight{0.330553357891531940926L},
                 weight{0.2427799754418013924073L}},
                {weight{0.071806640625L}, 0, 0, 0, 0, weight{0.3294380283228177160745L},
                 weight{0.1165190029271822839255L}, -weight{0.034013671875L}},
                {weight{0.04836757646340646986611L}, 0, 0, 0, 0, weight{0.03928989925676163974333L},
                 weight{0.1054740945890344608264L}, -weight{0.02143865284648312665983L},
                 -weight{0.104122917462719443776L}},
                {-weight{0.02664561487201478635337L}, 0, 0, 0, 0,
                 weight{0.03333333333333333333333L}, -weight{0.1631072244872467239163L},
                 weight{0.03396081684127761199488L}, weight{0.1572319413814626097111L},
                 weight{0.2152267478031879552304L}},
                {weight{0.03689009248708622334786L}, 0, 0, 0, 0, -weight{0.1465181576725542928654L},
                 weight{0.2242577768172024345345L}, weight{0.02294405717066072637091L},
                 -weight{0.003585005290572876135739L}, weight{0.08669223316444385506869L},
                 weight{0.4383840651968337846196L}},
                {-weight{0.4866012215113340846662L}, 0, 0, 0, 0, -weight{6.304602650282852990658L},
                 -weight{0.2812456182894725647783L}, -weight{2.679019236219849057688L},
                 weight{0.5188156639241575115653L}, weight{1.365353187603341710684L},
                 weight{5.885091088503946585721L}, weight{2.80280878627206288982L}},
                {weight{0.4185367457753471441471L}, 0, 0, 0, 0, weight{6.724547581906459363101L},
                 -weight{0.425444280164611790607L}, weight{3.343279153001265577812L},
                 weight{0.6170816631175377595284L}, -weight{0.9299661239399328339377L},
                 -weight{6.099948804751010722473L}, -weight{3.002206187889399044804L},
                 weight{0.2553202529443445472336L}},
                {-weight{0.7793740861228846646446L}, 0, 0, 0, 0, -weight{13.93734253810777678787L},
                 weight{1.25204885337935732095L}, -weight{14.69150040801686878192L},
                 -weight{0.4947050585331416856552L}, weight{2.242974909146236657907L},
                 weight{13.36789380382864375814L}, weight{14.39665048665068644512L},
                 -weight{0.7975813331776800379128L}, weight{0.4409353709534277758754L}},
                {weight{2.058051337466886442151L}, 0, 0, 0, 0, weight{22.35793772796803295519L},
                 weight{0.9094981099755633274501L}, weight{35.89110098240264104711L},
                 -weight{3.442515027624453437985L}, -weight{4.865481358036368826566L},
                 -weight{18.90980381354342625688L}, -weight{34.26354448030451782929L},
                 weight{1.264756521695642578828L}}
            }},
            .b_high = {weight{0.01461197685842315252052L}, 0, 0, 0, 0, 0, 0,
                       -weight{0.391521186233133908941L}, weight{0.231093250028950641591L},
                       weight{0.1274766769992852382561L}, weight{0.2246434176204157731567L},
                       weight{0.5684352689748512932705L}, weight{0.05825871557215827200815L},
                       weight{0.1364317403482215641609L}, weight{0.03057013983082797397721L}},
            .b_low = {weight{0.01996996514886773085519L}, 0, 0, 0, 0, 0, 0,
                      weight{2.191499304949330054531L}, weight{0.08857071848208438030834L},
                      weight{0.1140560234865965622485L}, weight{0.2533163805345107065565L},
                      -weight{2.056564386240941011159L}, weight{0.340809679901311993516L}, 0, 0,
                      weight{0.04834231373823958314377L}},
            .c = {0, weight{0.03462L}, weight{0.09702435063878044594828L},
                  weight{0.1455365259581706689224L}, weight{0.561L},
                  weight{0.2290079115904850126663L}, weight{0.5449920884095149873337L},
                  weight{0.645L}, weight{0.48375L}, weight{0.06757L}, weight{0.25L},
                  weight{0.6590650618730998549405L}, weight{0.8206L}, weight{0.9012L}, 1, 1}
        };
    // clang-format on
};
} // namespace astro::ode::coefficients
