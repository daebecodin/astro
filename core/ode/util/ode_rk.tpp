#pragma once

#include "ode_rk.h"

#include <algorithm>
#include <ranges>
#include <utility>

namespace astro::ode
{
namespace detail
{
/** List the positions of the nonzero weights in one row of a method's table. */
template <std::array row> [[nodiscard]] consteval auto nonzero_weights()
{
    std::array<std::size_t, row.size() - std::ranges::count(row, 0)> positions{};
    std::ranges::copy_if(std::views::iota(0uz, row.size()), positions.begin(), [](auto j) { return row[j] != 0; });
    return positions;
}
} // namespace detail

/** Reuse each stage across steps. The callback overwrites its contents on every evaluation. */
template <math::floating_point real, std::size_t stages> void ode_rk<real, stages>::prepare_workspace(std::size_t n)
{
    for (derivative<real> &stage : k_)
    {
        stage.resize(n);
    }
}

template <math::floating_point real, std::size_t stages>
template <std::array row>
void ode_rk<real, stages>::combine_row(state<real> &out, const state<real> &initial, real dt)
{
    static constexpr auto used = detail::nonzero_weights<row>();
    if constexpr (std::same_as<typename decltype(row)::value_type, real>)
    {
        /* Expand to combine(out, initial, {dt * weight, ...}, slope, ...) with one pair per nonzero weight. */
        [&]<std::size_t... j>(std::index_sequence<j...>) {
            combine(out, initial, {dt * row[used[j]]...}, k_[used[j]]...);
        }(std::make_index_sequence<used.size()>{});
    }
    else
    {
        combine_wide(out, initial, dt, row, used.back() + 1);
    }
}

template <math::floating_point real, std::size_t stages>
template <math::floating_point weight>
void ode_rk<real, stages>::combine_wide(state<real> &out, const state<real> &initial, real dt,
                                        const std::array<weight, stages> &weights, std::size_t count)
{
    /* Keep the running sums wide until the complete stage is ready for the callback. */
    for (std::size_t j = 0; j < count; ++j)
    {
        if (!k_[j].valid_size() || k_[j].size() != initial.size())
        {
            throw std::invalid_argument("State and derivative dimensions must match");
        }
    }

    out.resize(initial.size());
    const auto &[start_pos, start_vel] = initial;
    const auto &[x0, y0, z0] = start_pos;
    const auto &[vx0, vy0, vz0] = start_vel;
    auto &[pos, vel] = out;
    auto &[px, py, pz] = pos;
    auto &[ux, uy, uz] = vel;
    /* Round start + dt · slope once, after the wide sum over all stages is complete. */
    const auto advance = [dt](real start, weight slope) { return static_cast<real>(start + dt * slope); };
    for (std::size_t i = 0; i < initial.size(); ++i)
    {
        weight x{}, y{}, z{}, vx{}, vy{}, vz{};
        for (std::size_t j = 0; j < count; ++j)
        {
            const auto &[drdt, dvdt] = k_[j];
            const auto &[rx, ry, rz] = drdt;
            const auto &[ax, ay, az] = dvdt;
            const weight w = weights[j];
            x += w * rx[i];
            y += w * ry[i];
            z += w * rz[i];
            vx += w * ax[i];
            vy += w * ay[i];
            vz += w * az[i];
        }
        px[i] = advance(x0[i], x);
        py[i] = advance(y0[i], y);
        pz[i] = advance(z0[i], z);
        ux[i] = advance(vx0[i], vx);
        uy[i] = advance(vy0[i], vy);
        uz[i] = advance(vz0[i], vz);
    }
}
} // namespace astro::ode
