#pragma once

#include "ode_rk.h"

namespace astro::ode
{
/** Reuse each stage across steps. The callback overwrites its contents on every evaluation. */
template <math::floating_point real, std::size_t stages> void ode_rk<real, stages>::prepare_workspace(std::size_t n)
{
    for (derivative<real> &stage : k_)
    {
        const bool resize_required = stage.size() != n || !stage.valid_size();
        if (resize_required)
        {
            stage.resize(n);
        }
    }
}

template <math::floating_point real, std::size_t stages>
template <math::floating_point weight>
void ode_rk<real, stages>::combine_slopes(state<real> &out, const state<real> &initial, real dt,
                                          const std::array<weight, stages> &weights, std::size_t count)
{
    if constexpr (std::same_as<weight, real>)
    {
        out = initial;
        for (std::size_t j = 0; j < count; ++j)
        {
            if (weights[j] != 0)
            {
                add_scaled(out, k_[j], dt * weights[j]);
            }
        }
    }
    else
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
}
} // namespace astro::ode
