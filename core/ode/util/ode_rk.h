/** @file */
#pragma once

#include "core/ode/base/ode_state.h"
#include "math/concepts.h"

#include <array>
#include <cstddef>

namespace astro::ode
{
/** The method fixes the stage count. Each stage stores derivatives for all particles. */
template <math::floating_point real, std::size_t stages> class ode_rk
{
    static_assert(stages > 0, "Runge-Kutta requires at least one stage");

  protected:
    /** One independent derivative buffer per stage. */
    std::array<derivative<real>, stages> k_;

    /** Allocate only when the particle count changes. Every evaluation overwrites the retained entries. */
    void prepare_workspace(std::size_t n);

    /**
     * Build a stage or an estimate, out = initial + dt Σ row[j] k_[j].
     *
     * The row of the method's table is a template argument. The compiler then drops its zero weights and writes
     * one line of arithmetic per value instead of a loop over the slopes.
     */
    template <std::array row> void combine_row(state<real> &out, const state<real> &initial, real dt);

  private:
    /** Add the first count slopes in the wider type of the weights and round each result once. */
    template <math::floating_point weight>
    void combine_wide(state<real> &out, const state<real> &initial, real dt, const std::array<weight, stages> &weights,
                      std::size_t count);
};
} // namespace astro::ode

#include "ode_rk.tpp"
