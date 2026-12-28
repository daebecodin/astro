/** @file */
/* Public ODE types and integration methods. */
#pragma once

#include "core/ode/base/ode_adaptive.h"
#include "core/ode/base/ode_base.h"
#include "core/ode/base/ode_concepts.h"
#include "core/ode/base/ode_embedded.h"
#include "core/ode/base/ode_fixed.h"
#include "core/ode/base/ode_state.h"

#include "core/ode/util/ode_erk.h"
#include "core/ode/util/ode_rk.h"
#include "core/ode/util/ode_tableau.h"

#include "core/ode/fixed/ode_adams_bashforth.h"
#include "core/ode/fixed/ode_euler.h"
#include "core/ode/fixed/ode_euler_cromer.h"
#include "core/ode/fixed/ode_leapfrog.h"
#include "core/ode/fixed/ode_rk_4.h"
#include "core/ode/fixed/ode_whfast.h"

#include "core/ode/adaptive/ode_dopri_54.h"
#include "core/ode/adaptive/ode_gr_15.h"
#include "core/ode/adaptive/ode_rkf_45.h"
#include "core/ode/adaptive/ode_rkf_78.h"
#include "core/ode/adaptive/ode_vern_65.h"
#include "core/ode/adaptive/ode_vern_98.h"

namespace astro::ode
{
/** Group fixed methods by precision without adding storage or runtime dispatch. */
template <math::floating_point real = double> struct fixed
{
    using euler = ode_euler<real>;
    using euler_cromer = ode_euler_cromer<real>;
    using leapfrog = ode_leapfrog<real>;
    using rk4 = ode_rk4<real>;
    using adams_bashforth = ode_adams_bashforth<real>;
    using whfast = ode_whfast<real>;
};

/** These aliases construct the same independent solvers as the individual classes. */
template <math::floating_point real = double> struct embedded
{
    using rkf45 = ode_rkf45<real>;
    using dopri54 = ode_dopri54<real>;
    using rkf78 = ode_rkf78<real>;
    using vern65 = ode_vern65<real>;
    using vern98 = ode_vern98<real>;
};

/** All adaptive methods, including the second-order Gauss–Radau solver. */
template <math::floating_point real = double> struct adaptive : embedded<real>
{
    using gr15 = ode_gr15<real>;
};
} // namespace astro::ode
