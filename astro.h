/** @file
 * Public entry point and double-precision aliases for Astro simulations and benchmarks.
 */
#pragma once

#include "benchmark/bench.h"
#include "core/analysis/analysis.h"
#include "core/ode/ode.h"
#include "core/physics/distribution/quantity_distribution.h"
#include "core/physics/gravity/quantity_gravity.h"
#include "core/physics/mechanics/quantity_mechanics.h"
#include "core/physics/orbit/physical_elements.h"
#include "core/physics/orbit/quantity_kepler.h"
#include "core/physics/orbit/quantity_orbit.h"
#include "core/presets/presets.h"
#include "core/simulation/simulation.h"
#include "units/angle/angle.h"
#include "units/angle/angle_math.h"
#include "units/angle/angular_rate.h"
#include "units/constants.h"
#include "units/dimension/dimension.h"
#include "units/quantity/quantity.h"
#include "units/quantity/quantity_concepts.h"
#include "units/quantity/quantity_factories.h"
#include "units/quantity/quantity_input.h"
#include "units/quantity/quantity_math.h"
#include "units/quantity/quantity_range.h"
#include "units/quantity/quantity_vector_math.h"
#include "units/system/normalization.h"
#include "units/system/unit_system.h"
#include "units/time/chrono_conversion.h"
#include "units/units.h"

/** Double-precision defaults for applications. The underlying templates remain available. */
namespace astro
{
using real = double;
using initial_conditions = nbody::initial_conditions<real>;
using embedded = ode::embedded<real>;

using particle::body_properties;
using particle::cartesian_body;
using particle::particle_id;
using body = particle::particle<real>;
using orbital_elements = math::orbit::orbital_input<real>;
using orbital_body = particle::orbital_body<real>;
using particle_batch = particle::particle_batch<real>;
using recorder = nbody::recorder<real>;
using trajectory = nbody::trajectory<real>;

using ode::endpoint;

using nbody::at_times;
using nbody::diagnostic_options;
using diagnostic_history = nbody::diagnostic_history<real>;
using nbody::every;
using nbody::every_steps;
using nbody::gravity_solver;
using nbody::make_sim;
using nbody::make_system;
using nbody::run_options;
using nbody::save_schedule;
using nbody::simulation;
using simulation_options = nbody::simulation_options<real>;
using system_options = nbody::system_options<real>;
} // namespace astro
