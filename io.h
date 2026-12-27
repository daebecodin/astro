/** @file
 * Headless scientific reports and optional HDF5 input and output.
 */
#pragma once

#include "io/console.h"
#include "io/reports/benchmark.h"
#include "io/reports/trajectory.h"
#include "units/quantity/format.h"
#ifdef ASTRO_HAS_HDF5
#include "io/hdf5.h"
#endif
