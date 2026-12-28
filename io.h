/** @file
 * Headless scientific reports and optional CSV, FITS and HDF5 files.
 */
#pragma once

#include "io/console.h"
#include "io/reports/benchmark.h"
#include "io/reports/trajectory.h"
#include "units/quantity/format.h"
#ifdef ASTRO_HAS_CSV
#include "io/csv.h"
#endif
#ifdef ASTRO_HAS_FITS
#include "io/fits.h"
#endif
#ifdef ASTRO_HAS_HDF5
#include "io/hdf5.h"
#endif
