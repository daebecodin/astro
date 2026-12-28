/** @file
 * Make the failure helpers from common/ available in astro::detail.
 */
#pragma once

#include "common/cleanup.h"

namespace astro::detail
{
using common::capture_failure;
using common::cleanup_on_failure;
} // namespace astro::detail
