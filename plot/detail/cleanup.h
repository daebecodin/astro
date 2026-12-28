/** @file
 * Make common::cleanup_on_failure() available in plots::detail.
 * The path is relative because the plotting library builds without Astro's include folder.
 */
#pragma once

#include "../../common/cleanup.h"

namespace plots::detail
{
using common::cleanup_on_failure;
} // namespace plots::detail
