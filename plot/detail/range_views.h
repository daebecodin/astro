/** @file
 * Make the loop views from common/ available in plots::detail.
 * The path is relative because the plotting library builds without Astro's include folder.
 */
#pragma once

#include "../../common/range_views.h"

namespace plots::detail
{
using common::enumerate;
using common::strided_indices;
} // namespace plots::detail
