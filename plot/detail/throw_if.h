/** @file
 * Make common::throw_if() available in plots::detail.
 * The path is relative because the plotting library builds without Astro's include folder.
 */
#pragma once

#include "../../common/throw_if.h"

namespace plots::detail
{
using common::throw_if;
} // namespace plots::detail
