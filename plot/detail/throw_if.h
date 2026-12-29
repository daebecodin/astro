/** @file
 * Make common::throw_if() available in plots::detail.
 * The header comes from the package astro-units.
 */
#pragma once

#include "common/throw_if.h"

namespace plots::detail
{
using common::throw_if;
} // namespace plots::detail
