#pragma once

#include "math/concepts.h"

#include <vector>

namespace astro::analysis
{
/** Each values[i] belongs to times[i]. Both arrays outlive the source trajectory. */
template <typename Time, typename Value = Time> struct time_series
{
    std::vector<Time> times;
    std::vector<Value> values;
};
} // namespace astro::analysis
