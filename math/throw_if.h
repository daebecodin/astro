/** @file
 * Check a precondition in one line.
 */
#pragma once

#include <concepts>
#include <exception>
#include <stdexcept>

namespace astro
{
/**
 * Throw `Error` with `message` if `failed` is true.
 *
 *     throw_if(ids.empty(), "Empty particle selection");
 *     throw_if<std::out_of_range>(index >= size, "Unknown trajectory frame");
 *
 * Pass the condition that describes the problem, exactly as you would write it in
 * `if (...) { throw ...; }`. The default error is std::invalid_argument, the most common one here.
 *
 * - Both arguments are evaluated on every call. `message` is a pointer to fixed text, so passing it
 *   costs nothing. Keep an `if` when the text has to be built, as with std::format, or when it is
 *   only valid after the failure.
 * - An std::optional does not convert to bool here. Write `value.has_value()` or `!value`.
 * - It works during constant evaluation, where a failure is a compile error.
 *
 * It belongs to `astro` and not to `astro::detail`. Most nested namespaces have a `detail` of their
 * own, which would hide it, so every call would need the full name.
 */
template <std::derived_from<std::exception> Error = std::invalid_argument>
    requires std::constructible_from<Error, const char *>
constexpr void throw_if(bool failed, const char *message)
{
    if (failed)
    {
        throw Error(message);
    }
}
} // namespace astro
