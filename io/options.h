/** @file
 * Optional settings that every file format shares.
 */
#pragma once

#include "format.h"

#include <cstddef>
#include <optional>

namespace io
{
/** Choose the state that load() returns. Without an index it is the start of the run. */
struct load_options
{
    std::optional<std::size_t> index{}; /**< A saved frame, counted from zero. */
};

/** Print one saved frame, as in `print(file, {.index = 3})`. */
struct frame_options
{
    std::size_t index; /**< Counted from zero. */
    io::format format{};
};
} // namespace io
