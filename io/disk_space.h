/** @file
 * Check that the disk has room before HDF5 or FITS files grow.
 *
 * HDF5 1.14 cannot recover from a full disk. After a failed write it crashes the whole program
 * while it closes the file, so an exception never reaches the caller. The only safe time to
 * notice a full disk is before the write. FITS files can recover, but this fails earlier and says how
 * much is missing.
 *
 * Another program can still fill the disk between the check and the write. The reserve below
 * makes that unlikely, but nothing can rule it out.
 */
#pragma once

#include "core/settings.h"
#include "core/simulation/trajectory/trajectory.h"
#include "io/namespaces.h"

#include <algorithm>
#include <cstddef>
#include <cstdint>
#include <filesystem>
#include <format>
#include <limits>
#include <system_error>

namespace io::detail
{
/**
 * Free space that must remain after every write, 16 MiB.
 *
 * It covers what HDF5 still holds in memory and writes later: up to 1 MiB of cached samples for
 * each of the eleven growing datasets, and a few MiB for the structure of the file.
 */
inline constexpr std::uintmax_t disk_reserve = 16 * 1024 * 1024;

/** The size of an existing file, or zero if there is none. */
inline std::uintmax_t existing_size(const std::filesystem::path &path)
{
    std::error_code error;
    const auto size = std::filesystem::file_size(path, error);
    return error ? 0 : size;
}

/** The amount of free space if the system cannot tell. It is also what std::filesystem uses. */
inline constexpr std::uintmax_t unknown_space = std::numeric_limits<std::uintmax_t>::max();

/**
 * Free bytes on the disk that holds `path`. The file itself does not have to exist yet.
 *
 * If the system cannot tell, for example because the folder is missing, the result is
 * `unknown_space`, which passes every check. HDF5 then reports the real problem when it opens the
 * file.
 */
inline std::uintmax_t free_space(const std::filesystem::path &path)
{
    std::error_code error;
    const bool exists = std::filesystem::exists(path, error);
    const auto location = exists ? path : std::filesystem::absolute(path, error).parent_path();
    const auto available = std::filesystem::space(location, error).available;
    if (error)
    {
        return unknown_space;
    }
    /* On a completely full disk, libc++ also returns the "unknown" value, but without an error. */
    return available == unknown_space ? 0 : available;
}

/**
 * Throw std::filesystem::filesystem_error unless `bytes` and the reserve fit into `available`.
 * Its code() equals std::errc::no_space_on_device, so a caller can recognize this case.
 */
inline void check_space(const std::filesystem::path &path, std::uintmax_t bytes, std::uintmax_t available)
{
    if (available >= disk_reserve && bytes <= available - disk_reserve)
    {
        return;
    }
    constexpr double megabyte = 1e6;
    const auto needed = static_cast<double>(bytes) + static_cast<double>(disk_reserve);
    throw std::filesystem::filesystem_error(
        std::format("Not enough disk space for the recording, {:.1f} MB needed and {:.1f} MB free", needed / megabyte,
                    static_cast<double>(available) / megabyte),
        path, std::make_error_code(std::errc::no_space_on_device));
}

/**
 * Check the space for a new file before opening it.
 *
 * Opening a file with `overwrite` erases the previous recording at once. Checking first keeps
 * that recording when the new one does not fit. Its own size counts as free, because
 * overwriting releases it.
 *
 * A new file needs the reserve twice. The structure of the file uses part of it, and the writes
 * that follow still ask for a full one.
 */
inline void check_new_file(const std::filesystem::path &path, std::uintmax_t bytes, bool overwrite)
{
    const auto available = free_space(path);
    const auto released = overwrite ? existing_size(path) : 0;
    /* Adding to `unknown_space` must not wrap around to a small number. */
    check_space(path, bytes + disk_reserve, available + std::min(released, unknown_space - available));
}

/**
 * Bytes on disk for rows [begin, end) of a growing dataset.
 *
 * HDF5 stores such a dataset in chunks of `chunk_rows` rows and always writes whole chunks. One
 * row therefore needs as much space as a full chunk.
 */
constexpr std::uintmax_t chunked_bytes(std::size_t begin, std::size_t end, std::size_t chunk_rows,
                                       std::size_t row_bytes)
{
    if (begin == end)
    {
        return 0;
    }
    const auto first = begin / chunk_rows;
    const auto last = (end - 1) / chunk_rows;
    return std::uintmax_t{last - first + 1} * chunk_rows * row_bytes;
}

/** Bytes in one diagnostic sample: its time and the selected columns. */
template <math::floating_point real> constexpr std::size_t diagnostic_bytes(const nbody::diagnostic_options &options)
{
    const std::size_t reals = options.timesteps ? 2 : 1;
    const std::size_t counters = std::size_t{options.evaluations} + std::size_t{options.rejections};
    return reals * sizeof(real) + counters * sizeof(std::uint64_t);
}

/** Bytes for the run settings that grow with the system: particle IDs, their properties and output times. */
template <math::floating_point real> std::uintmax_t settings_bytes(const nbody::run_settings<real> &settings)
{
    constexpr std::size_t id_bytes = sizeof(std::uint64_t);
    constexpr std::size_t name_overhead = 40; /* HDF5 stores a reference, a header and padding with each name. */
    std::uintmax_t bytes = settings.save_times.size() * sizeof(real);
    for (const auto &body : settings.particles)
    {
        bytes += id_bytes + body.name.size() + name_overhead + sizeof(body.mass) + sizeof(body.radius);
    }
    return bytes;
}

/** Bytes for the times and coordinates of all frames, without compression. */
template <math::floating_point real>
constexpr std::uintmax_t frames_bytes(std::size_t frames, std::size_t particles, bool velocities)
{
    using chunk = nbody::detail::chunk_type<real>;
    return chunked_bytes(0, frames, chunk::capacity(particles, velocities), chunk::frame_bytes(particles, velocities));
}

/** Bytes that a complete trajectory needs without compression. */
template <math::floating_point real> std::uintmax_t recording_bytes(const nbody::trajectory<real> &history)
{
    const auto frames = frames_bytes<real>(history.frame_count(), history.particle_count(), history.has_velocities());
    const auto samples = chunked_bytes(0, history.diagnostics().times.size(), astro::settings::max_batch_rows,
                                       diagnostic_bytes<real>(history.diagnostic_settings()));
    const auto &metadata = history.metadata();
    const bool has_settings = metadata && metadata->settings;
    return frames + samples + (has_settings ? settings_bytes(*metadata->settings) : 0);
}
} // namespace io::detail
