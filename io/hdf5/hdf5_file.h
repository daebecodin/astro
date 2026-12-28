/** @file
 * Open and create HDF5 files, and say why if that fails.
 *
 * HDF5 prints about 20 lines for every failure, even if the program catches the exception. For a
 * missing, protected or existing file, the exception does not contain the reason. A stream therefore
 * looks at the file first.
 */
#pragma once

#include "hdf5_schema.h"
#include "io/files.h"

#include <filesystem>
#include <format>
#include <stdexcept>
#include <string_view>
#include <system_error>

namespace io::detail
{
/** Open a recording for reading. Other files are refused by name. */
[[nodiscard]] inline HighFive::File open_recording(const std::filesystem::path &path)
{
    /* This throws if the file is missing or cannot be read. */
    (void)open_file(path);

    /* HDF5 can still fail, but then its exception says enough, such as "Not an HDF5 file". */
    const HighFive::SilenceHDF5 quiet;
    HighFive::File file = retry_while_busy([&] {
        try
        {
            return HighFive::File(path.string(), HighFive::File::ReadOnly);
        }
        catch (const HighFive::FileException &error)
        {
            /* HDF5 has no code for this, only a text. */
            if (std::string_view(error.what()).contains("Unable to lock file"))
            {
                throw std::filesystem::filesystem_error("Another program is writing to the file", path,
                                                        std::make_error_code(std::errc::resource_unavailable_try_again));
            }
            throw;
        }
    });
    if (!file.hasAttribute(schema::version_key))
    {
        throw std::invalid_argument(std::format("{} is not an Astro recording", path.string()));
    }
    return file;
}

/**
 * Create a file for a recording. An existing one is refused unless `overwrite` is set.
 *
 * The stream creates only new files. HDF5 itself has to erase an existing one, because it refuses to
 * do that while the file is still open. Its list stays on here: only the list gives that reason.
 */
[[nodiscard]] inline HighFive::File create_recording(const std::filesystem::path &path, bool overwrite)
{
    if (!overwrite || !std::filesystem::exists(path))
    {
        (void)create_file(path, false);
    }
    return HighFive::File(path.string(), HighFive::File::Overwrite);
}
} // namespace io::detail
