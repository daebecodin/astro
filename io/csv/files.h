/** @file
 * Open and create files, and say why if that fails.
 */
#pragma once

#include <cerrno>
#include <filesystem>
#include <fstream>
#include <memory>
#include <system_error>

namespace io::detail
{
/**
 * Report a failed file operation with its path and its reason, such as "File exists".
 *
 * A stream only knows that it failed. The system keeps the reason in errno, so call this right
 * after the failure.
 */
[[noreturn]] inline void throw_file_error(const char *message, const std::filesystem::path &path)
{
    throw std::filesystem::filesystem_error(message, path, std::error_code(errno, std::generic_category()));
}

/** Open a file for reading. Binary mode keeps every byte as it is, also on Windows. */
[[nodiscard]] inline std::unique_ptr<std::istream> open_file(const std::filesystem::path &path)
{
    auto file = std::make_unique<std::ifstream>(path, std::ios::binary);
    if (!*file)
    {
        throw_file_error("Cannot open the file", path);
    }
    return file;
}

/**
 * Create a file for writing. An existing one is refused unless `overwrite` is set.
 *
 * `noreplace` is new in C++23. It looks for the file and creates it in a single step, so no other
 * program can create the same file in between.
 */
[[nodiscard]] inline std::ofstream create_file(const std::filesystem::path &path, bool overwrite)
{
    std::ofstream file(path, std::ios::binary | (overwrite ? std::ios::trunc : std::ios::noreplace));
    if (!file)
    {
        throw_file_error("Cannot create the file", path);
    }
    return file;
}
} // namespace io::detail
