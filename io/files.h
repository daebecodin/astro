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

/** The name of a file while it is written: `orbit.h5` becomes `orbit.partial.h5` in the same folder. */
[[nodiscard]] inline std::filesystem::path partial_path(const std::filesystem::path &path)
{
    auto name = path.stem();
    name += ".partial";
    name += path.extension();
    return path.parent_path() / name;
}

/**
 * A new file under a temporary name, which gets its real name when it is complete.
 *
 *     const unfinished_file file("orbit.h5", overwrite);
 *     ...                 create and fill file.path()
 *     file.finish();
 *
 * A failure can therefore never damage an existing file, and a file with its real name is always
 * complete. The object only handles names. Create, close and fill the file with its own library.
 */
class unfinished_file
{
    std::filesystem::path target_;
    std::filesystem::path partial_;
    bool overwrite_;

    /** Refuse an existing file. The reason is the one that the system itself would give. */
    static void check_free(const char *message, const std::filesystem::path &path)
    {
        if (std::filesystem::exists(path))
        {
            throw std::filesystem::filesystem_error(message, path, std::make_error_code(std::errc::file_exists));
        }
    }

    /** Renaming would also replace a write-protected file, so ask for permission to write first. */
    static void check_replaceable(const std::filesystem::path &path)
    {
        if (std::filesystem::exists(path) && !std::fstream(path, std::ios::binary | std::ios::in | std::ios::out))
        {
            throw_file_error("Cannot replace the file", path);
        }
    }

  public:
    /**
     * Check both names without creating anything. An existing file is refused unless `overwrite` is
     * set. This includes a partial one, which can hold the results of a run that stopped early.
     *
     * The paths are absolute, so a change of the working folder does not matter. A link stays a link,
     * and the file that it names is replaced.
     */
    unfinished_file(const std::filesystem::path &path, bool overwrite)
        : target_(std::filesystem::is_symlink(path) ? std::filesystem::canonical(path)
                                                    : std::filesystem::absolute(path)),
          partial_(partial_path(target_)), overwrite_(overwrite)
    {
        if (overwrite)
        {
            check_replaceable(target_);
        }
        else
        {
            check_free("Cannot create the file", target_);
            check_free("An earlier write was stopped or is still active. Set .overwrite = true to replace its file",
                       partial_);
        }
    }

    /** The temporary name. */
    [[nodiscard]] const std::filesystem::path &path() const noexcept
    {
        return partial_;
    }

    /** Give the closed file its real name. Without `overwrite`, a file that appeared meanwhile stays. */
    void finish() const
    {
        if (!overwrite_)
        {
            check_free("Cannot create the file", target_);
        }
        std::filesystem::rename(partial_, target_);
    }

    void remove() const
    {
        std::filesystem::remove(partial_);
    }
};
} // namespace io::detail
