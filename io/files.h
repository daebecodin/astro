/** @file
 * Open and create files, and say why if that fails.
 */
#pragma once

#include "retry.h"

#include <cerrno>
#include <filesystem>
#include <fstream>
#include <memory>
#include <string_view>
#include <system_error>
#include <utility>
#include <vector>

namespace io::detail
{
/**
 * Throw std::filesystem::filesystem_error with the path and the reason, such as "File exists".
 * The reason comes from errno, so call this right after the failure.
 */
[[noreturn]] inline void throw_file_error(const char *message, const std::filesystem::path &path)
{
    throw std::filesystem::filesystem_error(message, path, std::error_code(errno, std::generic_category()));
}

/** Open a file for reading. Binary mode keeps every byte as it is, also on Windows. */
[[nodiscard]] inline std::unique_ptr<std::istream> open_file(const std::filesystem::path &path)
{
    return retry_while_busy([&] {
        auto file = std::make_unique<std::ifstream>(path, std::ios::binary);
        if (!*file)
        {
            throw_file_error("Cannot open the file", path);
        }
        return file;
    });
}

/**
 * Create a file for writing. An existing one is refused unless `overwrite` is set.
 * `noreplace` (C++23) checks and creates in a single step, so no other program can create the file in between.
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

/** A file that belongs to another one in the same folder: `orbit.csv` and "run" give `orbit.run.csv`. */
[[nodiscard]] inline std::filesystem::path companion_path(const std::filesystem::path &path, std::string_view kind)
{
    auto name = path.stem();
    name += ".";
    name += kind;
    name += path.extension();
    return path.parent_path() / name;
}

/** The name of a file while it is written: `orbit.h5` becomes `orbit.partial.h5`. */
[[nodiscard]] inline std::filesystem::path partial_path(const std::filesystem::path &path)
{
    return companion_path(path, "partial");
}

/**
 * A new file under a temporary name, so a failure never damages an existing file. This only handles names: create,
 * fill and close path() with the library of the format, then call finish(). `companions` lists additional files,
 * such as "run" for `orbit.run.csv`. All of them are created, replaced and removed together.
 *
 * The rules for users: https://daebecodin.github.io/astro/files/hdf5/#save-reuse-and-restart
 */
class unfinished_file
{
    std::filesystem::path target_;
    std::filesystem::path partial_;
    bool overwrite_;
    std::vector<std::string_view> companions_;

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

    /** Call `action` for the companions of a file and then for the file itself. */
    void for_each_file(const std::filesystem::path &main, const auto &action) const
    {
        for (const auto kind : companions_)
        {
            action(companion_path(main, kind));
        }
        action(main);
    }

    /** Throw if one of the final names is taken. */
    void check_targets_free() const
    {
        for_each_file(target_, [](const auto &path) { check_free("Cannot create the file", path); });
    }

  public:
    /**
     * Check all names. Without `overwrite`, an existing file is refused, also a partial one from a run that stopped
     * early. With it, partial files are removed now and the others stay until finish().
     * Paths become absolute, so the working folder can change. For a link, the file that it names is replaced.
     */
    unfinished_file(const std::filesystem::path &path, bool overwrite, std::vector<std::string_view> companions = {})
        : target_(std::filesystem::is_symlink(path) ? std::filesystem::canonical(path)
                                                    : std::filesystem::absolute(path)),
          partial_(partial_path(target_)), overwrite_(overwrite), companions_(std::move(companions))
    {
        if (overwrite)
        {
            for_each_file(target_, check_replaceable);
            remove();
        }
        else
        {
            check_targets_free();
            for_each_file(partial_, [](const auto &partial) {
                check_free("An earlier write was stopped or is still active. Set .overwrite = true to replace its file",
                           partial);
            });
        }
    }

    /** The temporary name. */
    [[nodiscard]] const std::filesystem::path &path() const noexcept
    {
        return partial_;
    }

    /**
     * Give the closed files their real names. Without `overwrite`, this throws if one appeared meanwhile.
     * The main file comes last, so it is never there without its companions. An old companion that the new recording
     * does not have is removed, because it would describe the old one.
     */
    void finish() const
    {
        if (!overwrite_)
        {
            check_targets_free();
        }
        for (const auto kind : companions_)
        {
            const auto partial = companion_path(partial_, kind);
            const auto target = companion_path(target_, kind);
            if (std::filesystem::exists(partial))
            {
                retry_while_busy([&] { std::filesystem::rename(partial, target); });
            }
            else
            {
                std::filesystem::remove(target);
            }
        }
        retry_while_busy([&] { std::filesystem::rename(partial_, target_); });
    }

    /** Remove the partial files. */
    void remove() const
    {
        for_each_file(partial_, [](const auto &partial) { std::filesystem::remove(partial); });
    }
};
} // namespace io::detail
