/** @file
 * Open, fill and close FITS files with EleFits, and report every problem as an exception.
 */
#pragma once

#include "io/disk_space.h"
#include "io/files.h"
#include "io/namespaces.h"

#include <EleFits/MefFile.h>
#include <algorithm>
#include <array>
#include <cerrno>
#include <concepts>
#include <cstdint>
#include <filesystem>
#include <fitsio.h>
#include <format>
#include <memory>
#include <ranges>
#include <stdexcept>
#include <string>
#include <string_view>
#include <system_error>
#include <vector>

/** Names of the tables. Changing one makes older files unreadable. */
namespace io::fits_schema
{
inline constexpr auto particles = "PARTICLES";     /**< One row per particle. */
inline constexpr auto run = "RUN";                 /**< One row with all settings and counters. */
inline constexpr auto trajectory = "TRAJECTORY";   /**< One row per saved time. */
inline constexpr auto diagnostics = "DIAGNOSTICS"; /**< One row per sample of the step data. */

inline constexpr auto format_version = "FORMAT_VERSION"; /**< The first column of RUN. */
inline constexpr std::uint64_t current_version = 1;
} // namespace io::fits_schema

namespace io::detail
{
namespace elefits = Euclid::Fits;

/** One column of a table. `width` numbers belong to each row. This borrows `data` and does not copy it. */
template <class T>
[[nodiscard]] auto fits_column(const std::string &name, std::string_view unit, std::size_t width,
                               const std::vector<T> &data)
{
    const elefits::ColumnInfo<T> info(name, std::string(unit), static_cast<long>(width));
    return elefits::make_column(info, static_cast<long>(data.size() / width), data.data());
}

/**
 * A column of texts, which this borrows as well. FITS reserves the same space for all of them.
 *
 * EleFits 5.3.1 without the patch of astro reads past the end of a text that fills its column. One
 * character more than the longest text, and at least two, let every program read the file.
 */
[[nodiscard]] inline auto fits_column(const std::string &name, const std::vector<std::string> &texts)
{
    const auto longest = std::ranges::max(texts | std::views::transform(&std::string::size));
    const elefits::ColumnInfo<std::string> info(name, "", std::max(static_cast<long>(longest) + 1, 2L));
    return elefits::make_column(info, static_cast<long>(texts.size()), texts.data());
}

/** CFITSIO compresses a new file only if it may also read brackets in the path as instructions. */
inline void check_compressed_path(const std::filesystem::path &path)
{
    if (path.extension() == ".gz" && path.string().find_first_of("[](){}") != std::string::npos)
    {
        throw std::invalid_argument(std::format(
            "{}: The path of a compressed FITS file cannot contain brackets. Leave out .gz", path.string()));
    }
}

/** EleFits cannot write its buffers to the disk before a file is closed. CFITSIO can. */
struct flushable_file : elefits::MefFile
{
    using elefits::MefFile::MefFile;

    [[nodiscard]] bool flush() const noexcept
    {
        int status = 0;
        fits_flush_buffer(m_fptr, 0, &status);
        return status == 0;
    }
};

/**
 * One open FITS file.
 *
 * EleFits closes a file in a destructor that must not fail. After a failed write, for example on a full
 * disk, closing fails too, and that would end the whole program. This class therefore closes the file
 * itself with CFITSIO.
 */
class fits_file
{
    std::filesystem::path path_;
    std::unique_ptr<flushable_file> file_;

    fits_file(const std::filesystem::path &path, elefits::FileMode mode)
        : path_(path), file_(std::make_unique<flushable_file>(path.string(), mode))
    {
        /* The default adds tests and comments that only cost time here. */
        file_->strategy().clear();
    }

    /** Release the file in any case. Return whether everything reached the disk. */
    bool release() noexcept
    {
        int status = 0;
        fits_close_file(file_->handover_to_cfitsio(), &status);
        file_.reset();
        return status == 0;
    }

    /** Close the damaged file and throw. CFITSIO only says that it could not write. The system knows the reason. */
    [[noreturn]] void fail_write()
    {
        const auto reason = errno ? errno : EIO;
        if (is_open())
        {
            release();
        }
        throw std::filesystem::filesystem_error("Cannot write the file", path_,
                                                std::error_code(reason, std::generic_category()));
    }

  public:
    /** Create a new file. An existing one is refused. */
    [[nodiscard]] static fits_file create(const std::filesystem::path &path)
    {
        const auto absolute = std::filesystem::absolute(path);
        check_compressed_path(absolute);
        check_new_file(absolute, 0, false);
        /* The stream knows why a file cannot be created. EleFits then needs a free name. */
        (void)create_file(absolute, false);
        std::filesystem::remove(absolute);
        return {absolute, elefits::FileMode::Create};
    }

    [[nodiscard]] static fits_file open(const std::filesystem::path &path)
    {
        const auto absolute = std::filesystem::absolute(path);
        /* This throws if the file is missing or cannot be read. */
        (void)open_file(path);
        try
        {
            return {absolute, elefits::FileMode::Read};
        }
        catch (const elefits::FitsError &)
        {
            throw std::invalid_argument(std::format("{} is not a FITS file", path.string()));
        }
    }

    fits_file(fits_file &&) = default;
    fits_file &operator=(fits_file &&) = delete;

    ~fits_file()
    {
        if (is_open())
        {
            release();
        }
    }

    [[nodiscard]] bool is_open() const noexcept
    {
        return file_ != nullptr;
    }

    [[nodiscard]] const std::filesystem::path &path() const noexcept
    {
        return path_;
    }

    [[nodiscard]] elefits::MefFile &get() const
    {
        return *file_;
    }

    [[nodiscard]] bool has(std::string_view table) const
    {
        for (long i = 0; i < file_->hdu_count(); ++i)
        {
            if ((*file_)[i].read_name() == table)
            {
                return true;
            }
        }
        return false;
    }

    /** Find a table that the file must have. */
    [[nodiscard]] const elefits::BintableHdu &table(const char *name) const
    {
        if (!has(name))
        {
            throw std::invalid_argument(std::format("{} has no table '{}'", path_.string(), name));
        }
        return file_->find<elefits::BintableHdu>(name);
    }

    /**
     * Run one step that writes about `bytes` to the file. Every write goes through here.
     *
     * The free space is checked first, while the file can still be closed properly. Afterwards the system
     * has all of the data, so the file survives if the program is killed.
     */
    void write(std::uintmax_t bytes, std::invocable auto &&action)
    {
        check_space(path_, bytes, free_space(path_));
        try
        {
            errno = 0;
            action();
        }
        catch (const elefits::FitsError &)
        {
            fail_write();
        }
        flush();
    }

    /** Hand everything written so far to the system. */
    void flush()
    {
        errno = 0;
        if (!file_->flush())
        {
            fail_write();
        }
    }

    /** CFITSIO keeps the last blocks in memory, so an error can show up only here. */
    void close()
    {
        errno = 0;
        if (is_open() && !release())
        {
            fail_write();
        }
    }
};
} // namespace io::detail
