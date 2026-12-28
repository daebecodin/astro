/** @file
 * Try a file operation again while another program keeps the file locked.
 */
#pragma once

#include <chrono>
#include <concepts>
#include <filesystem>
#include <system_error>
#include <thread>
#include <utility>

namespace io::detail
{
/* The waiting times double: 25, 50, 100, 200 and 400 ms. After less than a second the error counts. */
inline constexpr std::chrono::milliseconds first_wait{25};
inline constexpr std::chrono::milliseconds longest_wait{400};

/**
 * Whether an error means that another program uses the file at the moment, which can end soon.
 *
 * A missing file, a full disk or a wrong permission does not get better by waiting. Windows is the
 * exception: it reports a file that is open elsewhere, for example in Excel, as a missing permission.
 */
[[nodiscard]] inline bool is_busy(const std::error_code &code)
{
    using enum std::errc;
#ifdef _WIN32
    if (code == permission_denied || code == no_lock_available)
    {
        return true;
    }
#endif
    return code == resource_unavailable_try_again || code == device_or_resource_busy || code == text_file_busy;
}

/** Return the result of `action`. While it throws because of a busy file, wait and call it again. */
template <std::invocable Action> auto retry_while_busy(Action &&action)
{
    for (auto wait = first_wait; wait <= longest_wait; wait *= 2)
    {
        try
        {
            return action();
        }
        catch (const std::filesystem::filesystem_error &error)
        {
            if (!is_busy(error.code()))
            {
                throw;
            }
        }
        std::this_thread::sleep_for(wait);
    }
    return action();
}
} // namespace io::detail
