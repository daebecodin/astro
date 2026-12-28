/** @file
 * Run an operation that may throw: undo its partial work, or keep its error message.
 * This header needs only the standard library, so every library in this repository can include it.
 */
#pragma once

#include <concepts>
#include <exception>
#include <functional>
#include <optional>
#include <string>
#include <utility>

namespace common
{
/**
 * Return the result of `action`. If it throws, run `cleanup` and rethrow the same exception.
 *
 *     cleanup_on_failure([&] { names.push_back(name); }, [&] { ids.pop_back(); });
 *
 * Use it when a failure needs undoing, whatever its type. That includes std::bad_alloc, so the
 * caller cannot test for the failure beforehand.
 *
 * - After a success, `cleanup` does not run.
 * - If `cleanup` throws as well, its exception is dropped. The caller sees what went wrong first.
 */
template <std::invocable Action, std::invocable Cleanup>
decltype(auto) cleanup_on_failure(Action &&action, Cleanup &&cleanup)
{
    try
    {
        return std::invoke(std::forward<Action>(action));
    }
    catch (...)
    {
        try
        {
            std::invoke(std::forward<Cleanup>(cleanup));
        }
        catch (...)
        { /* The first failure is the one to report. */
        }
        throw;
    }
}

/**
 * Run `action` and return its error message, or an empty optional if it succeeded.
 *
 *     if (const auto error = capture_failure([&] { row.solve(); }))
 *     {
 *         row.failure = *error;
 *     }
 *
 * Use it when one failure must not stop the rest of the work, such as one method in a benchmark.
 * Use cleanup_on_failure() when the caller still has to see the exception.
 *
 * - An exception with no text returns an empty string, which still differs from success.
 * - Only std::exception and its derived types are captured. Anything else reaches the caller.
 */
template <std::invocable Action> [[nodiscard]] std::optional<std::string> capture_failure(Action &&action)
{
    try
    {
        std::invoke(std::forward<Action>(action));
        return std::nullopt;
    }
    catch (const std::exception &error)
    {
        return error.what();
    }
}
} // namespace common
