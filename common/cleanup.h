/** @file
 * Run an operation that may throw: undo its partial work, or keep its message. Needs only the standard library.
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
 * Return the result of `action`. If it throws, run `cleanup` and rethrow the same exception, whatever its type.
 * If `cleanup` throws as well, its exception is dropped, so the caller sees what went wrong first.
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
 * Run `action` and return its error message, or an empty optional if it succeeded. An exception without text gives an
 * empty string. Only std::exception and its derived types are captured. Anything else reaches the caller.
 * Use it when one failure must not stop the rest of the work, and cleanup_on_failure() when the caller must see it.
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
