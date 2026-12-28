#include "core/cleanup.h"

#include <gtest/gtest.h>
#include <memory>
#include <stdexcept>
#include <string>
#include <type_traits>

namespace
{
using astro::detail::capture_failure;
using astro::detail::cleanup_on_failure;

TEST(CleanupOnFailure, SuccessReturnsTheResultWithoutCleanup)
{
    bool cleaned = false;
    const auto value = cleanup_on_failure([] { return std::make_unique<int>(3); }, [&] { cleaned = true; });
    EXPECT_EQ(*value, 3);
    EXPECT_FALSE(cleaned);
}

TEST(CleanupOnFailure, ReferencesAreNotCopied)
{
    int stored = 1;
    const auto borrow = [&]() -> int & { return stored; };
    static_assert(std::is_same_v<decltype(cleanup_on_failure(borrow, [] {})), int &>);
    cleanup_on_failure(borrow, [] {}) = 2;
    EXPECT_EQ(stored, 2);
}

/** Return the message that reaches the caller. */
std::string message_after(auto cleanup)
{
    try
    {
        cleanup_on_failure([] { throw std::range_error("solver"); }, cleanup);
    }
    catch (const std::range_error &error)
    {
        return error.what();
    }
    return "wrong exception";
}

TEST(CleanupOnFailure, FailureCleansUpOnceAndKeepsTheException)
{
    int cleanups = 0;
    EXPECT_EQ(message_after([&] { ++cleanups; }), "solver");
    EXPECT_EQ(cleanups, 1);
}

TEST(CleanupOnFailure, FailingCleanupDoesNotHideTheFirstException)
{
    EXPECT_EQ(message_after([] { throw std::logic_error("cleanup"); }), "solver");
}

TEST(CaptureFailure, SuccessHasNoMessage)
{
    bool ran = false;
    EXPECT_EQ(capture_failure([&] { ran = true; }), std::nullopt);
    EXPECT_TRUE(ran);
}

TEST(CaptureFailure, FailureReturnsItsMessage)
{
    EXPECT_EQ(capture_failure([] { throw std::range_error("solver"); }), "solver");
    /* An empty message is still a failure. */
    EXPECT_EQ(capture_failure([] { throw std::runtime_error(""); }), "");
}

TEST(CaptureFailure, OtherExceptionTypesReachTheCaller)
{
    EXPECT_THROW((void)capture_failure([] { throw 1; }), int);
}
} // namespace
