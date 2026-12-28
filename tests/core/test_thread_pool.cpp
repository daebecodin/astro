#include "core/thread_pool.h"

#include <algorithm>
#include <atomic>
#include <chrono>
#include <gtest/gtest.h>
#include <stdexcept>
#include <thread>
#include <vector>

namespace
{
using astro::detail::thread_pool;

/// One pool runs many loops, so a helper that wakes up late must not disturb the next loop.
TEST(ThreadPool, ChunksCoverEveryIndexOnce)
{
    constexpr std::size_t chunk = 8;
    for (std::size_t size : {1, 2, 5})
    {
        const thread_pool threads(size);
        EXPECT_EQ(threads.size(), size);
        for (int repeat = 0; repeat < 50; ++repeat)
        {
            for (std::size_t count : {0, 1, 8, 9, 100})
            {
                std::vector<int> visits(count);
                std::atomic<bool> fits = true;
                threads.for_chunks(count, chunk, [&](std::size_t begin, std::size_t end) {
                    fits = fits && begin % chunk == 0 && end == std::min(begin + chunk, count);
                    std::for_each(visits.begin() + begin, visits.begin() + end, [](int &visit) { ++visit; });
                });
                EXPECT_TRUE(fits);
                EXPECT_EQ(std::ranges::count(visits, 1), std::ssize(visits)) << count;
            }
        }
    }
}

/// Every other test would also pass if the calling thread did all the work.
TEST(ThreadPool, HelpersWorkWhileTheCallerIsBusy)
{
    const thread_pool threads(2);
    const auto caller = std::this_thread::get_id();
    const auto deadline = std::chrono::steady_clock::now() + std::chrono::seconds(10);
    std::atomic<bool> helped = false;
    threads.for_chunks(4, 1, [&](std::size_t, std::size_t) {
        if (std::this_thread::get_id() != caller)
        {
            helped = true;
        }
        /* The caller stays in its chunk until a helper has taken one. */
        while (!helped && std::chrono::steady_clock::now() < deadline)
        {
            std::this_thread::yield();
        }
    });
    EXPECT_TRUE(helped);
}

TEST(ThreadPool, AnExceptionReachesTheCallerAndThePoolStaysUsable)
{
    const thread_pool threads(3);
    for (int repeat = 0; repeat < 50; ++repeat)
    {
        /* The bad chunk may run on any thread, including the calling one. */
        const auto fail = [&](std::size_t begin, std::size_t) {
            if (begin == static_cast<std::size_t>(repeat))
            {
                throw std::domain_error("bad chunk");
            }
        };
        EXPECT_THROW(threads.for_chunks(50, 1, fail), std::domain_error);
        std::atomic<std::size_t> visited = 0;
        threads.for_chunks(50, 1, [&](std::size_t, std::size_t) { ++visited; });
        EXPECT_EQ(visited, 50u);
    }
}

TEST(ThreadPool, CopiesStartTheirOwnThreadsAndMovesTakeThem)
{
    thread_pool first(3);
    const thread_pool copy = first;
    thread_pool taken = std::move(first);
    EXPECT_EQ(copy.size(), 3u);
    EXPECT_EQ(taken.size(), 3u);
    EXPECT_EQ(first.size(), 1u);

    /* The copy still works after the original has replaced its threads. */
    taken = thread_pool(2);
    EXPECT_EQ(taken.size(), 2u);
    std::atomic<std::size_t> visited = 0;
    copy.for_chunks(50, 1, [&](std::size_t, std::size_t) { ++visited; });
    EXPECT_EQ(visited, 50u);
}
} // namespace
