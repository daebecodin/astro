/** @file
 * Run the chunks of a loop on several threads.
 */
#pragma once

#include <algorithm>
#include <atomic>
#include <cstddef>
#include <deque>
#include <exception>
#include <memory>
#include <mutex>
#include <semaphore>
#include <thread>
#include <utility>

namespace astro::detail
{
/**
 * Threads that share the chunks of a loop.
 *
 *     const thread_pool threads(4);
 *     threads.for_chunks(count, 32, [&](std::size_t begin, std::size_t end) { ... });
 *
 * The calling thread does its share, so a pool of one starts no thread and only runs the loop. Every
 * thread takes the next chunk when it has finished its last one, so a slow core gets fewer chunks.
 *
 * A copy starts threads of its own, so copied simulations can run at the same time. One pool runs one
 * loop at a time. Do not call for_chunks() from two threads or from inside `work`.
 */
class thread_pool
{
  public:
    /** Only the calling thread. */
    thread_pool() = default;

    /** Count the calling thread. Throws std::system_error if the system cannot start enough threads. */
    [[gnu::cold]] explicit thread_pool(std::size_t threads)
        : crew_(threads > 1 ? std::make_unique<crew>(threads - 1) : nullptr)
    {
    }

    [[gnu::cold]] thread_pool(const thread_pool &other) : thread_pool(other.size())
    {
    }
    thread_pool(thread_pool &&) noexcept = default;
    thread_pool &operator=(thread_pool other) noexcept
    {
        std::swap(crew_, other.crew_);
        return *this;
    }
    ~thread_pool() = default;

    /** Count all threads, including the calling one. */
    [[nodiscard]] std::size_t size() const noexcept
    {
        return crew_ ? crew_->size() + 1 : 1;
    }

    /**
     * Call work(begin, end) for chunks that cover [0, count) once.
     *
     * Chunks run at the same time, so they must not write to the same element. If one throws, the
     * remaining chunks are skipped and the first exception is thrown again here.
     */
    template <typename Work> void for_chunks(std::size_t count, std::size_t chunk, const Work &work) const
    {
        const chunk_call call = [](const void *function, std::size_t begin, std::size_t end) {
            (*static_cast<const Work *>(function))(begin, end);
        };
        if (crew_ && count > chunk)
        {
            crew_->run(count, chunk, &work, call);
            return;
        }
        for (std::size_t begin = 0; begin < count; begin += chunk)
        {
            call(&work, begin, std::min(begin + chunk, count));
        }
    }

  private:
    /** Calls the loop body behind `work` for one chunk. It hides the type, so all loops share one run(). */
    using chunk_call = void (*)(const void *work, std::size_t begin, std::size_t end);

    /**
     * The threads besides the calling one. They refer to this object, so it never moves.
     *
     * GCC only inlines a limited amount of code per program. `cold` marks functions that calculate nothing,
     * which leaves more of that limit for the solvers. Without it, WHFast gets 8% slower with ten bodies.
     */
    class crew
    {
      public:
        crew() = default;

        /* crew() has finished when the body runs. If a thread cannot start, the destructor stops the others. */
        [[gnu::cold]] explicit crew(std::size_t helpers) : crew()
        {
            for (std::size_t i = 0; i < helpers; ++i)
            {
                helper &added = helpers_.emplace_back();
                added.thread = std::thread([this, &added] { help_until_stopped(added.start); });
            }
        }

        [[gnu::cold]] ~crew()
        {
            stopping_ = true;
            for (auto &[start, thread] : helpers_)
            {
                if (thread.joinable())
                {
                    start.release();
                    thread.join();
                }
            }
        }

        [[nodiscard]] std::size_t size() const noexcept
        {
            return helpers_.size();
        }

        /** Requires more than one chunk. */
        [[gnu::cold]] void run(std::size_t count, std::size_t chunk, const void *work, chunk_call call)
        {
            work_ = work;
            call_ = call;
            count_ = count;
            chunk_ = chunk;
            next_ = 0;

            /* Waking a helper takes time, so each one needs two chunks to be worth it. The first helpers are woken
               every time. They are the least likely to be asleep. */
            const std::size_t chunks = (count + chunk - 1) / chunk;
            const std::size_t wanted = std::min(helpers_.size(), chunks / 2);
            busy_ = wanted;
            for (std::size_t i = 0; i < wanted; ++i)
            {
                helpers_[i].start.release();
            }
            take_chunks();
            wait_for_helpers(wanted);
            if (error_)
            {
                std::rethrow_exception(std::exchange(error_, nullptr));
            }
        }

      private:
        struct helper
        {
            std::binary_semaphore start{0}; /**< One permit is one call to take_chunks(). */
            std::thread thread;
        };

        [[gnu::cold]] void help_until_stopped(std::binary_semaphore &start)
        {
            for (start.acquire(); !stopping_; start.acquire())
            {
                take_chunks();
                if (--busy_ == 0)
                {
                    busy_.notify_one();
                }
            }
        }

        /** Work until every chunk is taken or one has failed. Other threads may still be busy with theirs. */
        void take_chunks() noexcept
        {
            try
            {
                for (std::size_t begin = next_.fetch_add(chunk_); begin < count_; begin = next_.fetch_add(chunk_))
                {
                    call_(work_, begin, std::min(begin + chunk_, count_));
                }
            }
            catch (...)
            {
                next_ = count_;
                const std::scoped_lock lock(error_mutex_);
                if (!error_)
                {
                    error_ = std::current_exception();
                }
            }
        }

        /** Take back the permits of helpers that have not started. A busy computer may wake them late. */
        void wait_for_helpers(std::size_t wanted)
        {
            for (std::size_t i = 0; i < wanted; ++i)
            {
                if (helpers_[i].start.try_acquire())
                {
                    --busy_;
                }
            }
            for (std::size_t busy = busy_; busy != 0; busy = busy_)
            {
                busy_.wait(busy);
            }
        }

        /* The current loop. It changes only while no helper is busy. */
        const void *work_ = nullptr;
        chunk_call call_ = nullptr;
        std::size_t count_ = 0, chunk_ = 1;

        std::atomic<std::size_t> next_{0}; /**< First index that no thread has taken. */
        std::atomic<std::size_t> busy_{0}; /**< Helpers that were woken and have not finished. */
        std::atomic<bool> stopping_{false};
        std::mutex error_mutex_;
        std::exception_ptr error_;   /**< The first exception of the current loop. */
        std::deque<helper> helpers_; /**< Unlike a vector, a deque never moves its elements. */
    };

    std::unique_ptr<crew> crew_;
};
} // namespace astro::detail
