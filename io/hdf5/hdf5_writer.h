#pragma once

#include "core/simulation/trajectory/trajectory.h"
#include "hdf5_diagnostics.h"
#include <algorithm>
#include <concepts>
#include <filesystem>
#include <iterator>
#include <memory>
#include <optional>
#include <span>
#include <stdexcept>
#include <tuple>
#include <utility>
#include <vector>

namespace io
{
struct hdf5_options
{
    unsigned compression = 0; /**< Zero disables deflate. Levels 1 through 9 enable it. */
    bool overwrite = false;
    bool flush_on_record = true;

    bool operator==(const hdf5_options &) const = default;
};

/** One recording per file. Keep HighFive operations on one I/O thread. */
template <astro::math::floating_point real = double> class hdf5_writer
{
    using chunk_type = astro::nbody::detail::chunk_type<real>;
    using id_type = astro::particle::particle_id;
    using run_type = astro::nbody::run_metadata<real>;
    using File = HighFive::File;

    /** Closing releases all handles and buffers but preserves the recording summary. */
    struct output_state
    {
        File file;
        hdf5_options options;
        detail::datasets_type datasets;
        chunk_type chunk;
        std::optional<detail::diagnostic_datasets> diagnostics;
        astro::nbody::diagnostic_history<real> pending;
        std::size_t diagnostics_written{};
        std::optional<real> last_diagnostic;
        astro::nbody::run_counts last_counts{};
        std::optional<run_type> run;
        std::size_t capacity{};
        real last{};
        std::optional<HighFive::Group> statistics;
        bool dirty{};

        /// Borrow only the fields used for each stage of a buffered write.
        auto write_settings() noexcept
        {
            return std::tie(options, last);
        }
        auto frame_buffer() noexcept
        {
            return std::tie(chunk, capacity, last, dirty);
        }
        auto storage() noexcept
        {
            return std::tie(file, options, datasets, capacity);
        }
        auto diagnostic_buffer() noexcept
        {
            return std::tie(diagnostics, pending, diagnostics_written, last_diagnostic, last_counts, run, dirty);
        }
        auto checkpoint() noexcept
        {
            return std::tie(file, options, run, statistics, diagnostics, dirty);
        }

        std::size_t diagnostic_count() const noexcept
        {
            return diagnostics_written + pending.times.size();
        }
    };

    std::unique_ptr<output_state> output_;
    std::vector<id_type> ids_;
    std::size_t frames_{};
    bool velocities_{};

    output_state &active()
    {
        if (!is_open())
        {
            throw std::logic_error("HDF5 writer is closed or failed");
        }
        return *output_;
    }

    /** A partial write cannot be retried. Release all handles if it throws. */
    void commit(std::invocable auto &&operation)
    {
        try
        {
            operation();
        }
        catch (...)
        {
            output_.reset();
            throw;
        }
    }

    void take(hdf5_writer &other) noexcept
    {
        auto &[output, ids, frames, velocities] = other;
        output_ = std::move(output);
        ids_ = std::exchange(ids, {});
        frames_ = std::exchange(frames, 0);
        velocities_ = std::exchange(velocities, false);
    }

    void create_datasets(output_state &out);
    void write_batch(const chunk_type &chunk);
    void drain(output_state &out);
    void create_diagnostics(output_state &out, const astro::nbody::diagnostic_options &options);
    void prepare_diagnostics(output_state &out, const astro::nbody::diagnostic_options &options);
    void write_batch(const astro::nbody::diagnostic_history<real> &samples);
    void drain_diagnostics(output_state &out);

  public:
    explicit hdf5_writer(const std::filesystem::path &path, hdf5_options options = {})
    {
        const auto &[compression, overwrite, flush_on_record] = options;
        constexpr unsigned max_compression = 9; /* The strongest gzip level. */
        if (compression > max_compression)
        {
            throw std::invalid_argument("Invalid HDF5 compression level");
        }
        auto mode = overwrite ? File::Overwrite : File::Excl;
        output_ = std::make_unique<output_state>(File(path.string(), mode), options);
    }

    hdf5_writer(hdf5_writer &&other) noexcept
    {
        take(other);
    }

    hdf5_writer &operator=(hdf5_writer &&other)
    {
        if (this != &other)
        {
            close();
            take(other);
        }
        return *this;
    }

    ~hdf5_writer() noexcept
    {
        try
        {
            close();
        }
        catch (...)
        { /* Explicit close reports delayed errors. */
        }
    }

    void initialize(std::span<const id_type> ids, bool velocities);
    void append(real time, const astro::ode::state<real> &state);
    void append_diagnostic(real time, real dt, astro::nbody::run_counts counts,
                           const astro::nbody::diagnostic_options &options);
    void write(const astro::nbody::trajectory<real> &history);
    void set_metadata(const run_type &run);
    void flush();
    void close()
    {
        if (is_open())
        {
            flush();
        }
        output_.reset();
    }

    [[nodiscard]] bool is_open() const noexcept
    {
        return output_ != nullptr;
    }
    [[nodiscard]] std::size_t frame_count() const noexcept
    {
        return frames_;
    }
    [[nodiscard]] std::size_t particle_count() const noexcept
    {
        return ids_.size();
    }
    [[nodiscard]] bool has_velocities() const noexcept
    {
        return velocities_;
    }
    [[nodiscard]] std::span<const id_type> ids() const noexcept
    {
        return ids_;
    }
};
} // namespace io

#include "hdf5_writer.tpp"
