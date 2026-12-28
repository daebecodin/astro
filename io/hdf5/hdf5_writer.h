#pragma once

#include "core/cleanup.h"
#include "core/simulation/trajectory/trajectory.h"
#include "hdf5_diagnostics.h"
#include "hdf5_file.h"
#include "io/disk_space.h"
#include "io/namespaces.h"
#include "math/throw_if.h"
#include <algorithm>
#include <concepts>
#include <cstdint>
#include <filesystem>
#include <iterator>
#include <memory>
#include <optional>
#include <span>
#include <stdexcept>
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
template <math::floating_point real = double> class hdf5_writer
{
    using chunk_type = nbody::detail::chunk_type<real>;
    using id_type = particle::particle_id;
    using run_type = nbody::run_metadata<real>;
    using File = HighFive::File;

    /** Closing releases all handles and buffers but preserves the recording summary. */
    struct output_state
    {
        std::filesystem::path path; /**< Absolute, so it stays valid if the working directory changes. */
        File file;
        hdf5_options options;
        detail::datasets_type datasets;
        chunk_type chunk;
        std::optional<detail::diagnostic_datasets> diagnostics;
        nbody::diagnostic_history<real> pending;
        std::size_t diagnostics_written{};
        std::optional<real> last_diagnostic;
        nbody::run_counts last_counts{};
        std::optional<run_type> run;
        std::size_t capacity{};
        real last{};
        std::optional<HighFive::Group> statistics;
        bool dirty{};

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
        astro::throw_if<std::logic_error>(!is_open(), "HDF5 writer is closed or failed");
        return *output_;
    }

    /**
     * Run one step that writes about `bytes` to the file. Every write goes through here.
     *
     * The free space is checked first, because HDF5 crashes the program after a failed write. A
     * partial write cannot be retried, so any failure releases all handles.
     */
    void commit(std::uintmax_t bytes, std::invocable auto &&operation)
    {
        const auto write = [&] {
            detail::check_space(output_->path, bytes, detail::free_space(output_->path));
            operation();
        };
        astro::detail::cleanup_on_failure(write, [&] { output_.reset(); });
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
    void write_frames(const nbody::trajectory<real> &history);
    void write_diagnostics(const nbody::trajectory<real> &history);
    void check_new_settings(const nbody::run_settings<real> &settings) const;
    void write_run(output_state &out);
    void write_batch(const chunk_type &chunk);
    void drain(output_state &out);
    void create_diagnostics(output_state &out, const nbody::diagnostic_options &options);
    void prepare_diagnostics(output_state &out, const nbody::diagnostic_options &options);
    void write_batch(const nbody::diagnostic_history<real> &samples);
    void drain_diagnostics(output_state &out);

  public:
    explicit hdf5_writer(const std::filesystem::path &path, hdf5_options options = {})
    {
        constexpr unsigned max_compression = 9; /* The strongest gzip level. */
        astro::throw_if(options.compression > max_compression, "Invalid HDF5 compression level");
        detail::check_new_file(path, 0, options.overwrite);
        output_ = std::make_unique<output_state>(std::filesystem::absolute(path),
                                                 detail::create_recording(path, options.overwrite), options);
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
    void append(real time, const ode::state<real> &state);
    void append_diagnostic(real time, real dt, nbody::run_counts counts, const nbody::diagnostic_options &options);
    void write(const nbody::trajectory<real> &history);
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

namespace detail
{
/**
 * Create a file and let `write(writer)` fill it. A failure leaves no partial file behind, and an
 * existing file stays as it was.
 *
 * `bytes` is the expected size, or zero if it is unknown. It is checked before anything is created.
 */
template <class R>
void save_hdf5(const std::filesystem::path &path, hdf5_options options, std::uintmax_t bytes, const auto &write)
{
    const unfinished_file file(path, options.overwrite);
    check_new_file(file.path(), bytes, options.overwrite);
    std::optional<hdf5_writer<R>> writer(std::in_place, file.path(), options);
    const auto save = [&] {
        write(*writer);
        writer->close();
        file.finish();
    };
    const auto remove_partial_file = [&] {
        /* The writer has to release the file before it can be removed. */
        writer.reset();
        file.remove();
    };
    astro::detail::cleanup_on_failure(save, remove_partial_file);
}

/**
 * Save a complete trajectory. With compression its size is unknown, so the writer checks the space
 * for one batch at a time.
 */
template <class R>
void write_file(const std::filesystem::path &path, const nbody::trajectory<R> &history, hdf5_options options)
{
    const auto bytes = options.compression ? 0 : recording_bytes(history);
    save_hdf5<R>(path, options, bytes, [&](auto &file) { file.write(history); });
}
} // namespace detail
} // namespace io

#include "hdf5_writer.tpp"
