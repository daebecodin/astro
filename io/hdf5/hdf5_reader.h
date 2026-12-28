#pragma once

#include "hdf5_file.h"
#include "hdf5_reader.tpp"
#include "io/namespaces.h"
#include "math/throw_if.h"
#include <filesystem>
#include <optional>

namespace io
{
/** Read on one I/O thread. Frames and paths own their storage. */
template <math::floating_point real = double> class hdf5_reader
{
    using id_type = particle::particle_id;
    using history_type = nbody::trajectory<real>;
    using axis_datasets = detail::axis_datasets;
    HighFive::File file_;
    std::vector<id_type> ids_ = detail::read_ids(file_);
    std::vector<std::size_t> slots_ = nbody::detail::build_slot_index(ids_);
    detail::datasets_type datasets_;
    std::size_t frames_{};
    std::optional<detail::diagnostic_datasets> diagnostics_;
    std::size_t diagnostic_count_{};
    std::optional<nbody::run_metadata<real>> metadata_;

    static void check_range(std::size_t offset, std::size_t count, std::size_t size)
    {
        astro::throw_if<std::out_of_range>(offset > size || count > size - offset, "Requested range exceeds recording");
    }

    auto slot(id_type id) const
    {
        return nbody::detail::particle_slot(ids_, slots_, id);
    }

    astro::vec3<real> point(const axis_datasets &axes, std::size_t index, id_type id) const
    {
        check_range(index, 1, frames_);
        const auto column = slot(id);
        astro::vec3<real> value;
        detail::for_each_axis(axes, value, [&](const HighFive::DataSet &axis, real &component) {
            axis.select({index, column}, {1, 1}).read_raw(&component);
        });
        return value;
    }

    /** A complete row range fits the shared chunk budget. */
    auto batch(std::size_t offset, std::size_t rows) const
    {
        const auto &[time_column, position_columns, velocity_columns] = datasets_;
        nbody::detail::chunk_type<real> chunk;
        auto &[times, positions, velocities] = chunk;
        times = time_column.select({offset}, {rows}).template read<std::vector<real>>();
        positions = detail::coordinates<real>(position_columns, offset, rows, particle_count());
        if (velocity_columns)
        {
            velocities = detail::coordinates<real>(*velocity_columns, offset, rows, particle_count());
        }
        return chunk;
    }

    /** Open the frame columns. All axes must have the shape and number type that the times imply. */
    void open_trajectory()
    {
        auto &[time_column, position_columns, velocity_columns] = datasets_;
        time_column = file_.getDataSet(schema::time);
        frames_ = detail::vector_length(time_column);
        const auto type = time_column.getDataType();
        astro::throw_if(type.getClass() != HighFive::DataTypeClass::Float || type.getSize() > sizeof(real),
                        "Incompatible trajectory precision");
        const std::vector shape{frames_, ids_.size()};
        const auto open = [&](const std::string &name) {
            auto data = file_.getDataSet(name);
            astro::throw_if(data.getDimensions() != shape || data.getDataType() != type,
                            "Inconsistent trajectory axis dimensions or type");
            return data;
        };
        position_columns = detail::axes(schema::positions, open);
        if (file_.exist(schema::velocity))
        {
            velocity_columns = detail::axes(schema::velocities, open);
        }
    }

    /** Diagnostics are optional and have their own time axis. */
    void open_diagnostics()
    {
        diagnostics_ = detail::open_diagnostics(file_, datasets_.times.getDataType());
        if (diagnostics_)
        {
            diagnostic_count_ = detail::vector_length(diagnostics_->times);
        }
    }

    /** Read the run summary, if there is one, and compare it with the recorded data. */
    void open_metadata()
    {
        metadata_ = detail::read_metadata<real>(file_, ids_, diagnostic_settings());
        if (metadata_)
        {
            nbody::detail::check_recorded_run(*metadata_, frames_, has_velocities(), diagnostic_count_);
        }
    }

  public:
    struct frame_type
    {
        real time;
        astro::vec3_soa<real> positions;
        std::optional<astro::vec3_soa<real>> velocities;
    };
    struct path_type
    {
        std::vector<real> times;
        astro::vec3_soa<real> positions;
    };

    /** Open a recording and check its layout. Frames and diagnostics are read on request. */
    explicit hdf5_reader(const std::filesystem::path &path) : file_(detail::open_recording(path))
    {
        open_trajectory();
        open_diagnostics();
        open_metadata();
    }

    [[nodiscard]] std::size_t frame_count() const noexcept
    {
        return frames_;
    }

    /** Bytes of one stored number. A double reader also opens files that were saved as float. */
    [[nodiscard]] std::size_t number_size() const
    {
        return datasets_.times.getDataType().getSize();
    }
    [[nodiscard]] std::size_t particle_count() const noexcept
    {
        return ids_.size();
    }
    [[nodiscard]] bool has_velocities() const noexcept
    {
        return datasets_.velocities.has_value();
    }
    [[nodiscard]] std::span<const id_type> ids() const noexcept
    {
        return ids_;
    }
    [[nodiscard]] const auto &metadata() const noexcept
    {
        return metadata_;
    }

    [[nodiscard]] bool has_diagnostics() const noexcept
    {
        return diagnostics_.has_value();
    }
    [[nodiscard]] std::size_t diagnostic_count() const noexcept
    {
        return diagnostic_count_;
    }
    [[nodiscard]] nbody::diagnostic_options diagnostic_settings() const noexcept
    {
        if (diagnostics_)
        {
            return detail::diagnostic_settings(*diagnostics_);
        }
        return {};
    }

    [[nodiscard]] nbody::diagnostic_history<real> diagnostics() const
    {
        return diagnostics(0, diagnostic_count_);
    }

    /* Diagnostic indices count accepted-step samples independently of frames. */
    [[nodiscard]] nbody::diagnostic_history<real> diagnostics(std::size_t offset, std::size_t count) const
    {
        check_range(offset, count, diagnostic_count_);
        if (!count)
        {
            return {};
        }
        return detail::read_diagnostics<real>(*diagnostics_, offset, count);
    }

    /** Only full reads inherit run statistics and diagnostic samples. */
    [[nodiscard]] history_type read() const
    {
        auto history = read(0, frames_);
        if (metadata_)
        {
            history.set_metadata(*metadata_);
        }
        if (diagnostics_)
        {
            nbody::detail::trajectory_access::set_diagnostics(history, diagnostics(), diagnostic_settings());
        }
        return history;
    }

    [[nodiscard]] history_type read(std::size_t offset, std::size_t count) const
    {
        check_range(offset, count, frames_);
        history_type history(ids_, has_velocities());
        auto capacity = nbody::detail::chunk_type<real>::capacity(ids_.size(), has_velocities());
        while (count)
        {
            const auto rows = std::min(count, capacity);
            nbody::detail::trajectory_access::append(history, batch(offset, rows));
            offset += rows;
            count -= rows;
        }
        return history;
    }

    [[nodiscard]] frame_type frame(std::size_t index) const
    {
        const auto &[time_column, position_columns, velocity_columns] = datasets_;
        check_range(index, 1, frames_);
        frame_type result{};
        auto &[time, positions, velocities] = result;
        time_column.select({index}, {1}).read_raw(&time);
        nbody::detail::check_times<real>({&time, 1});
        positions = detail::coordinates<real>(position_columns, index, 1, ids_.size());
        /* Position-only files have no velocity datasets, so the frame has no velocities either. */
        velocities = velocity_columns.transform(
            [&](const auto &columns) { return detail::coordinates<real>(columns, index, 1, ids_.size()); });
        return result;
    }

    [[nodiscard]] astro::vec3<real> position(std::size_t index, id_type id) const
    {
        return point(datasets_.positions, index, id);
    }
    [[nodiscard]] astro::vec3<real> velocity(std::size_t index, id_type id) const
    {
        nbody::detail::check_velocities(has_velocities());
        return point(*datasets_.velocities, index, id);
    }

    [[nodiscard]] path_type path(id_type id) const
    {
        return path(id, 0, frames_);
    }
    [[nodiscard]] path_type path(id_type id, std::size_t offset, std::size_t count) const
    {
        check_range(offset, count, frames_);
        const auto column = slot(id);
        if (!count)
        {
            return {};
        }
        auto times = datasets_.times.select({offset}, {count}).template read<std::vector<real>>();
        nbody::detail::check_times<real>(times);
        return {std::move(times), detail::coordinates<real>(datasets_.positions, offset, count, 1, column)};
    }
};

namespace detail
{
/** Return the run summary of a file whose frames can restore a full state, or throw with `message`. */
template <class R> const nbody::run_metadata<R> &complete_run(const hdf5_reader<R> &file, const char *message)
{
    const auto &metadata = file.metadata();
    astro::throw_if(!metadata || !file.frame_count() || !file.has_velocities(), message);
    return *metadata;
}
} // namespace detail
} // namespace io
