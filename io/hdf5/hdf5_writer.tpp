#pragma once

#include "core/settings.h"
#include "hdf5_writer.h"
#include "io/namespaces.h"
#include "math/throw_if.h"

#include <cstdint>
#include <ranges>
#include <vector>

namespace io
{
template <math::floating_point real> void hdf5_writer<real>::initialize(std::span<const id_type> ids, bool velocities)
{
    auto &out = active();
    auto [chunk, capacity, last, dirty] = out.frame_buffer();
    astro::throw_if<std::logic_error>(particle_count(), "Writer already initialized");
    astro::throw_if(ids.empty(), "Empty particle selection");
    nbody::detail::build_slot_index(ids);
    ids_.assign_range(ids);
    velocities_ = velocities;
    capacity = chunk_type::capacity(ids.size(), velocities);
    commit(ids.size() * sizeof(std::uint64_t), [&] { create_datasets(out); });
    dirty = true;
}

template <math::floating_point real> void hdf5_writer<real>::create_datasets(output_state &out)
{
    auto [file, policy, datasets, capacity] = out.storage();
    auto &[times, positions, velocities] = datasets;
    file.createAttribute(schema::version_key, schema::version);
    file.createGroup(schema::particles);
    /* Files always store 64-bit IDs, whatever the width of std::size_t. */
    file.createDataSet(schema::ids, ids() | std::views::transform(&id_type::value) |
                                        std::ranges::to<std::vector<std::uint64_t>>());
    const auto compression = policy.compression;
    times = detail::create_series<real>(file, schema::time, {capacity}, compression);
    auto axis = [&](const std::string &name) {
        return detail::create_series<real>(file, name, {capacity, particle_count()}, compression);
    };
    positions = detail::axes(schema::positions, axis);
    if (has_velocities())
    {
        velocities = detail::axes(schema::velocities, axis);
    }
}

template <math::floating_point real> void hdf5_writer<real>::append(real time, const ode::state<real> &state)
{
    auto &out = active();
    auto [chunk, capacity, last, dirty] = out.frame_buffer();
    astro::throw_if<std::logic_error>(!particle_count(), "Initialize the writer before appending");
    astro::throw_if(!state.valid_size() || state.size() != particle_count(), "State dimensions differ from selection");
    nbody::detail::check_times<real>({&time, 1}, frame_count() ? &last : nullptr);
    if (!chunk.times.capacity())
    {
        chunk.reserve(capacity, particle_count(), has_velocities());
    }
    chunk.append(time, state, has_velocities());
    ++frames_;
    dirty = true;
    last = time;
    if (chunk.times.size() == capacity)
    {
        drain(out);
    }
}

template <math::floating_point real> void hdf5_writer<real>::drain(output_state &out)
{
    if (!out.chunk.times.empty())
    {
        write_batch(out.chunk);
        out.chunk.clear();
    }
}

template <math::floating_point real>
void hdf5_writer<real>::prepare_diagnostics(output_state &out, const nbody::diagnostic_options &options)
{
    auto [columns, pending, written, last_diagnostic, last_counts, recording, dirty] = out.diagnostic_buffer();
    if (columns)
    {
        astro::throw_if(detail::diagnostic_settings(*columns) != options, "Diagnostic settings changed");
        return;
    }
    astro::throw_if(recording.has_value(), "Diagnostics disabled for this recording");
    nbody::detail::check_diagnostic_options(options);
    create_diagnostics(out, options);
}

template <math::floating_point real>
void hdf5_writer<real>::create_diagnostics(output_state &out, const nbody::diagnostic_options &options)
{
    auto [file, policy, recording, statistics, columns, dirty] = out.checkpoint();
    commit(0, [&] { columns = detail::create_diagnostics<real>(file, options, policy.compression); });
}

template <math::floating_point real>
void hdf5_writer<real>::append_diagnostic(real time, real dt, nbody::run_counts counts,
                                          const nbody::diagnostic_options &options)
{
    auto &out = active();
    auto [columns, pending, written, last_diagnostic, last_counts, recording, dirty] = out.diagnostic_buffer();
    astro::throw_if<std::logic_error>(!particle_count(), "Initialize the writer before appending");
    if (columns || recording)
    {
        prepare_diagnostics(out, options);
    }
    if (pending.times.empty() && last_diagnostic)
    {
        nbody::detail::check_times<real>({&time, 1}, &*last_diagnostic);
        nbody::detail::check_diagnostic_counts(counts, last_counts, options);
    }
    if (!pending.times.capacity())
    {
        pending.reserve(astro::settings::max_batch_rows, options);
    }
    pending.append(time, dt, counts, options);
    if (!columns)
    {
        create_diagnostics(out, options);
    }
    dirty = true;
    if (pending.times.size() == astro::settings::max_batch_rows)
    {
        drain_diagnostics(out);
    }
}

template <math::floating_point real> void hdf5_writer<real>::write_batch(
    const nbody::diagnostic_history<real> &samples)
{
    auto &out = active();
    auto [columns, pending, written, last_diagnostic, last_counts, recording, dirty] = out.diagnostic_buffer();
    const auto count = written + samples.times.size();
    const auto bytes = detail::chunked_bytes(written, count, astro::settings::max_batch_rows,
                                             detail::diagnostic_bytes<real>(detail::diagnostic_settings(*columns)));
    commit(bytes, [&] { detail::write_diagnostics(*columns, written, samples); });
    written = count;
    last_diagnostic = samples.times.back();
    last_counts = samples.last_counts();
}

template <math::floating_point real> void hdf5_writer<real>::drain_diagnostics(output_state &out)
{
    if (out.pending.times.empty())
    {
        return;
    }
    write_batch(out.pending);
    out.pending.clear();
}

/** Write coordinates first. Never retry partial HDF5 writes. */
template <math::floating_point real> void hdf5_writer<real>::write_batch(const chunk_type &chunk)
{
    auto &out = active();
    auto &[time_column, position_columns, velocity_columns] = out.datasets;
    const auto &[times, positions, velocities] = chunk;
    const auto rows = times.size();
    const auto start = frame_count() - rows;
    const auto bytes = detail::chunked_bytes(start, frame_count(), out.capacity,
                                             chunk_type::frame_bytes(particle_count(), has_velocities()));
    commit(bytes, [&] {
        auto write = [&](detail::axis_datasets &axes, const auto &data) {
            detail::for_each_axis(axes, data, [&](HighFive::DataSet &axis, const auto &component) {
                axis.resize({frame_count(), particle_count()});
                axis.select({start, 0}, {rows, particle_count()}).write_raw(component.data());
            });
        };
        write(position_columns, positions);
        if (has_velocities())
        {
            write(*velocity_columns, velocities);
        }
        time_column.resize({frame_count()});
        time_column.select({start}, {rows}).write_raw(times.data());
    });
}

/** Create the columns even without samples, so that the reader sees the same settings. */
template <math::floating_point real>
void hdf5_writer<real>::write_diagnostics(const nbody::trajectory<real> &history)
{
    const auto &samples = history.diagnostics();
    const auto options = history.diagnostic_settings();
    const bool has_samples = !samples.times.empty();
    if (options.save_every || has_samples)
    {
        prepare_diagnostics(*output_, options);
    }
    if (has_samples)
    {
        write_batch(samples);
    }
}

/** Write the chunks as they are stored in memory, without copying them again. */
template <math::floating_point real> void hdf5_writer<real>::write_frames(const nbody::trajectory<real> &history)
{
    for (const auto &chunk : nbody::detail::trajectory_access::chunks(history))
    {
        frames_ += chunk.times.size();
        output_->last = chunk.times.back();
        write_batch(chunk);
    }
}

/** Check the whole trajectory first, so that invalid data never reaches the file. */
template <math::floating_point real> void hdf5_writer<real>::write(const nbody::trajectory<real> &history)
{
    const auto &samples = history.diagnostics();
    nbody::detail::check_diagnostic_columns(samples, history.diagnostic_settings());
    nbody::detail::check_diagnostic_history<real>(samples);
    const auto &metadata = history.metadata();
    if (metadata)
    {
        nbody::detail::check_recorded_run(*metadata, history.frame_count(), history.has_velocities(),
                                          samples.times.size());
    }

    initialize(history.ids(), history.has_velocities());
    write_diagnostics(history);
    write_frames(history);
    if (metadata)
    {
        set_metadata(*metadata);
    }
    else if (output_->options.flush_on_record)
    {
        flush();
    }
}

/** The first summary must describe the particles that this file was created for. */
template <math::floating_point real>
void hdf5_writer<real>::check_new_settings(const nbody::run_settings<real> &settings) const
{
    nbody::detail::check_settings(settings);
    const auto id = &nbody::recorded_particle<real>::id;
    const bool same_particles = std::ranges::equal(settings.particles, ids(), {}, id);
    astro::throw_if(ids().empty() || !same_particles, "Mismatched particle order");
}

template <math::floating_point real> void hdf5_writer<real>::set_metadata(const run_type &run)
{
    auto &out = active();
    auto [file, policy, recording, statistics, columns, dirty] = out.checkpoint();
    nbody::detail::check_recorded_run(run, frame_count(), has_velocities(), out.diagnostic_count());
    const auto &settings = *run.settings;
    astro::throw_if(recording && recording->settings != run.settings, "Recording settings changed");
    if (!recording)
    {
        check_new_settings(settings);
    }

    /* Preserve enabled columns even before the first diagnostic sample. */
    if (settings.diagnostics.save_every || columns)
    {
        prepare_diagnostics(out, settings.diagnostics);
    }

    /* Only the latest cumulative counters are needed at the next checkpoint. */
    recording = run;
    dirty = true;
    if (policy.flush_on_record)
    {
        flush();
    }
}

/** Save the settings once and update the counters at every checkpoint. */
template <math::floating_point real> void hdf5_writer<real>::write_run(output_state &out)
{
    auto [file, policy, recording, statistics, columns, dirty] = out.checkpoint();
    if (!recording)
    {
        return;
    }
    if (!statistics)
    {
        detail::write_settings(file, *recording->settings);
        statistics = file.createGroup(schema::statistics);
    }
    detail::statistics(detail::write_fields{*statistics}, *recording);
}

template <math::floating_point real> void hdf5_writer<real>::flush()
{
    auto &out = active();
    auto [file, policy, recording, statistics, columns, dirty] = out.checkpoint();
    if (!dirty)
    {
        return;
    }
    if (recording)
    {
        nbody::detail::check_recorded_run(*recording, frame_count(), has_velocities(), out.diagnostic_count());
    }

    drain(out);
    drain_diagnostics(out);
    const bool new_settings = recording && !statistics;
    commit(new_settings ? detail::settings_bytes(*recording->settings) : 0, [&] {
        write_run(out);
        out.file.flush();
    });
    dirty = false;
}
} // namespace io
