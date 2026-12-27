#pragma once

#include "hdf5_writer.h"

namespace io
{
template <astro::math::floating_point real> void hdf5_writer<real>::initialize(std::span<const id_type> ids,
                                                                               bool velocities)
{
    auto &out = active();
    auto [chunk, capacity, last, dirty] = out.frame_buffer();
    if (particle_count())
    {
        throw std::logic_error("Writer already initialized");
    }
    if (ids.empty())
    {
        throw std::invalid_argument("Empty particle selection");
    }
    astro::nbody::detail::build_slot_index(ids);
    ids_.assign(ids.begin(), ids.end());
    velocities_ = velocities;
    capacity = chunk_type::capacity(ids.size(), velocities);
    commit([&] { create_datasets(out); });
    dirty = true;
}

template <astro::math::floating_point real> void hdf5_writer<real>::create_datasets(output_state &out)
{
    auto [file, policy, datasets, capacity] = out.storage();
    auto &[times, positions, velocities] = datasets;
    file.createAttribute(schema::version_key, schema::version);
    std::vector<std::uint64_t> values;
    values.reserve(particle_count());
    std::ranges::transform(ids(), std::back_inserter(values), &id_type::value);
    file.createGroup(schema::particles);
    file.createDataSet(schema::ids, values);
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

template <astro::math::floating_point real> void hdf5_writer<real>::append(real time,
                                                                           const astro::ode::state<real> &state)
{
    auto &out = active();
    auto [chunk, capacity, last, dirty] = out.frame_buffer();
    if (!particle_count())
    {
        throw std::logic_error("Initialize the writer before appending");
    }
    if (!state.valid_size() || state.size() != particle_count())
    {
        throw std::invalid_argument("State dimensions differ from selection");
    }
    astro::nbody::detail::check_times<real>({&time, 1}, frame_count() ? &last : nullptr);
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

template <astro::math::floating_point real> void hdf5_writer<real>::drain(output_state &out)
{
    if (!out.chunk.times.empty())
    {
        write_batch(out.chunk);
        out.chunk.clear();
    }
}

template <astro::math::floating_point real>
void hdf5_writer<real>::prepare_diagnostics(output_state &out, const astro::nbody::diagnostic_options &options)
{
    auto [columns, pending, written, last_diagnostic, last_counts, recording, dirty] = out.diagnostic_buffer();
    if (columns)
    {
        if (detail::diagnostic_settings(*columns) != options)
        {
            throw std::invalid_argument("Diagnostic settings changed");
        }
        return;
    }
    if (recording)
    {
        throw std::invalid_argument("Diagnostics disabled for this recording");
    }
    astro::nbody::detail::check_diagnostic_options(options);
    create_diagnostics(out, options);
}

template <astro::math::floating_point real>
void hdf5_writer<real>::create_diagnostics(output_state &out, const astro::nbody::diagnostic_options &options)
{
    auto [file, policy, recording, statistics, columns, dirty] = out.checkpoint();
    commit([&] { columns = detail::create_diagnostics<real>(file, options, policy.compression); });
}

template <astro::math::floating_point real>
void hdf5_writer<real>::append_diagnostic(real time, real dt, astro::nbody::run_counts counts,
                                          const astro::nbody::diagnostic_options &options)
{
    auto &out = active();
    auto [columns, pending, written, last_diagnostic, last_counts, recording, dirty] = out.diagnostic_buffer();
    if (!particle_count())
    {
        throw std::logic_error("Initialize the writer before appending");
    }
    if (columns || recording)
    {
        prepare_diagnostics(out, options);
    }
    if (pending.times.empty() && last_diagnostic)
    {
        astro::nbody::detail::check_times<real>({&time, 1}, &*last_diagnostic);
        astro::nbody::detail::check_diagnostic_counts(counts, last_counts, options);
    }
    if (!pending.times.capacity())
    {
        pending.reserve(detail::diagnostic_capacity, options);
    }
    pending.append(time, dt, counts, options);
    if (!columns)
    {
        create_diagnostics(out, options);
    }
    dirty = true;
    if (pending.times.size() == detail::diagnostic_capacity)
    {
        drain_diagnostics(out);
    }
}

template <astro::math::floating_point real> void hdf5_writer<real>::write_batch(
    const astro::nbody::diagnostic_history<real> &samples)
{
    auto &out = active();
    auto [columns, pending, written, last_diagnostic, last_counts, recording, dirty] = out.diagnostic_buffer();
    commit([&] { detail::write_diagnostics(*columns, written, samples); });
    written += samples.times.size();
    last_diagnostic = samples.times.back();
    last_counts = samples.last_counts();
}

template <astro::math::floating_point real> void hdf5_writer<real>::drain_diagnostics(output_state &out)
{
    if (out.pending.times.empty())
    {
        return;
    }
    write_batch(out.pending);
    out.pending.clear();
}

/** Write coordinates first. Never retry partial HDF5 writes. */
template <astro::math::floating_point real> void hdf5_writer<real>::write_batch(const chunk_type &chunk)
{
    auto &out = active();
    auto &[time_column, position_columns, velocity_columns] = out.datasets;
    commit([&] {
        const auto &[times, positions, velocities] = chunk;
        const auto rows = times.size();
        const auto start = frame_count() - rows;
        auto write = [&](detail::axis_datasets &axes, const auto &data) {
            const auto &[x, y, z] = data;
            const real *buffers[] = {x.data(), y.data(), z.data()};
            for (std::size_t i = 0; i < axes.size(); ++i)
            {
                axes[i].resize({frame_count(), particle_count()});
                axes[i].select({start, 0}, {rows, particle_count()}).write_raw(buffers[i]);
            }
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

template <astro::math::floating_point real> void hdf5_writer<real>::write(const astro::nbody::trajectory<real> &history)
{
    const auto &samples = history.diagnostics();
    const auto options = history.diagnostic_settings();
    astro::nbody::detail::check_diagnostic_columns(samples, options);
    astro::nbody::detail::check_diagnostic_history<real>(samples);
    const auto &metadata = history.metadata();
    if (metadata)
    {
        astro::nbody::detail::check_run(*metadata, history.frame_count(), history.has_velocities());
        astro::nbody::detail::check_diagnostic_count(*metadata, samples.times.size());
    }
    initialize(history.ids(), history.has_velocities());
    auto [policy, last] = output_->write_settings();
    if (options.save_every || !samples.times.empty())
    {
        prepare_diagnostics(*output_, options);
    }
    if (!samples.times.empty())
    {
        write_batch(samples);
    }
    for (const auto &chunk : astro::nbody::detail::trajectory_access::chunks(history))
    {
        frames_ += chunk.times.size();
        last = chunk.times.back();
        write_batch(chunk);
    }
    if (metadata)
    {
        set_metadata(*metadata);
    }
    else if (policy.flush_on_record)
    {
        flush();
    }
}

template <astro::math::floating_point real> void hdf5_writer<real>::set_metadata(const run_type &run)
{
    auto &out = active();
    auto [file, policy, recording, statistics, columns, dirty] = out.checkpoint();
    astro::nbody::detail::check_run(run, frame_count(), has_velocities());
    astro::nbody::detail::check_diagnostic_count(run, out.diagnostic_count());
    const auto &settings = *run.settings;
    const auto &[name, method, dt, adaptive, config, labels, refs, size, bodies, every, interval, schedule, velocities,
                 initial, final, diagnostics] = settings;
    if (recording && recording->settings != run.settings)
    {
        throw std::invalid_argument("Recording settings changed");
    }
    if (!recording)
    {
        astro::nbody::detail::check_settings(settings);
        const auto id = &astro::nbody::recorded_particle<real>::id;
        if (ids().empty() || !std::ranges::equal(bodies, ids(), {}, id))
        {
            throw std::invalid_argument("Mismatched particle order");
        }
    }

    /* Preserve enabled columns even before the first diagnostic sample. */
    if (diagnostics.save_every || columns)
    {
        prepare_diagnostics(out, diagnostics);
    }

    /* Only the latest cumulative counters are needed at the next checkpoint. */
    recording = run;
    dirty = true;
    if (policy.flush_on_record)
    {
        flush();
    }
}

template <astro::math::floating_point real> void hdf5_writer<real>::flush()
{
    auto &out = active();
    auto [file, policy, recording, statistics, columns, dirty] = out.checkpoint();
    if (!dirty)
    {
        return;
    }
    if (recording)
    {
        astro::nbody::detail::check_run(*recording, frames_, velocities_);
        astro::nbody::detail::check_diagnostic_count(*recording, out.diagnostic_count());
    }

    drain(out);
    drain_diagnostics(out);
    commit([&] {
        if (recording)
        {
            if (!statistics)
            {
                detail::write_settings(file, *recording->settings);
                statistics = file.createGroup(schema::statistics);
            }
            detail::statistics(detail::write_fields{*statistics}, *recording);
        }
        file.flush();
    });
    dirty = false;
}
} // namespace io
