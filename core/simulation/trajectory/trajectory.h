#pragma once

#include "core/simulation/views/access.h"
#include "core/simulation/views/physical_trajectory.h"

#include "chunk.h"
#include "core/ode/base/ode_state.h"
#include "core/particle/particle_id.h"
#include "core/simulation/recording/diagnostics.h"
#include "core/simulation/recording/metadata.h"

#include <cstddef>
#include <optional>
#include <span>
#include <utility>
#include <vector>

namespace astro::nbody
{
namespace detail
{
struct trajectory_access;
}

/** Own sampled states in frame-major order. All frames share one particle order. */
template <math::floating_point real = double> class trajectory
{
  public:
    using physical_view = physical_trajectory<trajectory>;

    [[nodiscard]] physical_view physical() const &
    {
        if (!has_physical_units())
        {
            throw std::invalid_argument("Physical access requires reference scales");
        }
        return physical_view{*this};
    }
    physical_view physical() const && = delete;

    [[nodiscard]] std::optional<physical_view> try_physical() const &
    {
        if (!has_physical_units())
        {
            return std::nullopt;
        }
        return physical();
    }
    auto try_physical() const && = delete;

    [[nodiscard]] auto analysis() const &
    {
        return astro::analysis::analysis_view<trajectory>{*this};
    }
    auto analysis() const && = delete;

    [[nodiscard]] bool has_physical_units() const noexcept
    {
        return metadata_ && metadata_->settings && metadata_->settings->references.has_value();
    }

    /** Restore numerical reference scales. Original display labels live in metadata. */
    [[nodiscard]] unit_system units() const
    {
        if (!has_physical_units())
        {
            throw std::invalid_argument("Missing trajectory reference scales");
        }
        return metadata_->settings->references->system();
    }

    [[nodiscard]] real mass(particle::particle_id id) const
    {
        return body(id).mass;
    }
    [[nodiscard]] real radius(particle::particle_id id) const
    {
        return body(id).radius;
    }
    [[nodiscard]] auto mu(particle::particle_id id) const
    {
        const auto m = mass(id);
        return math::grav::gravitational_parameter(static_cast<units::output_real<real>>(m),
                                                   metadata_->settings->gravity.G);
    }

    using coordinates_type = vec3_soa_view<real>;

    /** Borrow one frame without copying its coordinate arrays. */
    struct frame_type
    {
        real time;
        coordinates_type positions;
        std::optional<coordinates_type> velocities;
    };

    /** One particle at one recorded time. The velocity is empty when it was not recorded. */
    struct sample_type
    {
        vec3<real> position;
        std::optional<vec3<real>> velocity;
    };

    explicit trajectory(std::span<const particle::particle_id> ids, bool record_velocities = false);

    [[nodiscard]] std::size_t frame_count() const noexcept
    {
        return frame_count_;
    }
    [[nodiscard]] std::size_t particle_count() const noexcept
    {
        return ids_.size();
    }
    [[nodiscard]] bool has_velocities() const noexcept
    {
        return record_velocities_;
    }
    [[nodiscard]] std::span<const particle::particle_id> ids() const noexcept
    {
        return ids_;
    }

    /** Diagnostic times are accepted step endpoints, independent of frame times. */
    [[nodiscard]] const auto &diagnostics() const noexcept
    {
        return diagnostics_;
    }

    /** Manual storage can supply diagnostic settings without solver metadata. */
    [[nodiscard]] diagnostic_options diagnostic_settings() const noexcept
    {
        if (metadata_ && metadata_->settings)
        {
            return metadata_->settings->diagnostics;
        }
        return manual_diagnostics_;
    }

    void append_diagnostic(real time, real dt, run_counts counts, const diagnostic_options &options)
    {
        const bool first = diagnostics_.times.empty() && !metadata_;
        if (!first && diagnostic_settings() != options)
        {
            throw std::invalid_argument("Diagnostic settings changed");
        }
        diagnostics_.append(time, dt, counts, options);
        if (first)
        {
            manual_diagnostics_ = options;
        }
    }

    /** Manually appended trajectories may have no solver metadata. */
    [[nodiscard]] const auto &metadata() const noexcept
    {
        return metadata_;
    }
    void set_metadata(const run_metadata<real> &run)
    {
        metadata_ = run;
    }

    /** Supply the recorded particles in ids() order at strictly increasing times. */
    void append(real time, const ode::state<real> &state);

    [[nodiscard]] real time(std::size_t index) const
    {
        if (index >= frame_count_)
        {
            throw std::out_of_range("Unknown trajectory frame");
        }
        return chunks_[index / frames_per_chunk_].times[index % frames_per_chunk_];
    }

    [[nodiscard]] frame_type frame(std::size_t index) const;
    [[nodiscard]] vec3<real> position(std::size_t index, particle::particle_id id) const;
    [[nodiscard]] vec3<real> velocity(std::size_t index, particle::particle_id id) const;

    /**
     * Read one particle from one frame, in simulation units.
     *
     *   const auto [position, velocity] = history[frame, id];
     *
     * The ID is looked up once for both values. A missing velocity is returned empty, whereas
     * velocity() throws. The values are copies, so they stay valid after the trajectory is gone.
     *
     * @param index Recorded frame, from zero to frame_count() - 1.
     * @param id    Stable particle ID, not its column in ids().
     * @throws The same exceptions as position() for an unknown particle or frame.
     */
    [[nodiscard]] sample_type operator[](std::size_t index, particle::particle_id id) const;

    /** Lazy position samples up to the current frame count. Keep the trajectory alive. */
    [[nodiscard]] auto path(particle::particle_id id) const &;
    auto path(particle::particle_id) const && = delete;

  private:
    friend struct detail::trajectory_access;
    friend physical_view;

    const recorded_particle<real> &body(particle::particle_id id) const
    {
        const auto slot = slot_for(id);
        if (!metadata_ || !metadata_->settings)
        {
            throw std::invalid_argument("Missing recorded particle properties");
        }
        const auto &bodies = metadata_->settings->particles;
        if (slot >= bodies.size() || bodies[slot].id != id)
        {
            throw std::invalid_argument("Recorded particle order mismatch");
        }
        return bodies[slot];
    }
    using chunk_type = detail::chunk_type<real>;

    void append(chunk_type &&chunk);

    diagnostic_history<real> diagnostics_;
    diagnostic_options manual_diagnostics_{};
    std::optional<run_metadata<real>> metadata_;
    std::vector<chunk_type> chunks_;
    std::vector<particle::particle_id> ids_;
    std::vector<std::size_t> slots_by_id_;
    std::size_t frame_count_{};
    std::size_t frames_per_chunk_{};
    bool record_velocities_;

    [[nodiscard]] vec3<real> coordinate(std::size_t index, std::size_t slot, bool velocity) const
    {
        if (index >= frame_count_)
        {
            throw std::out_of_range("Unknown trajectory frame");
        }
        const auto &chunk = chunks_[index / frames_per_chunk_];
        const auto &field = velocity ? chunk.velocities : chunk.positions;
        return chunk.grid(field, particle_count()).at(index % frames_per_chunk_, slot);
    }

    [[nodiscard]] std::size_t slot_for(particle::particle_id id) const;
    void check_sample(real time, const ode::state<real> &state) const;
    [[nodiscard]] chunk_type &writable_chunk();
};

/** Internal access for storage and analysis without exposing the trajectory layout. */
struct detail::trajectory_access
{
    template <math::floating_point real>
    static std::size_t slot_for(const trajectory<real> &history, particle::particle_id id)
    {
        return history.slot_for(id);
    }

    template <math::floating_point real>
    static std::span<const detail::chunk_type<real>> chunks(const trajectory<real> &history)
    {
        return history.chunks_;
    }

    template <math::floating_point real>
    static void set_diagnostics(trajectory<real> &history, diagnostic_history<real> &&samples,
                                diagnostic_options options)
    {
        history.diagnostics_ = std::move(samples);
        if (!history.metadata_)
        {
            history.manual_diagnostics_ = options;
        }
    }

    template <math::floating_point real> static void append(trajectory<real> &history, chunk_type<real> &&chunk)
    {
        history.append(std::move(chunk));
    }
};
} // namespace astro::nbody

#include "trajectory.tpp"
