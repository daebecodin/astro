/** @file */
#pragma once

#include "core/cleanup.h"
#include "core/ode/base/ode_state.h"
#include "core/physics/orbit/physical_elements.h"
#include "particle_id.h"
#include "particle_input.h"
#include "particle_validation.h"
#include "math/throw_if.h"
#include "units/system/unit_system.h"

#include <cstddef>
#include <limits>
#include <optional>
#include <span>
#include <string>
#include <utility>
#include <vector>

namespace astro::particle
{
/**
 * A batch owns its initial conditions. IDs are local and stable across slot changes.
 * Reacquire views and slot indices after modifying the batch.
 */
template <math::floating_point real = double> class particle_batch
{
  public:
    particle_batch() = default;

    /** Raw inputs use batch units. Tagged inputs convert on insertion. Omitted units imply SI. */
    explicit particle_batch(astro::unit_system units) : units_(units)
    {
    }

    particle_batch(astro::unit_system scales, const body_properties &primary) : particle_batch(scales)
    {
        set_primary(primary);
    }

    [[nodiscard]] auto units() const noexcept
    {
        return units_;
    }
    [[nodiscard]] unit_system resolved_units() const noexcept
    {
        return units_.value_or(astro::units::si);
    }

    /**
     * Append with a fresh ID that this batch never reuses. Failure preserves particles and
     * IDs, but an allocation attempt can invalidate borrowed views.
     */
    particle_id add(const particle<real> &particle);

    /** Numerical vectors use batch units. Physical coordinates are converted independently. */
    template <typename P, typename V>
        requires cartesian_pair<P, V>
    particle_id add(const body_properties &body, const P &position, const V &velocity);

    template <typename P, typename V>
        requires cartesian_pair<P, V>
    particle_id set_primary(const body_properties &body, const P &position, const V &velocity);

    // Deduction keeps existing braced numerical particle initializers unambiguous.
    template <std::same_as<cartesian_body> Input> particle_id add(const Input &input);

    template <std::same_as<cartesian_body> Input> particle_id set_primary(const Input &input);

    /** Select an existing particle or insert a new primary once. */
    particle_id set_primary(particle_id id);
    particle_id set_primary(const body_properties &body);

    template <std::same_as<particle<real>> body_type> particle_id set_primary(const body_type &body);

    [[nodiscard]] auto primary() const noexcept
    {
        return primary_;
    }

    template <typename Axis = length_input>
    particle_id add(const body_properties &body, const math::orbit::orbital_elements<real, Axis> &orbit);

    template <typename Axis = length_input>
    particle_id add(particle_id primary, const body_properties &body,
                    const math::orbit::orbital_elements<real, Axis> &orbit);

    /** Place a recovered conic with the destination pair's combined gravity. */
    template <math::floating_point R>
    particle_id add(const body_properties &body, const physical_orbital_elements<R> &orbit);

    template <math::floating_point R>
    particle_id add(particle_id primary, const body_properties &body, const physical_orbital_elements<R> &orbit);

    /** The relative orbit describes the second body as seen from the first. */
    template <typename Axis = length_input>
    std::pair<particle_id, particle_id> add_binary(const body_properties &first, const body_properties &second,
                                                   const math::orbit::orbital_elements<real, Axis> &orbit);

    /** Insert in input order. A failure preserves all existing bodies and IDs. */
    std::vector<particle_id> add(std::span<const particle<real>> bodies);
    std::vector<particle_id> add(std::span<const cartesian_body> bodies);
    std::vector<particle_id> add(std::span<const orbital_body<real>> bodies);
    std::vector<particle_id> add(particle_id primary, std::span<const orbital_body<real>> bodies);
    std::vector<particle_id> add(particle_id primary, std::span<const body_properties> bodies,
                                 std::span<const math::orbit::orbital_input<real>> orbits);

    /**
     * Copy the subsystem into this batch with its barycenter on the supplied orbit.
     * The hierarchy exists only during initialization. All particles then participate
     * in the same N-body gravity calculation. Physical systems convert automatically.
     * Pure numerical systems must match.
     */
    template <typename Axis = length_input>
    std::vector<particle_id> add(const particle_batch &subsystem,
                                 const math::orbit::orbital_elements<real, Axis> &orbit);

    template <typename Axis = length_input>
    std::vector<particle_id> add(particle_id primary, const particle_batch &subsystem,
                                 const math::orbit::orbital_elements<real, Axis> &orbit);

    void shift_to_barycentric_frame();

    /**
     * Return the former slot or nullopt. Later slots shift down in order and IDs stay
     * stable.
     */
    std::optional<std::size_t> erase(particle_id id);

    /** Reserve space for n active particles without changing the size. */
    void reserve(std::size_t n);

    /**
     * Restore a saved batch with its original IDs, including the gaps left by erased bodies.
     *
     * `body_at(i)` returns the particle that belongs to `ids[i]`. The IDs can come in any order,
     * because a recording keeps the order in which its particles were selected. The restored batch
     * always stores them by increasing ID, like the batch they were first added to.
     */
    static particle_batch restore(astro::unit_system units, std::span<const particle_id> ids, auto body_at);

    /** Unknown or erased IDs throw std::out_of_range. */
    [[nodiscard]] std::size_t slot_for(particle_id id) const;

    /** Borrow the active IDs in storage order. */
    [[nodiscard]] std::span<const particle_id> ids() const noexcept
    {
        return ids_;
    }

    /** Borrow the names in storage order. */
    [[nodiscard]] std::span<const std::string> names() const noexcept
    {
        return names_;
    }

    /** Borrow the masses in storage order, including zero-mass tracers. */
    [[nodiscard]] std::span<const real> masses() const noexcept
    {
        return masses_;
    }

    /** Borrow the physical radii in storage order. */
    [[nodiscard]] std::span<const real> radii() const noexcept
    {
        return radii_;
    }

    /** Borrow the initial positions and velocities in storage order. */
    [[nodiscard]] const ode::state<real> &initial_state() const noexcept
    {
        return initial_state_;
    }

    /** Return the number of active particles. */
    [[nodiscard]] std::size_t size() const noexcept
    {
        return ids_.size();
    }

  private:
    std::optional<astro::unit_system> units_;
    std::optional<particle_id> primary_;
    particle<real> resolve(const body_properties &body) const;
    particle<real> resolve(const cartesian_body &input) const;

    template <typename P, typename V>
        requires cartesian_pair<P, V>
    particle<real> resolve(const body_properties &body, const P &position, const V &velocity) const;

    /** Return the primary that orbits are measured from. Orbits without one have no origin. */
    [[nodiscard]] particle_id required_primary() const
    {
        throw_if(!primary_, "Orbital initialization requires a primary");
        return *primary_;
    }
    template <typename Orbit> auto orbital_state(particle_id primary, real mass, const Orbit &orbit) const;

    template <typename Orbit>
    particle_id add_orbit(particle_id primary, const body_properties &body, const Orbit &orbit);

    /* Insertion and rollback keep every particle field at the same length. */
    auto insert_group(auto insert);
    std::vector<particle_id> add_many(std::size_t count, auto insert);
    void append(particle_id id, const particle<real> &body);
    void truncate(std::size_t slot);
    void erase_fields(std::size_t slot);

    /** Return the active slot, or std::nullopt for an unknown or erased ID. */
    [[nodiscard]] std::optional<std::size_t> find_slot(particle_id id) const noexcept;

    /**
     * Active IDs indexed by storage slot, always in increasing order. New particles get the next
     * higher ID and erasing one keeps the order, so a binary search finds the slot of an ID.
     */
    std::vector<particle_id> ids_;
    std::vector<std::string> names_;
    std::vector<real> masses_;
    std::vector<real> radii_;
    ode::state<real> initial_state_;

    /** The next ID to issue. It only grows, so the ID of an erased particle is never used again. */
    std::size_t next_id_{};

    /** Every ID is below this limit, which leaves room for the next one. */
    static constexpr std::size_t id_limit = std::numeric_limits<std::size_t>::max();
};

/** Return true when the batch has no active particles. */
template <math::floating_point real> [[nodiscard]] bool is_empty(const particle_batch<real> &batch) noexcept;

/** Copy the initial particle. Unknown or erased IDs throw std::out_of_range. */
template <math::floating_point real>
[[nodiscard]] particle<real> get_particle(const particle_batch<real> &batch, particle_id id);
} // namespace astro::particle

#include "core/particle/initialization/cartesian_initialization.tpp"
#include "core/particle/initialization/collection_initialization.tpp"
#include "core/particle/initialization/orbital_initialization.tpp"
#include "core/particle/initialization/subsystem_initialization.tpp"
#include "particle_batch.tpp"
