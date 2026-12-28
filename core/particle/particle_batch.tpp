/** @file */
#pragma once

#include "particle_batch.h"
#include "math/throw_if.h"

#include <algorithm>
#include <ranges>
#include <stdexcept>

namespace astro::particle
{
/** Append to the same slot in every field. The ID must be higher than all stored ones. */
template <math::floating_point real> void particle_batch<real>::append(particle_id id, const particle<real> &body)
{
    const auto &[name, mass, radius, position, velocity] = body;
    auto &[pos, vel] = initial_state_;
    ids_.push_back(id);
    names_.push_back(name);
    masses_.push_back(mass);
    radii_.push_back(radius);
    pos.push_back(position);
    vel.push_back(velocity);
}

/** Restore the old length of every field, including those already extended by append(). */
template <math::floating_point real> void particle_batch<real>::truncate(std::size_t slot)
{
    ids_.resize(slot);
    names_.resize(slot);
    masses_.resize(slot);
    radii_.resize(slot);
    initial_state_.resize(slot);
}

/** Erase the same slot from all ten arrays so each surviving row still describes one particle. */
template <math::floating_point real> void particle_batch<real>::erase_fields(std::size_t slot)
{
    auto &[pos, vel] = initial_state_;
    auto &[x, y, z] = pos;
    auto &[vx, vy, vz] = vel;

    const auto erase_at = [slot](auto &...fields) { (fields.erase(fields.begin() + slot), ...); };
    erase_at(ids_, names_, masses_, radii_, x, y, z, vx, vy, vz);
}

template <math::floating_point real> void particle_batch<real>::reserve(std::size_t n)
{
    ids_.reserve(n);
    names_.reserve(n);
    masses_.reserve(n);
    radii_.reserve(n);
    initial_state_.reserve(n);
}

/** Issue the ID only once the particle is stored. A failure leaves the batch as it was. */
template <math::floating_point real> particle_id particle_batch<real>::add(const particle<real> &body)
{
    throw_if(!valid_particle(body), "Invalid particle properties");
    throw_if<std::length_error>(next_id_ == id_limit, "Particle ID capacity exceeded");

    const particle_id id{next_id_};
    /* Every field grows separately, so a failed allocation can leave some of them one longer. */
    astro::detail::cleanup_on_failure([&] { append(id, body); }, [&, count = size()] { truncate(count); });
    ++next_id_;
    return id;
}

/** Visit the bodies by increasing ID, which also brings duplicate IDs next to each other. */
template <math::floating_point real>
particle_batch<real> particle_batch<real>::restore(astro::unit_system units, std::span<const particle_id> ids,
                                                   auto body_at)
{
    auto order = std::views::iota(0uz, ids.size()) | std::ranges::to<std::vector>();
    std::ranges::sort(order, {}, [ids](std::size_t i) { return ids[i]; });

    particle_batch result(units);
    result.reserve(ids.size());
    for (const auto i : order)
    {
        const auto id = ids[i];
        throw_if<std::length_error>(id.value == id_limit, "Particle ID is too large");
        throw_if(!result.ids_.empty() && result.ids_.back() == id, "Duplicate particle ID");
        const auto body = body_at(i);
        throw_if(!valid_particle(body), "Invalid saved particle");
        result.append(id, body);
        result.next_id_ = id.value + 1;
    }
    return result;
}

/** Search the sorted IDs. An erased ID, or one that was never issued, has no slot. */
template <math::floating_point real>
std::optional<std::size_t> particle_batch<real>::find_slot(particle_id id) const noexcept
{
    const auto match = std::ranges::lower_bound(ids_, id);
    if (match == ids_.end() || *match != id)
    {
        return std::nullopt;
    }
    return static_cast<std::size_t>(match - ids_.begin());
}

/** Require a live particle for operations that cannot return an empty result. */
template <math::floating_point real> std::size_t particle_batch<real>::slot_for(particle_id id) const
{
    const auto slot = find_slot(id);
    throw_if<std::out_of_range>(!slot, "Unknown particle ID");

    return *slot;
}

/** Resolve the ID before moving any fields. An absent ID leaves the batch unchanged. */
template <math::floating_point real> std::optional<std::size_t> particle_batch<real>::erase(particle_id id)
{
    const auto result = find_slot(id);
    if (!result)
    {
        return std::nullopt;
    }

    erase_fields(*result);
    if (primary_ == id)
    {
        primary_.reset();
    }
    return result;
}

template <math::floating_point real> bool is_empty(const particle_batch<real> &batch) noexcept
{
    return batch.size() == 0;
}

/** Use one slot for all fields and return an independent copy of the initial conditions. */
template <math::floating_point real> particle<real> get_particle(const particle_batch<real> &batch, particle_id id)
{
    const auto slot = batch.slot_for(id);
    const auto &[pos, vel] = batch.initial_state();
    return {batch.names()[slot], batch.masses()[slot], batch.radii()[slot], pos.at(slot), vel.at(slot)};
}
} // namespace astro::particle
