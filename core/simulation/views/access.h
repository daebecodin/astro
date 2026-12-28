/** @file
 * Read a simulation or trajectory in physical units.
 */
#pragma once

#include <concepts>
#include <optional>

namespace astro
{
/** A simulation or trajectory that can hold reference scales and names its physical view. */
template <typename Source>
concept physical_source = requires(const Source &source) {
    typename Source::physical_view;
    { source.has_physical_units() } -> std::same_as<bool>;
};

/**
 * View a simulation or trajectory in physical units.
 *
 *     const auto data = physical(history);
 *     const auto times = days(data.times());
 *
 * The view borrows `source`, so keep `source` alive while using it. Throws
 * std::invalid_argument if the system has no reference scales.
 */
template <physical_source Source> [[nodiscard]] auto physical(const Source &source)
{
    return typename Source::physical_view{source};
}
/** The view would outlive a temporary source. */
template <physical_source Source> auto physical(const Source &&) = delete;

/** The same view, or empty if the system has no reference scales. */
template <physical_source Source> [[nodiscard]] auto try_physical(const Source &source)
{
    using result = std::optional<typename Source::physical_view>;
    return source.has_physical_units() ? result{physical(source)} : result{};
}
/** The view would outlive a temporary source. */
template <physical_source Source> auto try_physical(const Source &&) = delete;
} // namespace astro
