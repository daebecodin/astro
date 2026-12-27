/** @file
 * Project particle paths by stable ID in the requested coordinate frame and length unit.
 */
#pragma once

#include "recording.h"
#include "core/particle/particle_id.h"
#include "core/analysis/system/measurements.h"
#include "plot/figure.h"

#include <ranges>
#include <unordered_map>

namespace plots::trajectory
{
    /** Position and velocity origins share a single reference frame. */
    enum class origin { inertial, barycentric, center_of_mass };

    template<class R>
    class frame
    {
        using history = astro::nbody::trajectory<R>;
        const history& source_;
        origin mode_{};
        std::optional<astro::particle::particle_id> primary_;
        std::vector<astro::vec3<R>> centers_, velocities_;

        public:
            /// Borrow a trajectory and establish a moving or particle-relative coordinate origin.
            frame(const history& source, origin mode) : source_(source), mode_(mode)
            {
                if (mode == origin::inertial) return;
                if (!source.frame_count()) throw std::invalid_argument("Expected recorded frames");
                const astro::analysis::detail::recorded_system system(source);
                const auto n = mode == origin::barycentric ? 1 : source.frame_count();
                for (std::size_t i = 0; i < n; ++i)
                {
                    const auto sample = system.at(i);
                    centers_.push_back(sample.center_of_mass());
                    if (source.has_velocities()) velocities_.push_back(sample.center_of_mass_velocity());
                }
                if (mode == origin::barycentric && velocities_.empty())
                    throw std::invalid_argument("Barycentric motion requires recorded velocities");
            }
            /// Borrow a trajectory and establish a moving or particle-relative coordinate origin.
            frame(const history& source, astro::particle::particle_id primary)
                : source_(source), primary_(primary)
            {
                if (!std::ranges::contains(source.ids(), primary))
                    throw std::invalid_argument("Unknown reference body");
            }
            /// Prevent a borrowed adapter from outliving a temporary trajectory.
            frame(const history&&, auto) = delete;

            /// Borrow the recorded particle identifiers in storage order.
            auto ids() const { return source_.ids(); }
            /// Return the number of recorded epochs.
            auto frame_count() const { return source_.frame_count(); }
            /// Borrow the source run settings and integration summary.
            const auto& metadata() const { return source_.metadata(); }
            /// Preserve the original recording clock through coordinate transformations.
            auto time(std::size_t i) const { return source_.time(i); }
            /// Return the source trajectory's physical references when available.
            auto units() const { return source_.units(); }
            /// Describe the origin used to transform positions and velocities.
            std::string reference() const
            {
                if (primary_)
                {
                    const auto [id] = *primary_;
                    return "relative to body " + std::to_string(id);
                }
                if (mode_ == origin::barycentric) return "initial barycentric frame";
                if (mode_ == origin::center_of_mass) return "moving center of mass";
                return "inertial frame";
            }
            /// Return the position of the specified particle in the active frame.
            auto position(std::size_t i, astro::particle::particle_id id) const
            {
                const auto p = source_.position(i, id);
                if (primary_) return p - source_.position(i, *primary_);
                if (mode_ == origin::center_of_mass) return p - centers_[i];
                if (mode_ == origin::barycentric)
                    return p - centers_[0] - velocities_[0] * (source_.time(i) - source_.time(0));
                return p;
            }
            /// Return the velocity of the specified particle in the active frame.
            auto velocity(std::size_t i, astro::particle::particle_id id) const
            {
                const auto v = source_.velocity(i, id);
                if (primary_) return v - source_.velocity(i, *primary_);
                if (mode_ == origin::center_of_mass) return v - velocities_[i];
                if (mode_ == origin::barycentric) return v - velocities_[0];
                return v;
            }
            /// Prevent a borrowed adapter from outliving a temporary trajectory.
            auto path(astro::particle::particle_id) const && = delete;
            /// Lazily project one particle through the selected frame at its recorded epochs.
            auto path(astro::particle::particle_id id) const &
            {
                return std::views::iota(std::size_t{}, frame_count()) |
                       std::views::transform([this,id](auto i) { return position(i,id); });
            }
    };

    namespace detail
    {
        using id = astro::particle::particle_id;

        template<class T>
        concept recording = requires(const T& source, id body) {
            source.ids();
            source.frame_count();
            source.metadata();
            source.path(body);
        };

        /// Restore length conversion scales from recorded physical references.
        inline auto physical_units(const recording auto& source)
        {
            const auto [units, references, bodies] = plots::detail::recording_fields(source);
            if (!references) throw std::invalid_argument("Missing physical length scale");
            return references->system();
        }

        /** Match recorded names by stable ID, preserving the source's selected order. */
        struct descriptions
        {
            std::string unit, time_unit;
            std::unordered_map<std::size_t, std::string> names;
            std::unordered_map<std::string, std::size_t> counts;

            /// Index unique display names and the recorded length symbol.
            explicit descriptions(const recording auto& source)
            {
                if (!source.metadata()) return;
                const auto& [settings, start, end, totals, samples, interrupted] = *source.metadata();
                if (!settings) return;
                const auto [units, references, bodies] = plots::detail::recording_fields(source);
                const auto& [length, mass, time] = units;
                unit = length;
                time_unit = time;
                for (const auto& [body, label, m, radius] : bodies)
                {
                    const auto& [key] = body;
                    if (!plots::detail::valid_label(label)) continue;
                    names.emplace(key, label);
                    ++counts[label];
                }
            }

            /// Prefer an unambiguous recorded name and fall back to a stable particle identifier.
            std::string label(id body) const
            {
                const auto [key] = body;
                if (names.contains(key) && counts.at(names.at(key)) == 1) return names.at(key);
                auto fallback = "Body " + std::to_string(key);
                while (counts.contains(fallback)) fallback += " (ID)";
                return fallback;
            }
        };

        /// Check representable magnitude before converting a coordinate to double.
        template<class Real>
        double coordinate(Real value)
        {
            if (std::abs(static_cast<long double>(value)) > std::numeric_limits<double>::max())
                throw std::overflow_error("Coordinate exceeds the plotting range");
            return static_cast<double>(value);
        }

        /// Convert recorded epochs once without retaining a reference to the source.
        inline series timeline(std::size_t count, const std::string& unit, auto epoch)
        {
            std::vector<double> times;
            times.reserve(count);
            for (std::size_t i = 0; i < count; ++i) times.push_back(coordinate(epoch(i)));
            return series("Time", times, unit);
        }

        /** In-memory paths yield XYZ points. HDF5 paths own three coordinate arrays. */
        template<std::size_t... axes>
        auto project_path(const auto& path, std::size_t count)
        {
            std::array<std::vector<double>, sizeof...(axes)> columns;
            for (auto& column : columns) column.reserve(count);
            if constexpr (std::ranges::input_range<decltype(path)>)
            {
                for (const auto& [x, y, z] : path)
                {
                    const auto point = std::tie(x, y, z);
                    std::size_t i = 0;
                    (columns[i++].push_back(coordinate(std::get<axes>(point))), ...);
                }
            }
            else
            {
                const auto& [times, positions] = path;
                const auto& [x, y, z] = positions;
                const auto source = std::tie(x, y, z);
                std::size_t i = 0;
                const auto copy = [&](const auto& values) {
                    auto& column = columns[i++];
                    for (auto value : values) column.push_back(coordinate(value));
                };
                (copy(std::get<axes>(source)), ...);
            }
            return columns;
        }

        /// Build equal-scale paths with stable particle colors and optional physical units.
        template<const units::length* Unit, std::size_t... axes, class Builder>
        Builder project(const recording auto& source, Builder fig)
        {
            const auto n = source.frame_count();
            if (!n || source.ids().empty()) throw std::invalid_argument("Expected a nonempty recording");
            if (!std::in_range<int>(n)) throw std::length_error("Too many frames for one plot");
            descriptions labels(source);
            auto& [unit, time_unit, names, counts] = labels;
            if constexpr (Unit != nullptr)
            {
                const auto& [meters, symbol] = *Unit;
                unit = symbol;
            }
            constexpr std::array coordinates{"X", "Y", "Z"};
            constexpr std::array selected{coordinates[axes]...};
            for (auto body : source.ids())
            {
                const auto& path = source.path(body);
                if (fig.lines().empty())
                {
                    if constexpr (requires { source.time(0); })
                        fig.timeline(timeline(n, time_unit, [&](auto i) { return source.time(i); }));
                    else if constexpr (!std::ranges::input_range<decltype(path)>)
                    {
                        const auto& [times, positions] = path;
                        fig.timeline(timeline(times.size(), time_unit, [&](auto i) { return times[i]; }));
                    }
                }
                auto columns = project_path<axes...>(path, n);
                if constexpr (Unit != nullptr)
                {
                    const auto scales = physical_units(source);
                    for (auto& column : columns)
                        for (auto& value : column)
                            value = scales.template restore<*Unit>(value).value();
                }
                const auto name = labels.label(body);
                const auto [key] = body;
                const auto& cycle = theme::dark.series_colors();
                const auto ink = style().color(cycle[key % cycle.size()]);
                if constexpr (sizeof...(axes) == 2)
                {
                    const auto& [x, y] = columns;
                    fig.line(series(selected[0], x, unit), series(name, y, unit), ink);
                }
                else
                {
                    const auto& [x, y, z] = columns;
                    fig.line(series("X", x, unit), series("Y", y, unit), series(name, z, unit), ink);
                }
            }
            const auto title = [&](std::string axis) { return unit.empty() ? axis : axis + " (" + unit + ")"; };
            fig.xlabel(title(selected[0])).ylabel(title(selected[1])).equal();
            if constexpr (sizeof...(axes) == 3) fig.zlabel(title(selected[2]));
            auto heading = (std::string(coordinates[axes]) + ...) + " trajectories";
            if constexpr (requires { source.reference(); }) heading += " (" + source.reference() + ")";
            fig.title(heading);
            return fig;
        }
    }

    /** Project recorded positions in the original frame and numerical units. */
    [[nodiscard]] auto xy(const detail::recording auto& source)
    {
        return detail::project<nullptr,0,1>(source, figure::xy());
    }

    /// Project recorded positions onto XY in the requested physical length unit.
    template<const units::length& Unit>
    [[nodiscard]] auto xy(const detail::recording auto& source)
    {
        return detail::project<&Unit,0,1>(source, figure::xy());
    }

    /// Project recorded positions onto XZ in stored length units.
    [[nodiscard]] auto xz(const detail::recording auto& source)
    {
        return detail::project<nullptr,0,2>(source, figure::xy());
    }

    /// Project recorded positions onto XZ in the requested physical length unit.
    template<const units::length& Unit>
    [[nodiscard]] auto xz(const detail::recording auto& source)
    {
        return detail::project<&Unit,0,2>(source, figure::xy());
    }

    /// Project recorded positions onto YZ in stored length units.
    [[nodiscard]] auto yz(const detail::recording auto& source)
    {
        return detail::project<nullptr,1,2>(source, figure::xy());
    }

    /// Project recorded positions onto YZ in the requested physical length unit.
    template<const units::length& Unit>
    [[nodiscard]] auto yz(const detail::recording auto& source)
    {
        return detail::project<&Unit,1,2>(source, figure::xy());
    }

    /// Project recorded positions onto XYZ in stored length units.
    [[nodiscard]] auto xyz(const detail::recording auto& source, view initial = {})
    {
        return detail::project<nullptr,0,1,2>(source, figure::xyz(initial));
    }

    /// Project recorded positions onto XYZ in the requested physical length unit.
    template<const units::length& Unit>
    [[nodiscard]] auto xyz(const detail::recording auto& source, view initial = {})
    {
        return detail::project<&Unit,0,1,2>(source, figure::xyz(initial));
    }
}
