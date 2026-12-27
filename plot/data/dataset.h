/** @file
 * Bind validated coordinates and reusable appearance to a line or scatter dataset.
 */
#pragma once

#include "curve.h"
#include "points.h"

#include <type_traits>

namespace plots::detail
{
    enum class primitive { line, scatter };

    struct item_style
    {
        primitive kind;
        item_appearance appearance;
        std::shared_ptr<const mapping> mapped{};

        /// Apply explicit properties and discard a scalar mapping when a fixed color replaces it.
        void apply(const plots::style& overrides) noexcept
        {
            appearance.apply(overrides);
            if (overrides.color()) mapped.reset();
        }
    };

    /** Coordinates are immutable and shared across figures. Appearance is copied by value. */
    template<primitive kind, int dimensions>
        requires (dimensions == 2 || dimensions == 3)
    class dataset
    {
        public:
            /// Validate coordinates and apply explicit style overrides after series defaults.
            dataset(std::string label, samples x, samples y, plots::style appearance = {})
                requires (dimensions == 2)
                : dataset(raw(std::move(label), x, y, {}), appearance) {}

            /// Validate coordinates and apply explicit style overrides after series defaults.
            dataset(std::string label, samples x, samples y, samples z, plots::style appearance = {})
                requires (dimensions == 3)
                : dataset(raw(std::move(label), x, y, z), appearance) {}

            /// Validate coordinates and apply explicit style overrides after series defaults.
            dataset(series x, series y, plots::style appearance = {}) requires (dimensions == 2)
                : dataset(curve{y.name(), std::move(x), std::move(y), {}}, appearance) {}

            /// Validate coordinates and apply explicit style overrides after series defaults.
            dataset(series x, series y, series z, plots::style appearance = {}) requires (dimensions == 3)
                : dataset(curve{z.name(), std::move(x), std::move(y), std::move(z)}, appearance) {}

            /// Borrow the dataset's unique legend label.
            [[nodiscard]] const std::string& name() const & noexcept
            {
                const auto& [label, x, y, z] = *data_;
                return label;
            }
            /// Prevent a borrowed view from outliving its temporary owner.
            const std::string& name() const && = delete;

            /// Return the number of coordinate tuples.
            [[nodiscard]] std::size_t size() const noexcept
            {
                const auto& [label, x, y, z] = *data_;
                return x.size();
            }

            /// Share the immutable coordinate record with a figure.
            [[nodiscard]] auto data() const noexcept { return data_; }
            /// Copy appearance and shared mapping handles without copying samples.
            [[nodiscard]] auto settings() const noexcept { return settings_; }

            /** Apply independent colors, fills, edges, sizes and opacity in sample order. */
            template<class Self>
            decltype(auto) points(this Self&& self, point_style values)
            {
                auto& [data, settings] = self;
                auto& [type, appearance, mapped] = settings;
                appearance.points(std::move(values), self.size());
                return finish(std::forward<Self>(self));
            }

            /** Map a field linearly to pixel radii. Constant fields use the midpoint. */
            template<class Self>
            decltype(auto) size_by(this Self&& self, const series& field, float small = 2, float large = 8)
            {
                auto& [data, settings] = self;
                auto& [type, appearance, mapped] = settings;
                appearance.size_by(field, self.size(), small, large);
                return finish(std::forward<Self>(self));
            }

            /** Preserve the public dataset type when chaining on a temporary. */
            template<class Self>
            decltype(auto) color_by(this Self&& self, series field)
            {
                if (field.size() != self.size())
                    throw std::invalid_argument("Expected one color sample per point");
                auto& [data, settings] = self;
                auto& [type, appearance, mapped] = settings;
                mapped = mapping::make(std::move(field));
                return finish(std::forward<Self>(self));
            }

        private:
            /** Chain lvalue updates by reference and transfer a temporary to its caller. */
            template<class Self>
            static decltype(auto) finish(Self&& self)
            {
                if constexpr (std::is_lvalue_reference_v<Self>) return (self);
                else return Self(std::move(self));
            }

            /// Require matching nonempty coordinate arrays within the native count limit.
            static void check_size(samples x, samples y, samples z)
            {
                const bool valid = !x.empty() && x.size() == y.size() &&
                    (dimensions == 3 ? z.size() == x.size() : z.empty());
                if (!valid || !std::in_range<int>(x.size()))
                    throw std::invalid_argument("Expected matching, nonempty coordinate arrays");
            }

            /// Own raw coordinate spans under a separate legend label.
            static curve raw(std::string label, samples x, samples y, samples z)
            {
                check_size(x, y, z);
                return {std::move(label), {"", x}, {"", y}, {"", z}};
            }

            /// Validate coordinates and apply explicit style overrides after series defaults.
            dataset(curve coordinates, plots::style overrides)
            {
                const auto& [label, x, y, z] = coordinates;
                if (!plots::detail::valid_label(label))
                    throw std::invalid_argument("Use a nonempty series label without ## or nulls");
                check_size(x.values(), y.values(), z.values());
                auto appearance = (dimensions == 3 ? z : y).appearance();
                appearance.apply(overrides);
                settings_ = {kind, appearance};
                data_ = std::make_shared<const curve>(std::move(coordinates));
            }

            std::shared_ptr<const curve> data_;
            item_style settings_;
    };
}
