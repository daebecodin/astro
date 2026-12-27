/** @file
 * Validate custom tick positions, labels and numeric formatting.
 */
#pragma once

#include "../detail/validation.h"

#include <algorithm>
#include <limits>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

namespace plots
{
    enum class format { general, fixed, scientific };

    namespace detail
    {
        struct tick_set
        {
            std::vector<double> values;
            std::vector<std::string> labels;
            bool keep;
            std::vector<const char*> names{};

            // Populate after moving into final shared storage. Labels never mutate.
            /// Cache native string pointers after the owned labels reach their final storage.
            void index_labels()
            {
                for (const auto& label : labels) names.push_back(label.c_str());
            }
            /// Return native tick labels or a null pointer for automatic numbers.
            [[nodiscard]] auto strings() const { return names.empty() ? nullptr : names.data(); }

            /// Validate ordered positions and optional labels for the current axis domain.
            void validate(bool log) const
            {
                if (values.empty() || !std::in_range<int>(values.size()) ||
                    (!labels.empty() && labels.size() != values.size()))
                    throw std::invalid_argument("Expected ticks with matching labels");
                const auto invalid = [](const auto& label) { return label.contains('\0'); };
                if (!increasing(values) || (log && values.front() <= 0) ||
                    std::ranges::any_of(labels, invalid))
                    throw std::invalid_argument("Expected ordered finite ticks and valid labels");
            }
        };

        struct tick_format
        {
            format mode{format::general};
            int precision{6};

            /// Check precision against the decimal round-trip limit for double values.
            void validate() const
            {
                if (precision < 0 || precision > std::numeric_limits<double>::max_digits10)
                    throw std::invalid_argument("Expected precision between 0 and 17");
            }
            /// Return the numeric conversion character corresponding to the requested notation.
            [[nodiscard]] char specifier() const noexcept
            {
                return mode == format::fixed ? 'f' : mode == format::scientific ? 'e' : 'g';
            }
        };
    }
}
