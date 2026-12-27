/** @file
 * Share immutable double samples and carry their display name, units and style.
 */
#pragma once

#include "../config/style.h"

#include <concepts>
#include <cstddef>
#include <optional>
#include <memory>
#include <span>
#include <string>
#include <tuple>
#include <utility>
#include <vector>

namespace plots
{
    using samples = std::span<const double>;

    /** Named numerical samples. Copies share storage. The unit is a display label. */
    class series
    {
        public:
            /** An empty dataset represents an absent coordinate or clock. */
            series() = default;

            /// Copy samples into immutable storage and retain their display metadata.
            series(std::string name, samples input, std::same_as<plots::style> auto appearance)
                : series(std::move(name), input, {}, appearance) {}

            /// Copy samples into immutable storage and retain their display metadata.
            series(std::string name, samples input, std::string unit = {}, plots::style appearance = {})
                : appearance_(appearance), name_(std::move(name)), unit_(std::move(unit))
            {
                if (!input.empty())
                    buffer_ = std::make_shared<const std::vector<double>>(input.begin(), input.end());
            }

            /// Borrow the series name used for automatic labels.
            [[nodiscard]] const std::string& name() const & noexcept { return name_; }
            /// Borrow the optional display unit without converting the stored numbers.
            [[nodiscard]] const std::string& unit() const & noexcept { return unit_; }
            /// Prevent a borrowed view from outliving its temporary owner.
            const std::string& name() const && = delete;
            /// Prevent a borrowed view from outliving its temporary owner.
            const std::string& unit() const && = delete;

            /** Borrow the name and unit together without copying either string. */
            [[nodiscard]] auto labels() const & noexcept { return std::tie(name_, unit_); }
            /// Prevent a borrowed view from outliving its temporary owner.
            auto labels() const && = delete;

            /** Borrow a read-only range while a copy of the dataset remains alive. */
            [[nodiscard]] samples values() const & noexcept
            {
                return buffer_ ? samples{*buffer_} : samples{};
            }
            /// Prevent a borrowed view from outliving its temporary owner.
            samples values() const && = delete;

            /// Return the number of stored numerical samples.
            [[nodiscard]] std::size_t size() const noexcept { return values().size(); }
            /// Check whether the series has any numerical samples.
            [[nodiscard]] bool empty() const noexcept { return values().empty(); }
            /// Read the first value of a nonempty series.
            [[nodiscard]] double front() const { return values().front(); }

            /** Default stroke or marker color when used as the final coordinate. */
            series& color(rgb value) &
            {
                appearance_.color(value);
                return *this;
            }

            /// Set the series color inherited by new datasets.
            series color(rgb value) &&
            {
                appearance_.color(value);
                return std::move(*this);
            }

            /// Return the optional series color.
            [[nodiscard]] std::optional<rgb> color() const noexcept { return appearance_.color(); }

            /// Copy the default styling inherited by new datasets.
            [[nodiscard]] plots::style appearance() const noexcept { return appearance_; }

        private:
            plots::style appearance_;
            std::string name_, unit_;
            std::shared_ptr<const std::vector<double>> buffer_;
    };
}
