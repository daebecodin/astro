#pragma once

#include <cstddef>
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

            series(std::string name, samples input, std::string unit = {})
                : name_(std::move(name)), unit_(std::move(unit))
            {
                if (!input.empty())
                    buffer_ = std::make_shared<const std::vector<double>>(input.begin(), input.end());
            }

            [[nodiscard]] const std::string& name() const & noexcept { return name_; }
            [[nodiscard]] const std::string& unit() const & noexcept { return unit_; }
            const std::string& name() const && = delete;
            const std::string& unit() const && = delete;

            /** Borrow the name and unit together without copying either string. */
            [[nodiscard]] auto labels() const & noexcept { return std::tie(name_, unit_); }
            auto labels() const && = delete;

            /** Borrow a read-only range while a copy of the dataset remains alive. */
            [[nodiscard]] samples values() const & noexcept
            {
                return buffer_ ? samples{*buffer_} : samples{};
            }
            samples values() const && = delete;

            [[nodiscard]] std::size_t size() const noexcept { return values().size(); }
            [[nodiscard]] bool empty() const noexcept { return values().empty(); }
            [[nodiscard]] double front() const { return values().front(); }

        private:
            std::string name_, unit_;
            std::shared_ptr<const std::vector<double>> buffer_;
    };
}
