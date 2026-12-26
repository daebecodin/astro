#pragma once

#include "series.h"

#include <stdexcept>
#include <unordered_set>

namespace plots
{
    /** Related series share an axis title and unit while retaining separate legend entries. */
    class group
    {
        public:
            group(std::string name, std::vector<series> members)
                : name_(std::move(name)), members_(std::move(members))
            {
                if (name_.empty() || members_.empty())
                    throw std::invalid_argument("A group needs a name and at least one series");
                validate();
            }

            [[nodiscard]] const std::string& name() const & noexcept { return name_; }
            [[nodiscard]] const auto& members() const & noexcept { return members_; }
            const std::string& name() const && = delete;
            const std::vector<series>& members() const && = delete;

        private:
            void validate() const
            {
                const auto& first = members_.front();
                std::unordered_set<std::string> names;
                for (const auto& member : members_)
                {
                    if (member.empty() || member.size() != first.size())
                        throw std::invalid_argument("Group series need matching nonempty samples");
                    if (member.unit() != first.unit())
                        throw std::invalid_argument("Group series must use the same unit label");
                    if (member.name().empty() || !names.insert(member.name()).second)
                        throw std::invalid_argument("Group series need distinct nonempty names");
                }
            }

            std::string name_;
            std::vector<series> members_;
    };
}
