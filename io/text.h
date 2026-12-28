/** @file
 * Remove the spaces around a text, which file formats often add or lose.
 */
#pragma once

#include <string>
#include <string_view>
#include <utility>

namespace io::detail
{
/** Remove the spaces and tabs at the end of a text. FITS fills its texts with spaces. */
[[nodiscard]] constexpr std::string without_trailing_spaces(std::string text)
{
    while (text.ends_with(' ') || text.ends_with('\t'))
    {
        text.pop_back();
    }
    return text;
}

/** Remove the spaces around a part of a text, without a copy. */
[[nodiscard]] constexpr std::string_view trimmed(std::string_view text)
{
    const auto first = text.find_first_not_of(' ');
    if (first == std::string_view::npos)
    {
        return {};
    }
    return text.substr(first, text.find_last_not_of(' ') - first + 1);
}

/** What every format keeps of a name. CSV loses the spaces on both sides, and FITS those at the end. */
[[nodiscard]] constexpr std::string saved_name(std::string name)
{
    auto result = without_trailing_spaces(std::move(name));
    result.erase(0, result.find_first_not_of(" \t"));
    return result;
}
} // namespace io::detail
