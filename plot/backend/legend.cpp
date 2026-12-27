/** @file
 * Draw interactive legend entries and map shared labels to pane-local visibility flags.
 */
#include "drawing.h"
#include "colors.h"
#include "stroke.h"

namespace plots::detail
{
    namespace
    {
        /// Draw a miniature stroke and marker using the plotted item's appearance.
        void swatch(const figure& fig, int index, std::span<const ImU32> colors, ImVec2 origin, float size)
        {
            const auto guide = std::size_t(index) >= fig.styles().size();
            item_style reference{primitive::line, {}};
            if (guide)
            {
                const auto& [axis, value, label, ink, show] = fig.guides()[index-fig.styles().size()];
                auto& [type, appearance, field] = reference;
                appearance = ink;
                if (!ink.color()) appearance.color(gray);
            }
            const auto& [kind, appearance, mapping] = guide ? reference : fig.styles()[index];
            auto& list = *ImGui::GetWindowDrawList();
            const auto [x, y] = origin;
            const auto base = ImGui::ColorConvertFloat4ToU32(item_color(appearance, fig.spatial(), index, false));
            const auto paint = [&](double t) {
                return colors.empty() ? base : colors[static_cast<std::size_t>(t * (colors.size() - 1))];
            };
            if (kind == primitive::line)
            {
                stroke line(appearance.pattern().value_or(pattern::solid));
                line.edge(size, 0, 1, [&](double a, double b) {
                    list.AddLine({x + size * float(a), y}, {x + size * float(b), y},
                                 paint((a + b) / 2), appearance.width().value_or(1.f));
                });
            }
            const bool marked = kind == primitive::scatter || appearance.marker_every() || appearance.marker_offset();
            const auto shape = appearance.marker().value_or(marked ? marker::circle : marker::none);
            draw_symbol(list, {x + size / 2, y}, shape, appearance, paint(.5),
                        std::min(appearance.marker_size().value_or(4.f), .45f * ImGui::GetFontSize()));
        }
    }

    /// Resolve a legend label for a dataset or reference guide.
    std::string_view entry_name(const figure& fig, std::size_t item)
    {
        if (item < fig.lines().size())
        {
            const auto& [name, x, y, z] = *fig.lines()[item];
            return name;
        }
        const auto& [axis, value, label, ink, show] = fig.guides()[item - fig.lines().size()];
        return show ? std::string_view(label) : std::string_view{};
    }

    /** Shared and local legends use the same placement, interaction and swatches. */
    void draw_legend(const matrix& layout, std::span<figure_cache> caches, const legend_rows& rows,
                     viewport rect, const legend& options, const theme& colors)
    {
        const auto& [origin, size] = rect;
        const auto& [x, y] = origin;
        const auto& [width, height] = size;
        const float font = options.size().value_or(ImGui::GetFontSize());
        if (rows.empty() || width < 7 * font || height < 3 * font) return;
        const float pad = options.padding(), gap = options.spacing();
        const float sample = 3 * font, row = font + gap;
        const auto measure = [&](std::string_view label) {
            const auto [w,h] = ImGui::GetFont()->CalcTextSizeA(font, FLT_MAX, 0, label.data(), label.data()+label.size());
            return w + sample + gap;
        };
        const bool across = options.is_horizontal();
        float content = 0;
        for (const auto& entry : rows)
        {
            const auto [pane, item] = entry.front();
            const float length = measure(entry_name(layout.figures()[pane], item));
            content = across ? content + length + gap : std::max(content, length);
        }
        const float desired = row * (across ? 1 : rows.size()) + 2*pad;
        const float h = std::min(height * .55f, desired + (across ? 16 : 0));
        const float w = std::min(width * .85f, content + 2*pad + (h < desired ? 16 : 0));
        const auto loc = static_cast<int>(options.location());
        const float left = x + pad + (width - w - 2*pad) * (loc%3) / 2;
        const float top = y + pad + (height - h - 2*pad) * (loc/3) / 2;
        ImGui::SetCursorScreenPos({left, top});
        const auto [bg, edge] = colors.legend_colors();
        ImGui::PushStyleColor(ImGuiCol_ChildBg, rgba(options.background().value_or(bg)));
        ImGui::PushStyleColor(ImGuiCol_Border, rgba(options.border().value_or(edge)));
        ImGui::PushStyleVar(ImGuiStyleVar_WindowPadding, {pad, pad});
        ImGui::PushStyleVar(ImGuiStyleVar_ItemSpacing, {0, 0});
        const int flags = ImGuiWindowFlags_NoSavedSettings | (across ? ImGuiWindowFlags_HorizontalScrollbar : 0);
        if (ImGui::BeginChild("##legend", {w,h}, ImGuiChildFlags_Borders, flags))
        {
            for (std::size_t i = 0; i < rows.size(); ++i)
            {
                const auto [pane, item] = rows[i].front();
                const auto& fig = layout.figures()[pane];
                const auto& [scale, buffers, hidden, camera, labels, extent] = caches[pane];
                const auto label = entry_name(fig, item);
                if (i && across) ImGui::SameLine(0, gap);
                ImGui::PushID(static_cast<int>(i));
                const auto [lx, ly] = ImGui::GetCursorScreenPos();
                const float length = measure(label);
                const ImVec2 area{across ? length : std::max(1.f,w-2*pad), row};
                ImGui::InvisibleButton("entry", area);
                if (ImGui::IsItemClicked() && options.is_interactive())
                {
                    const bool hide = !hidden[item];
                    for (const auto& [target, series] : rows[i])
                    {
                        auto& [range, paints, visibility, view, notes, bounds] = caches[target];
                        visibility[series] = hide;
                    }
                }
                auto& list = *ImGui::GetWindowDrawList();
                if (ImGui::IsItemHovered())
                {
                    if (options.highlights())
                        list.AddRectFilled(ImGui::GetItemRectMin(), ImGui::GetItemRectMax(), ImGui::GetColorU32(ImGuiCol_Header));
                    if (length > w-2*pad) ImGui::SetTooltip("%s", label.data());
                }
                const auto ink = ImGui::GetColorU32(hidden[item] ? ImGuiCol_TextDisabled : ImGuiCol_Text);
                const std::span<const ImU32> paint = item < buffers.size() ? std::span<const ImU32>(buffers[item]) : std::span<const ImU32>{};
                swatch(fig, static_cast<int>(item), paint, {lx, ly + row/2}, sample);
                list.AddText(ImGui::GetFont(), font, {lx + sample + gap, ly + gap/2}, ink, label.data(), label.data()+label.size());
                if (hidden[item]) list.AddLine({lx, ly + row/2}, {lx + length, ly + row/2}, ink);
                ImGui::PopID();
            }
        }
        ImGui::EndChild();
        ImGui::PopStyleVar(2);
        ImGui::PopStyleColor(2);
    }
}
