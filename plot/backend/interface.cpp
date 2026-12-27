/** @file
 * Edit session-local plotting options without changing the source figures.
 */
#include "drawing.h"
#include "colors.h"

namespace plots::detail
{
    namespace
    {
        /// Edit a normalized color and store the selected byte channels.
        bool edit_color(const char* label, rgb& color)
        {
            auto& [r,g,b] = color;
            float channels[]{r/255.f, g/255.f, b/255.f};
            if (!ImGui::ColorEdit3(label, channels, ImGuiColorEditFlags_NoInputs)) return false;
            const auto byte = [](float value) { return int(std::clamp(value, 0.f, 1.f)*255 + .5f); };
            const auto& [red,green,blue] = channels;
            color = rgb(byte(red), byte(green), byte(blue));
            return true;
        }

        /// Adjust orientation and box proportions for the active spatial pane.
        void camera_controls(camera& state, std::array<double,3>& box)
        {
            auto& [angles, manual] = state;
            auto& [elevation, azimuth] = angles;
            constexpr double min = -360, max = 360, small = .05, large = 5;
            ImGui::SliderScalar("Elevation", ImGuiDataType_Double, &elevation, &min, &max, "%.1f");
            ImGui::SliderScalar("Azimuth", ImGuiDataType_Double, &azimuth, &min, &max, "%.1f");
            ImGui::SliderScalarN("Box XYZ", ImGuiDataType_Double, box.data(), 3, &small, &large, "%.2f",
                                 ImGuiSliderFlags_AlwaysClamp);
        }

        /// Edit the legend anchor, interaction and pixel dimensions.
        void legend_controls(legend& options)
        {
            int location = static_cast<int>(options.location());
            if (ImGui::Combo("Position", &location, "Top left\0Top\0Top right\0Left\0Center\0Right\0Bottom left\0Bottom\0Bottom right\0"))
                options.position(static_cast<position>(location));
            bool horizontal = options.is_horizontal(), toggle = options.is_interactive(), hover = options.highlights();
            if (ImGui::Checkbox("Horizontal", &horizontal)) options.horizontal(horizontal);
            if (ImGui::Checkbox("Toggle visibility", &toggle)) options.interactive(toggle);
            if (ImGui::Checkbox("Highlight", &hover)) options.highlight(hover);
            float pad = options.padding(), gap = options.spacing(), size = options.size().value_or(ImGui::GetFontSize());
            if (ImGui::SliderFloat("Padding", &pad, 0, 20, "%.0f", ImGuiSliderFlags_AlwaysClamp)) options.padding(pad);
            if (ImGui::SliderFloat("Spacing", &gap, 0, 20, "%.0f", ImGuiSliderFlags_AlwaysClamp)) options.spacing(gap);
            if (ImGui::SliderFloat("Text size", &size, 8, 32, "%.0f", ImGuiSliderFlags_AlwaysClamp)) options.size(size);
        }

        /// Update the selected item style and report whether it changed.
        bool dataset_controls(item_style& item)
        {
            auto& [kind, ink, mapping] = item;
            float width = ink.width().value_or(1), size = ink.marker_size().value_or(4);
            float opacity = ink.opacity().value_or(1);
            int shape = static_cast<int>(ink.marker().value_or(kind == primitive::scatter ? marker::circle : marker::none));
            if (ImGui::SliderFloat("Width", &width, .25f, 10, "%.2f", ImGuiSliderFlags_AlwaysClamp)) ink.width(width);
            if (ImGui::Combo("Marker", &shape, "None\0Circle\0Square\0Diamond\0Up\0Down\0Left\0Right\0Cross\0Plus\0Asterisk\0Vertical\0Horizontal\0Star\0Pentagon\0Hexagon\0"))
                ink.marker(static_cast<marker>(shape));
            if (ImGui::SliderFloat("Radius", &size, 1, 24, "%.1f", ImGuiSliderFlags_AlwaysClamp)) ink.marker_size(size);
            auto color = ink.color().value_or(white);
            if (!mapping && edit_color("Color", color)) ink.color(color);
            if (!ImGui::SliderFloat("Opacity", &opacity, 0, 1, "%.2f", ImGuiSliderFlags_AlwaysClamp)) return false;
            ink.opacity(opacity);
            return true;
        }

        /// Edit the session palette and theme colors.
        void appearance(theme& colors)
        {
            auto& [window, frame, plot, border, grid, axis, ticks, title, text, legend, edge,
                   tooltip, accent, selection, button, cycle, pad, gap, thickness, rounding] = colors;
            if (ImGui::Button("Dark preset")) colors = theme::dark;
            edit_color("Plot", plot);
            edit_color("Frame", frame);
            edit_color("Grid color", grid);
            edit_color("Axes", axis);
            edit_color("Text", text);
            edit_color("Legend background", legend);
            edit_color("Accent", accent);
        }
    }

    /** Edit only the session's figure copy. Samples and original builder settings remain unchanged. */
    class controls
    {
        /// Edit one axis while respecting links, focus and camera state.
        static void axis_panel(figure& fig, int i, bool linked, camera& state)
        {
            auto [axis, options] = fig.axis_settings(i);
            auto& [display, fallback, name, unit, manual_label, grouped, mixed] = axis;
            auto& [label, range, mode] = display;
            auto& [fit, invert, bounds, zoom, ticks, numbers] = options;
            auto& [angles, manual] = state;
            ImGui::BeginDisabled(linked || fig.focus().has_value() || fig.equal_scale());
            int selection = static_cast<int>(mode);
            if (ImGui::Combo("Scale", &selection, "Linear\0Log10\0Symmetric log\0"))
            {
                try
                {
                    const auto next = static_cast<scale>(selection);
                    if (next == scale::logarithmic) fig.check_log(i);
                    mode = next;
                    manual = false;
                }
                catch (const std::invalid_argument& error) { ImGui::SetTooltip("%s", error.what()); }
            }
            auto [lo, hi] = range.value_or(mode == scale::logarithmic ? limits{.1,10} : limits{-1,1});
            bool fixed = range.has_value();
            if (ImGui::Checkbox("Fixed range", &fixed))
            {
                if (fixed) axis.set_limits(lo, hi);
                else range.reset();
            }
            if (fixed)
            {
                const bool lower = ImGui::InputDouble("Lower", &lo);
                const bool upper = ImGui::InputDouble("Upper", &hi);
                if ((lower || upper) && valid_range(lo, hi, mode == scale::logarithmic))
                    axis.set_limits(lo, hi);
            }
            else
            {
                bool automatic = fit.value_or(fig.auto_fit()) && !manual;
                if (ImGui::Checkbox("Auto fit", &automatic)) { fit = automatic; manual = false; }
            }
            ImGui::EndDisabled();
            ImGui::Checkbox("Invert", &invert);
            auto [notation, precision] = numbers.value_or(tick_format{});
            int type = static_cast<int>(notation);
            const bool changed = ImGui::Combo("Format", &type, "General\0Fixed\0Scientific\0");
            if (ImGui::SliderInt("Precision", &precision, 0, 17, "%d", ImGuiSliderFlags_AlwaysClamp) || changed)
                numbers = tick_format{static_cast<format>(type), precision};
        }

        public:
            /// Apply the built-in controls to the currently selected pane.
            static void edit(figure& fig, figure_cache& cache, const matrix& layout, config& options, legend* shared)
            {
                auto& [scale, buffers, hidden, camera, labels, extent] = cache;
                auto [grid, visible, legend, box, map, reverse, datasets] = fig.display_settings();
                auto [playback, overlay, lines, key, mouse, pan, zoom, rotation, title, names,
                      ticks, values, colors] = options.panel_flags();
                bool show_grid = grid.value_or(lines);
                if (ImGui::Checkbox("Grid", &show_grid)) grid = show_grid;
                ImGui::SameLine();
                bool show = shared ? key : visible.value_or(key);
                if (ImGui::Checkbox("Legend", &show))
                {
                    if (shared) key = show;
                    else visible = show;
                }
                if (fig.spatial() && ImGui::CollapsingHeader("Camera")) camera_controls(camera, box);
                if (ImGui::CollapsingHeader("Axes"))
                {
                    for (int i = 0; i < (fig.spatial() ? 3 : 2); ++i)
                    {
                        constexpr std::array names{"X", "Y", "Z"};
                        if (!ImGui::TreeNode(names[i])) continue;
                        const bool linked = !fig.spatial() && (i ? layout.shares_y() : layout.shares_x());
                        axis_panel(fig, i, linked, camera);
                        ImGui::TreePop();
                    }
                }
                if (ImGui::CollapsingHeader("Datasets"))
                    for (std::size_t i = 0; i < datasets.size(); ++i)
                    {
                        ImGui::PushID(static_cast<int>(i));
                        bool shown = !hidden[i];
                        if (ImGui::Checkbox("##visible", &shown)) hidden[i] = !shown;
                        ImGui::SameLine();
                        if (ImGui::TreeNode("series", "%s", entry_name(fig,i).data()))
                        {
                            if (dataset_controls(datasets[i])) buffers.clear();
                            ImGui::TreePop();
                        }
                        ImGui::PopID();
                    }
                if (ImGui::CollapsingHeader("Colormap"))
                {
                    int choice = static_cast<int>(map);
                    const bool changed = ImGui::Combo("Palette", &choice, palette_names.data(), int(palette_names.size()));
                    if (ImGui::Checkbox("Reverse", &reverse) || changed)
                    {
                        map = static_cast<palette>(choice);
                        buffers.clear();
                    }
                }
                if (ImGui::CollapsingHeader("Legend options")) legend_controls(shared ? *shared : legend);
                if (ImGui::CollapsingHeader("Appearance")) appearance(colors);
                if (ImGui::CollapsingHeader("Window"))
                {
                    bool play = options.controls(), tip = options.tooltip();
                    if (ImGui::Checkbox("Playback controls", &play)) playback = play;
                    if (ImGui::Checkbox("Point overlay", &tip)) overlay = tip;
                    ImGui::Checkbox("Coordinates", &mouse);
                    ImGui::Checkbox("Pan", &pan);
                    ImGui::Checkbox("Zoom", &zoom);
                    ImGui::Checkbox("Rotation", &rotation);
                    ImGui::Checkbox("Tick labels", &values);
                    ImGui::Checkbox("Tick marks", &ticks);
                    ImGui::Checkbox("Axis labels", &names);
                    ImGui::Checkbox("Title", &title);
                }
            }
    };

}

namespace plots
{
    /// Edit playback and pane settings in the built-in research interface.
    void playback::controls()
    {
        if (ImGui::Button("Settings")) ImGui::OpenPopup("Research");
        ImGui::SameLine();
        if (ImGui::Button("Reset"))
        {
            layout_ = *original_;
            settings_ = defaults_;
            ++generation_;
            initialize();
        }
        if (!ImGui::BeginPopup("Research")) return;
        if (layout_.size() > 1)
        {
            int pane = selected_ + 1;
            if (ImGui::SliderInt("Pane", &pane, 1, static_cast<int>(layout_.size()), "%d", ImGuiSliderFlags_AlwaysClamp))
                selected_ = pane - 1;
        }
        ImGui::PushID(selected_);
        detail::controls::edit(layout_.panes()[selected_], figures_[selected_], layout_, settings_,
                               layout_.shared_legend() ? &layout_.shared_options() : nullptr);
        ImGui::PopID();
        ImGui::EndPopup();
    }
}
