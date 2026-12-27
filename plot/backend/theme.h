/** @file
 * Scope plot colors, spacing and input settings to a single embedded drawing pass.
 */
#pragma once
#include "colors.h"

namespace plots::detail
{
    /** Scope host and backend styles to one draw, including the 2D input map. */
    class theme_scope
    {
        public:
            /// Apply theme and input changes for one drawing pass.
            explicit theme_scope(const config& settings, bool transparent)
            {
                const auto& [window, frame, plot, border, grid, axis, ticks, title, text, legend,
                             edge, tooltip, accent, selection, button, cycle, pad, gap, thickness, rounding] = settings.colors();
                const auto gui = [&](ImGuiCol id, rgb color) {
                    ImGui::PushStyleColor(id, rgba(color));
                    ++gui_count_;
                };
                gui(ImGuiCol_Text, text);
                gui(ImGuiCol_WindowBg, window);
                gui(ImGuiCol_FrameBg, frame);
                gui(ImGuiCol_PopupBg, tooltip);
                gui(ImGuiCol_Border, edge);
                gui(ImGuiCol_Button, button);
                gui(ImGuiCol_ButtonHovered, accent);
                gui(ImGuiCol_SliderGrab, accent);
                gui(ImGuiCol_CheckMark, accent);
                gui(ImGuiCol_Header, button);
                ImGui::PushStyleVar(ImGuiStyleVar_FrameRounding, rounding);
                ImGui::PushStyleVar(ImGuiStyleVar_ItemSpacing, {gap, gap});
                ImGui::PushStyleVar(ImGuiStyleVar_ChildBorderSize, thickness);
                const auto both = [&](ImPlotCol id, ImPlot3DCol space, rgb color) {
                    const bool background = id == ImPlotCol_FrameBg || id == ImPlotCol_PlotBg;
                    const auto value = transparent && background ? ImVec4(0,0,0,0) : rgba(color);
                    ImPlot::PushStyleColor(id, value);
                    if (spatial_) ImPlot3D::PushStyleColor(space, value);
                    ++plot_count_;
                };
                both(ImPlotCol_FrameBg, ImPlot3DCol_FrameBg, frame);
                both(ImPlotCol_PlotBg, ImPlot3DCol_PlotBg, plot);
                both(ImPlotCol_PlotBorder, ImPlot3DCol_PlotBorder, border);
                both(ImPlotCol_TitleText, ImPlot3DCol_TitleText, title);
                both(ImPlotCol_InlayText, ImPlot3DCol_InlayText, text);
                both(ImPlotCol_AxisGrid, ImPlot3DCol_AxisGrid, grid);
                both(ImPlotCol_AxisText, ImPlot3DCol_AxisText, axis);
                both(ImPlotCol_AxisTick, ImPlot3DCol_AxisTick, ticks);
                ImPlot::PushStyleColor(ImPlotCol_Selection, rgba(selection));
                ImPlot::PushStyleVar(ImPlotStyleVar_PlotPadding, ImVec2{pad, pad});
                ImPlot::PushStyleVar(ImPlotStyleVar_PlotBorderSize, thickness);
                if (spatial_) ImPlot3D::PushStyleVar(ImPlot3DStyleVar_PlotPadding, ImVec2{pad, pad});
                auto& map = ImPlot::GetInputMap();
                // ImPlot indexes its pan button even when disabled. Require a modifier
                // outside ImGui's mask instead of supplying an invalid button index.
                if (!settings.can_pan()) map.PanMod = ImGuiMod_Mask_ + 1;
                if (!settings.can_zoom()) map.ZoomRate = 0;
            }

            /// Restore host styles and input settings in reverse order.
            ~theme_scope()
            {
                ImPlot::GetInputMap() = previous_;
                ImPlot::PopStyleVar(2);
                ImPlot::PopStyleColor(plot_count_ + 1);
                if (spatial_)
                {
                    ImPlot3D::PopStyleVar();
                    ImPlot3D::PopStyleColor(plot_count_);
                }
                ImGui::PopStyleVar(3);
                ImGui::PopStyleColor(gui_count_);
            }

            /// Prevent duplicate restoration of the host style stack.
            theme_scope(const theme_scope&) = delete;
            /// Prevent duplicate restoration of the host style stack.
            theme_scope& operator=(const theme_scope&) = delete;

        private:
            ImPlotInputMap previous_{ImPlot::GetInputMap()};
            bool spatial_{ImPlot3D::GetCurrentContext() != nullptr};
            int gui_count_{}, plot_count_{};
    };
}
