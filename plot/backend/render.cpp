#include "render.h"

#include <imgui.h>
#include <implot.h>
#include <implot3d.h>

namespace plots
{
    namespace
    {
        void focus_limits(const figure& fig, std::size_t count)
        {
            if (!fig.focus()) return;
            const auto& [index, r] = *fig.focus();
            const auto [x, y, z] = fig.lines()[index]->coordinates();
            const auto i = count ? count - 1 : x.size() - 1;
            if (fig.spatial())
                ImPlot3D::SetupAxesLimits(x[i]-r, x[i]+r, y[i]-r, y[i]+r, z[i]-r, z[i]+r,
                                          ImPlot3DCond_Always);
            else
                ImPlot::SetupAxesLimits(x[i]-r, x[i]+r, y[i]-r, y[i]+r, ImPlotCond_Always);
        }

        void hover(const std::string& label, const std::array<samples, 3>& coordinates, int i, samples times)
        {
            const auto& [x, y, z] = coordinates;
            const auto [px, py] = z.empty() ? ImPlot::PlotToPixels(x[i], y[i])
                                            : ImPlot3D::PlotToPixels(x[i], y[i], z[i]);
            if (!ImGui::IsMouseHoveringRect({px-7, py-7}, {px+7, py+7})) return;
            ImGui::BeginTooltip();
            ImGui::TextUnformatted(label.c_str());
            if (!times.empty()) ImGui::Text("t = %.8g", times[i]);
            ImGui::Text("x = %.8g   y = %.8g", x[i], y[i]);
            if (!z.empty()) ImGui::Text("z = %.8g", z[i]);
            ImGui::EndTooltip();
        }

        void axis2d(ImAxis id, const axis& settings, bool fit)
        {
            const auto& [label, range, scaling] = settings;
            const auto flags = fit && !range ? ImPlotAxisFlags_AutoFit : ImPlotAxisFlags_None;
            ImPlot::SetupAxis(id, label.c_str(), flags);
            if (scaling == scale::logarithmic) ImPlot::SetupAxisScale(id, ImPlotScale_Log10);
            if (range)
            {
                const auto& [lower, upper] = *range;
                ImPlot::SetupAxisLimits(id, lower, upper, ImPlotCond_Always);
            }
        }

        void axis3d(ImAxis3D id, const axis& settings, bool fit)
        {
            const auto& [label, range, scaling] = settings;
            const auto flags = fit && !range ? ImPlot3DAxisFlags_AutoFit : ImPlot3DAxisFlags_None;
            ImPlot3D::SetupAxis(id, label.c_str(), flags);
            if (scaling == scale::logarithmic) ImPlot3D::SetupAxisScale(id, ImPlot3DScale_Log10);
            if (range)
            {
                const auto& [lower, upper] = *range;
                ImPlot3D::SetupAxisLimits(id, lower, upper, ImPlot3DCond_Always);
            }
        }

        bool begin_plot(const figure& fig, ImVec2 size)
        {
            const auto title = fig.title().empty() ? "##figure" : fig.title().c_str();
            const bool fit = fig.auto_fit() && !fig.focus();
            if (fig.spatial())
            {
                const auto flags = fig.equal_scale() ? ImPlot3DFlags_Equal : ImPlot3DFlags_None;
                if (!ImPlot3D::BeginPlot(title, size, flags)) return false;
                axis3d(ImAxis3D_X, fig.xaxis(), fit);
                axis3d(ImAxis3D_Y, fig.yaxis(), fit);
                axis3d(ImAxis3D_Z, fig.zaxis(), fit);
            }
            else
            {
                const auto flags = fig.equal_scale() ? ImPlotFlags_Equal : ImPlotFlags_None;
                if (!ImPlot::BeginPlot(title, size, flags)) return false;
                axis2d(ImAxis_X1, fig.xaxis(), fit);
                axis2d(ImAxis_Y1, fig.yaxis(), fit);
            }
            return true;
        }

        void draw_figure(const figure& fig, ImVec2 size, double elapsed)
        {
            if (!begin_plot(fig, size)) return;
            const bool spatial = fig.spatial();
            const bool animated = !fig.times().empty();
            const auto count = animated ? fig.visible(elapsed / fig.duration()) : 0;
            focus_limits(fig, count);
            for (const auto& line : fig.lines())
            {
                const auto& [label, horizontal, vertical, depth] = *line;
                const std::array coordinates{horizontal.values(), vertical.values(), depth.values()};
                const auto& [x, y, z] = coordinates;
                const int n = static_cast<int>(animated ? count : x.size());
                const int i = n - 1;
                if (spatial)
                {
                    ImPlot3D::PlotLine(label.c_str(), x.data(), y.data(), z.data(), n);
                    if (animated || n == 1)
                        ImPlot3D::PlotScatter(label.c_str(), &x[i], &y[i], &z[i], 1);
                }
                else
                {
                    ImPlot::PlotLine(label.c_str(), x.data(), y.data(), n);
                    if (animated || n == 1)
                        ImPlot::PlotScatter(label.c_str(), &x[i], &y[i], 1);
                }
                hover(label, coordinates, i, fig.times());
            }
            if (spatial) ImPlot3D::EndPlot();
            else ImPlot::EndPlot();
        }
    }

    playback::playback(pane layout) : layout_(std::move(layout))
    {
        for (const auto& fig : layout_.figures())
            duration_ = std::max(duration_, fig.duration());
    }

    void playback::draw()
    {
        ImGui::PushID(this);
        if (duration_ > 0)
        {
            if (ImGui::Button(playing_ ? "Pause" : "Play"))
            {
                if (elapsed_ >= duration_) elapsed_ = 0;
                playing_ = !playing_;
            }
            ImGui::SameLine();
            constexpr double start = 0;
            if (ImGui::SliderScalar("Playback", ImGuiDataType_Double, &elapsed_, &start,
                                    &duration_, "%.2f s", ImGuiSliderFlags_AlwaysClamp))
                playing_ = false;
            if (playing_)
            {
                elapsed_ = std::min(duration_, elapsed_ + ImGui::GetIO().DeltaTime);
                if (elapsed_ >= duration_) playing_ = false;
            }
        }

        const auto [width, height] = ImGui::GetContentRegionAvail();
        const auto [dx, dy] = ImGui::GetStyle().ItemSpacing;
        const ImVec2 cell{(width + dx) / layout_.columns() - dx,
                          (height + dy) / layout_.rows() - dy};
        const auto& [cell_width, cell_height] = cell;
        if (cell_width >= 1 && cell_height >= 1)
        {
            int index = 0;
            for (const auto& fig : layout_.figures())
            {
                if (index % layout_.columns()) ImGui::SameLine();
                ImGui::PushID(index++);
                draw_figure(fig, cell, elapsed_);
                ImGui::PopID();
            }
        }
        ImGui::PopID();
    }
}
