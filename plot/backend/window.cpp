#include "render.h"
#include "sdl_renderer.h"

#include <imgui.h>
#include <implot.h>
#include <implot3d.h>

namespace plots
{
    namespace
    {
        struct contexts
        {
            contexts()
            {
                IMGUI_CHECKVERSION();
                ImGui::CreateContext();
                auto& io = ImGui::GetIO();
                io.IniFilename = nullptr;
                io.Fonts->AddFontDefaultVector();
                ImPlot::CreateContext();
                ImPlot3D::CreateContext();
            }

            ~contexts()
            {
                ImPlot3D::DestroyContext();
                ImPlot::DestroyContext();
                ImGui::DestroyContext();
            }
        };
    }

    void show(pane layout)
    {
        if (ImGui::GetCurrentContext() || ImPlot::GetCurrentContext() || ImPlot3D::GetCurrentContext())
            throw std::logic_error("Use playback::draw inside an existing GUI");

        contexts gui;
        detail::sdl_renderer renderer;
        playback view(std::move(layout));
        while (renderer.begin_frame())
        {
            ImGui::NewFrame();
            ImGui::SetNextWindowPos({0, 0});
            ImGui::SetNextWindowSize(ImGui::GetIO().DisplaySize);
            if (ImGui::Begin("Plots", nullptr, ImGuiWindowFlags_NoDecoration | ImGuiWindowFlags_NoMove))
                view.draw();
            ImGui::End();
            ImGui::Render();
            renderer.present(ImGui::GetDrawData());
        }
    }
}
