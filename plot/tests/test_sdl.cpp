#include "backend/sdl_renderer.h"
#include "render.h"

#include <SDL3/SDL.h>
#include <gtest/gtest.h>
#include <imgui.h>
#include <implot.h>
#include <implot3d.h>

namespace
{
    class SDLWindow : public testing::Test
    {
        void SetUp() override
        {
            ImGui::CreateContext();
            ImGui::GetIO().IniFilename = nullptr;
            ImGui::GetIO().Fonts->AddFontDefaultVector();
            ImPlot::CreateContext();
            ImPlot3D::CreateContext();
        }

        void TearDown() override
        {
            ImPlot3D::DestroyContext();
            ImPlot::DestroyContext();
            ImGui::DestroyContext();
        }
    };

    TEST_F(SDLWindow, DrawResizeCloseAndReopen)
    {
        const double t[]{0, .5, 1}, x[]{0, 1, 2}, y[]{1, 0, 1};
        const plots::series time("Time", t, "s");
        const plots::series a("A", x, "m"), b("B", y, "m");
        auto curve = plots::figure::d2().line(time, plots::group("Position", {a, b})).fit();
        auto path = plots::figure::d3().line("Path", x, y, t).equal();
        plots::playback view(plots::pane::grid(1, 2, {curve, path}));
        for (int pass = 0; pass < 2; ++pass)
        {
            plots::detail::sdl_renderer renderer;
            int count{};
            auto windows = SDL_GetWindows(&count);
            ASSERT_EQ(count, 1);
            auto* window = windows[0];
            SDL_free(windows);
            for (int width : {840, 720})
            {
                ASSERT_TRUE(SDL_SetWindowSize(window, width, 480)) << SDL_GetError();
                ASSERT_TRUE(renderer.begin_frame());
                ImGui::NewFrame();
                ImGui::SetNextWindowSize(ImGui::GetIO().DisplaySize);
                ImGui::Begin("Plots");
                view.draw();
                ImGui::End();
                ImGui::Render();
                ASSERT_GT(ImGui::GetDrawData()->TotalVtxCount, 100);
                renderer.present(ImGui::GetDrawData());
            }
            SDL_Event close{};
            close.type = SDL_EVENT_WINDOW_CLOSE_REQUESTED;
            close.window.windowID = SDL_GetWindowID(window);
            ASSERT_TRUE(SDL_PushEvent(&close));
            EXPECT_FALSE(renderer.begin_frame());
        }
    }
}
