#include "render.h"
#include <gtest/gtest.h>
#include <imgui.h>
#include <implot.h>
#include <implot3d.h>

TEST(Render, MixedGridResizesAndReopens)
{
    const double t[]{0, .1, 1}, x[]{1, 2, 3}, y[]{-1, 3, 1};
    const plots::series time("Time", t, "s");
    const plots::series first("First", x, "m"), second("Second", y, "m");
    auto a = plots::figure::d2().line(time, plots::group("Position", {first, second}))
                                 .animate(time).ylim(-2, 4);
    auto c = plots::figure::d2().line("Positive", x, x).loglog().xlim(.1, 10);
    auto d = plots::figure::d3().line("Height", t, y, x).zlabel("Height").logz().fit();
    auto b = plots::figure::d3().line("b", x, y, t).animate(t).focus("b", 2).equal();
    for (int pass = 0; pass < 2; ++pass)
    {
        ImGui::CreateContext();
        ImPlot::CreateContext();
        ImPlot3D::CreateContext();
        auto& io = ImGui::GetIO();
        io.IniFilename = nullptr;
        ImGui::GetIO().Fonts->AddFontDefaultVector();
        unsigned char* pixels;
        int w, h;
        io.Fonts->GetTexDataAsRGBA32(&pixels, &w, &h);

        plots::playback view(plots::pane::grid(2, 2, {a, b, c, d}));
        for (float width : {900.f, 720.f, 1100.f})
        {
            io.DisplaySize = {width, 480};
            io.DeltaTime = 1.f;
            ImGui::NewFrame();
            ImGui::SetNextWindowPos({0, 0});
            ImGui::SetNextWindowSize(io.DisplaySize);
            ImGui::Begin("Test");
            view.draw();
            ImGui::End();
            ImGui::Render();
            EXPECT_GT(ImGui::GetDrawData()->TotalVtxCount, 100);
        }
        ImPlot3D::DestroyContext();
        ImPlot::DestroyContext();
        ImGui::DestroyContext();
    }
}
