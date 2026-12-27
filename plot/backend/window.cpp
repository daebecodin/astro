/** @file
 * Own standalone UI contexts and draw the same plot layout to a window or PNG surface.
 */
#include "render.h"
#include "colors.h"
#include "sdl_renderer.h"

#include <imgui.h>
#include <fstream>
#include <SDL3/SDL.h>
#include <imgui_impl_sdlrenderer3.h>
#include <implot.h>
#include <implot3d.h>

namespace plots
{
    namespace
    {
        struct contexts
        {
            /// Create isolated GUI contexts for standalone display or export.
            contexts()
            {
                if (ImGui::GetCurrentContext() || ImPlot::GetCurrentContext() || ImPlot3D::GetCurrentContext())
                    throw std::logic_error("Use playback::draw inside an existing GUI");
                IMGUI_CHECKVERSION();
                ImGui::CreateContext();
                auto& io = ImGui::GetIO();
                io.IniFilename = nullptr;

                ImPlot::CreateContext();
                ImPlot3D::CreateContext();
            }

            /// Destroy plotting contexts before releasing the ImGui context.
            ~contexts()
            {
                ImPlot3D::DestroyContext();
                ImPlot::DestroyContext();
                ImGui::DestroyContext();
            }
        };

        /// Install the chosen font and window color in the standalone context.
        void configure(const config& settings)
        {
            auto& io = ImGui::GetIO();
            const auto& path = settings.font_path();
            if (path.empty()) io.Fonts->AddFontDefaultVector();
            else if (!std::ifstream(path, std::ios::binary) || !io.Fonts->AddFontFromFileTTF(path.c_str()))
                throw std::invalid_argument("Unable to load plot font: " + path);
            ImGui::GetStyle().Colors[ImGuiCol_WindowBg] = detail::rgba(settings.colors().window_color());
        }

        /// Draw one full-size layout with optional transparent backgrounds.
        void frame(playback& view, bool transparent = false)
        {
            ImGui::NewFrame();
            ImGui::SetNextWindowPos({0, 0});
            ImGui::SetNextWindowSize(ImGui::GetIO().DisplaySize);
            if (transparent) ImGui::SetNextWindowBgAlpha(0);
            if (ImGui::Begin("Plots", nullptr, ImGuiWindowFlags_NoDecoration | ImGuiWindowFlags_NoMove))
                view.draw(transparent);
            ImGui::End();
            ImGui::Render();
        }

        struct software_backend
        {
            /// Bind the SDL renderer to ImGui for offscreen rendering.
            explicit software_backend(SDL_Renderer* renderer)
            {
                if (!renderer || !ImGui_ImplSDLRenderer3_Init(renderer))
                    throw std::runtime_error(SDL_GetError());
            }
            /// Release ImGui textures before destroying the software renderer.
            ~software_backend() { ImGui_ImplSDLRenderer3_Shutdown(); }
        };
    }

    /// Display the supplied layout in a blocking standalone window.
    void show(matrix layout, config settings)
    {
        contexts gui;
        configure(settings);
        playback view(std::move(layout), settings);
        detail::sdl_renderer renderer;
        while (renderer.begin_frame())
        {
            frame(view);
            renderer.present(ImGui::GetDrawData());
        }
    }

    /// Render a PNG to the requested output directory without opening a window.
    void save(matrix layout, std::filesystem::path name, const std::filesystem::path& directory,
              image_options options)
    {
        const auto& [width, height, transparent, fraction, settings] = options;
        if (name.empty() || name.has_parent_path() || name == "." || name == "..")
            throw std::invalid_argument("Pass a filename and a separate output directory");
        if (!name.has_extension()) name += ".png";
        if (name.extension() != ".png" || width <= 0 || height <= 0)
            throw std::invalid_argument("Expected a PNG filename and positive dimensions");

        contexts gui;
        configure(settings);
        playback view(std::move(layout), settings);
        view.seek(fraction);
        ImGui::GetStyle().WindowBorderSize = 0;
        std::unique_ptr<SDL_Surface, decltype(&SDL_DestroySurface)> surface(
            SDL_CreateSurface(width, height, SDL_PIXELFORMAT_RGBA32), SDL_DestroySurface);
        if (!surface) throw std::runtime_error(SDL_GetError());
        std::unique_ptr<SDL_Renderer, decltype(&SDL_DestroyRenderer)> renderer(
            SDL_CreateSoftwareRenderer(surface.get()), SDL_DestroyRenderer);
        software_backend backend(renderer.get());
        ImGui::GetIO().DisplaySize = {static_cast<float>(width), static_cast<float>(height)};
        // The first pass resolves auto-fit and font texture uploads.
        for (int pass = 0; pass < 2; ++pass)
        {
            ImGui_ImplSDLRenderer3_NewFrame();
            frame(view, transparent);
            if (!SDL_SetRenderDrawColor(renderer.get(), 0, 0, 0, 0) || !SDL_RenderClear(renderer.get()))
                throw std::runtime_error(SDL_GetError());
            ImGui_ImplSDLRenderer3_RenderDrawData(ImGui::GetDrawData(), renderer.get());
            if (!SDL_RenderPresent(renderer.get())) throw std::runtime_error(SDL_GetError());
        }
        if (!directory.empty()) std::filesystem::create_directories(directory);
        if (!SDL_SavePNG(surface.get(), (directory / name).string().c_str()))
            throw std::runtime_error(SDL_GetError());
    }
}
