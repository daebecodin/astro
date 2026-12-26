#include "sdl_renderer.h"

#include <SDL3/SDL.h>
#include <imgui_impl_sdl3.h>
#include <imgui_impl_sdlrenderer3.h>
#include <stdexcept>
#include <string>

namespace plots::detail
{
    namespace
    {
        void check(bool ok, const char* operation)
        {
            if (!ok)
                throw std::runtime_error(std::string(operation) + " failed: " + SDL_GetError());
        }
    }

    sdl_renderer::sdl_renderer()
    {
        check(SDL_InitSubSystem(SDL_INIT_VIDEO), "SDL video initialization");
        try
        {
            constexpr auto flags = SDL_WINDOW_RESIZABLE | SDL_WINDOW_HIGH_PIXEL_DENSITY;
            window_ = SDL_CreateWindow("Plots", 1100, 720, flags);
            check(window_ != nullptr, "Plot window creation");
            renderer_ = SDL_CreateRenderer(window_, nullptr);
            check(renderer_ != nullptr, "SDL renderer creation");
            SDL_SetRenderVSync(renderer_, 1);
            platform_ready_ = ImGui_ImplSDL3_InitForSDLRenderer(window_, renderer_);
            check(platform_ready_, "ImGui SDL3 platform initialization");
            renderer_ready_ = ImGui_ImplSDLRenderer3_Init(renderer_);
            check(renderer_ready_, "ImGui SDL3 renderer initialization");
        }
        catch (...)
        {
            close();
            throw;
        }
    }

    sdl_renderer::~sdl_renderer()
    {
        close();
    }

    void sdl_renderer::close() noexcept
    {
        if (renderer_ready_) ImGui_ImplSDLRenderer3_Shutdown();
        if (platform_ready_) ImGui_ImplSDL3_Shutdown();
        if (renderer_) SDL_DestroyRenderer(renderer_);
        if (window_) SDL_DestroyWindow(window_);
        SDL_QuitSubSystem(SDL_INIT_VIDEO);
    }

    bool sdl_renderer::begin_frame()
    {
        for (;;)
        {
            SDL_Event event;
            while (SDL_PollEvent(&event))
            {
                ImGui_ImplSDL3_ProcessEvent(&event);
                const bool closed = event.type == SDL_EVENT_WINDOW_CLOSE_REQUESTED &&
                                    SDL_GetWindowFromEvent(&event) == window_;
                if (event.type == SDL_EVENT_QUIT || closed) return false;
            }
            if (!(SDL_GetWindowFlags(window_) & SDL_WINDOW_MINIMIZED)) break;
            SDL_Delay(20);
        }
        ImGui_ImplSDLRenderer3_NewFrame();
        ImGui_ImplSDL3_NewFrame();
        return true;
    }

    void sdl_renderer::present(ImDrawData* data)
    {
        const auto& [scale_x, scale_y] = data->FramebufferScale;
        check(SDL_SetRenderScale(renderer_, scale_x, scale_y), "Framebuffer scaling");
        check(SDL_RenderClear(renderer_), "Clearing plot window");
        ImGui_ImplSDLRenderer3_RenderDrawData(data, renderer_);
        check(SDL_RenderPresent(renderer_), "Presenting plot window");
    }
}
