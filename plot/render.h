/** @file
 * Manage independent camera and visibility state for figures sharing one playback clock.
 */
#pragma once

#include "figure.h"
#include <filesystem>

namespace plots
{
    namespace detail
    {
        /** Reused for generated segments and subsampled marker coordinates. */
        struct batch
        {
            std::vector<double> x, y, z;
            std::vector<std::uint32_t> colors, fills, edges;
            std::vector<float> sizes;

            /// Reset scratch lengths without releasing renderer allocations.
            void clear()
            {
                x.clear();
                y.clear();
                z.clear();
                colors.clear();
                fills.clear();
                edges.clear();
                sizes.clear();
            }
        };

        struct axis_link
        {
            limits range;
            bool locked;
        };

        using linked_axes = std::array<std::optional<axis_link>, 2>;
        using legend_entry = std::vector<std::pair<std::size_t, std::size_t>>;
        using legend_rows = std::vector<legend_entry>;

        struct camera
        {
            view angles;
            bool manual_zoom{};
        };

        struct projected_note
        {
            std::size_t index;
            float x, y;
        };

        using box_bounds = std::array<limits, 3>;
        struct figure_cache
        {
            axis scale;
            std::vector<std::vector<std::uint32_t>> samples;
            std::vector<bool> hidden;
            camera orientation;
            std::vector<projected_note> labels{};
            box_bounds extent{};
        };
    }

    /** A matrix with a shared playback clock. draw() borrows active ImGui and plot contexts. */
    class playback
    {
        public:
            /// Own the layout and initialize per-pane state for one playback session.
            explicit playback(matrix layout, config settings = {});
            /// Submit one frame to the active host context and optionally omit background fills.
            void draw(bool transparent = false);
            /// Pause at a normalized position between the first and last sample.
            void seek(double fraction)
            {
                if (!detail::unit_interval(fraction))
                    throw std::invalid_argument("Playback fraction must be in [0,1]");
                playing_ = false;
                elapsed_ = fraction * duration_;
            }

        private:
            matrix layout_;
            config settings_;
            std::optional<matrix> original_;
            config defaults_;
            int selected_{};
            unsigned generation_{};
            /// Edit playback and pane settings in the built-in research interface.
            void controls();
            /// Prepare per-pane caches, shared navigation and legend membership.
            void initialize();
            std::vector<detail::figure_cache> figures_;
            std::vector<detail::legend_rows> legends_;
            detail::linked_axes links_;
            detail::batch scratch_;
            double duration_{};
            double elapsed_{};
            bool playing_{true};
    };

    /** Blocking standalone window. Call on the main thread outside an existing GUI host. */
    void show(matrix layout, config settings = {});
    /// Display the supplied layout in a blocking standalone window.
    inline void show(figure fig, config settings = {})
    {
        matrix layout(1, 1);
        layout.add(std::move(fig));
        show(std::move(layout), settings);
    }

    struct image_options
    {
        int width = 1600, height = 1000;
        bool transparent = false;
        double fraction = 1;
        config settings{};
    };

    /** Render a PNG offscreen. The filename is relative to the supplied directory. */
    void save(matrix layout, std::filesystem::path name, const std::filesystem::path& directory,
              image_options options = {});

    /// Render a PNG to the requested output directory without opening a window.
    inline void save(figure fig, std::filesystem::path name, const std::filesystem::path& directory,
                     image_options options = {})
    {
        matrix layout(1, 1);
        layout.add(std::move(fig));
        save(std::move(layout), std::move(name), directory, std::move(options));
    }
}
