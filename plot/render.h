#pragma once

#include "plot.h"

namespace plots
{
    /** A pane with a shared playback clock. draw() borrows active ImGui and plot contexts. */
    class playback
    {
        public:
            explicit playback(pane layout);
            void draw();

        private:
            pane layout_;
            double duration_{};
            double elapsed_{};
            bool playing_{true};
    };

    /** Blocking standalone window. Call on the main thread outside an existing GUI host. */
    void show(pane layout);
    inline void show(figure fig) { show(pane::grid(1, 1, {std::move(fig)})); }
}
