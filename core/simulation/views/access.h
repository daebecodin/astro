#pragma once

namespace astro::analysis
{
    template<typename Source> class analysis_view;
}

namespace astro
{
    /** Borrow lvalues only. A temporary simulation or trajectory cannot outlive its view. */
    [[nodiscard]] auto physical(auto& source) -> decltype(source.physical())
    {
        return source.physical();
    }

    [[nodiscard]] auto try_physical(auto& source) -> decltype(source.try_physical())
    {
        return source.try_physical();
    }
}
