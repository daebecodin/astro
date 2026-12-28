#include <EleFits/MefFile.h>
#include <gtest/gtest.h>

#include <cstdint>
#include <filesystem>
#include <limits>
#include <random>
#include <string>
#include <vector>

namespace
{
namespace fits = Euclid::Fits;

/**
 * Use the library as the trajectory files will: exact tables, IDs, names and rows added in batches.
 *
 * Without the patch, Clang 23 crashes here when the new file is closed.
 */
TEST(EleFitsTest, AppendsAndReadsExactRows)
{
    const auto name = "astro-" + std::to_string(std::random_device{}()) + ".fits";
    const auto path = std::filesystem::temp_directory_path() / name;
    constexpr long particles = 2;
    const std::vector<double> times{0, 1. / 3};
    const std::vector<double> x{.1, -1e-300, std::numeric_limits<double>::max(), 2. / 3};
    const std::vector<std::int64_t> ids{7, std::int64_t{1} << 62};
    const std::vector<std::string> names{"Sun", "Alpha Centauri"};
    constexpr long longest_name = 15;
    {
        fits::MefFile file(path.string(), fits::FileMode::Create);
        file.append_bintable(
            "PARTICLES", {}, fits::make_column(fits::ColumnInfo<std::int64_t>("ID"), particles, ids.data()),
            fits::make_column(fits::ColumnInfo<std::string>("NAME", "", longest_name), particles, names.data()));

        const fits::ColumnInfo<double> time_info("TIME", "yr"), x_info("X", "AU", particles);
        const auto &rows = file.append_bintable_header("TRAJECTORY", {}, time_info, x_info).columns();
        for (long row = 0; row < std::ssize(times); ++row)
        {
            rows.write_n_segments(fits::FileMemSegments(row), fits::make_column(time_info, 1L, times.data() + row),
                                  fits::make_column(x_info, 1L, x.data() + row * particles));
        }
    }
    {
        fits::MefFile file(path.string(), fits::FileMode::Read);
        const auto &bodies = file.find<fits::BintableHdu>("PARTICLES").columns();
        EXPECT_EQ(bodies.read<std::int64_t>("ID").container(), ids);
        EXPECT_EQ(bodies.read<std::string>("NAME").container(), names);

        const auto &rows = file.find<fits::BintableHdu>("TRAJECTORY").columns();
        EXPECT_EQ(rows.read<double>("TIME").container(), times);
        EXPECT_EQ(rows.read<double>("X").container(), x);
        EXPECT_EQ(rows.read_info<double>("X").unit, "AU");
    }
    EXPECT_TRUE(std::filesystem::remove(path));
}
} // namespace
