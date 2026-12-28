/* Check the size estimates and the error for a full disk. A real full disk would need its own volume. */
#include "astro.h"
#include "io.h"
#include "io/hdf5/disk_space.h"

#include <fstream>
#include <gtest/gtest.h>
#include <limits>
#include <random>
#include <string>

namespace
{
using namespace astro;
using namespace io::detail;

/** A path that no other test uses. */
std::filesystem::path unique_path()
{
    return std::filesystem::temp_directory_path() / ("astro-space-" + std::to_string(std::random_device{}()) + ".h5");
}

TEST(DiskSpace, PartialChunksCountInFull)
{
    static_assert(chunked_bytes(0, 0, 10, 8) == 0);
    static_assert(chunked_bytes(0, 1, 10, 8) == 80);
    static_assert(chunked_bytes(0, 10, 10, 8) == 80);
    static_assert(chunked_bytes(9, 11, 10, 8) == 160);
    static_assert(chunked_bytes(10, 20, 10, 8) == 80);
}

TEST(DiskSpace, KeepsTheReserveFree)
{
    EXPECT_NO_THROW(check_space("file.h5", 0, disk_reserve));
    EXPECT_NO_THROW(check_space("file.h5", 100, disk_reserve + 100));
    EXPECT_THROW(check_space("file.h5", 101, disk_reserve + 100), std::filesystem::filesystem_error);
    EXPECT_THROW(check_space("file.h5", 0, disk_reserve - 1), std::filesystem::filesystem_error);
    EXPECT_THROW(check_space("file.h5", unknown_space, disk_reserve), std::filesystem::filesystem_error);
}

TEST(DiskSpace, ErrorNamesTheFileAndBothSizes)
{
    try
    {
        check_space("orbit.h5", 2'000'000'000, 1'000'000'000);
        FAIL() << "Expected an error";
    }
    catch (const std::filesystem::filesystem_error &error)
    {
        const std::string message = error.what();
        EXPECT_EQ(error.code(), std::errc::no_space_on_device);
        EXPECT_EQ(error.path1(), "orbit.h5");
        EXPECT_TRUE(message.contains("2016.8 MB needed and 1000.0 MB free")) << message;
    }
}

/** HDF5 reports a missing folder better than a check of the free space could. */
TEST(DiskSpace, UnknownSpacePassesTheCheck)
{
    const auto missing = unique_path() / "folder" / "file.h5";
    EXPECT_EQ(free_space(missing), unknown_space);
    EXPECT_NO_THROW(check_new_file(missing, unknown_space - 2 * disk_reserve, true));
}

/** These system folders never have free space. libc++ reports that as an unknown amount. */
TEST(DiskSpace, FullDiskHasNoFreeSpace)
{
#if defined(__APPLE__)
    EXPECT_EQ(free_space("/dev/file.h5"), 0u);
#elif defined(__linux__)
    EXPECT_EQ(free_space("/proc/file.h5"), 0u);
#else
    GTEST_SKIP() << "No folder without free space is known on this system";
#endif
}

TEST(DiskSpace, OverwritingReleasesTheOldFile)
{
    const auto path = unique_path();
    std::ofstream(path).close();
    /* Other programs change the free space during the test, so the margin must be large. This file has a
     * size but no contents, so it does not use the disk. */
    constexpr std::uintmax_t size = 1'000'000'000;
    std::filesystem::resize_file(path, size);
    ASSERT_EQ(existing_size(path), size);
    /* Between the two limits, only the space of the old file makes the new one fit. */
    const auto bytes = free_space(path) - 2 * disk_reserve + size / 2;
    EXPECT_THROW(check_new_file(path, bytes, false), std::filesystem::filesystem_error);
    EXPECT_NO_THROW(check_new_file(path, bytes, true));
    std::filesystem::remove(path);
}

/** The estimate must match what HDF5 allocates, including chunks that are only partly filled. */
TEST(DiskSpace, RecordingSizeMatchesTheFile)
{
    const auto path = unique_path();
    for (const bool velocities : {true, false})
    {
        auto sim = make_sim(presets::binary(), adaptive::dopri54(.01));
        const auto history = sim.run(20, {.save_velocities = velocities, .diagnostics = {.save_every = 1}});
        io::hdf5(path).write(history, {.overwrite = true});

        const HighFive::File file(path.string());
        std::uintmax_t stored = 0;
        const auto add = [&](const std::string &name) { stored += file.getDataSet(name).getStorageSize(); };
        add("trajectory/time");
        for (const std::string axis : {"x", "y", "z"})
        {
            add("trajectory/position/" + axis);
            if (velocities)
            {
                add("trajectory/velocity/" + axis);
            }
        }
        for (const auto &column : file.getGroup("diagnostics").listObjectNames())
        {
            add("diagnostics/" + column);
        }
        const auto settings = settings_bytes(*history.metadata()->settings);
        EXPECT_EQ(recording_bytes(history), stored + settings);
    }
    std::filesystem::remove(path);
}

/** Large systems store long lists of names, which HDF5 keeps apart from the other columns. */
TEST(DiskSpace, SettingsSizeCoversLargeSystems)
{
    const auto path = unique_path();
    particle::particle_batch<double> bodies;
    constexpr int count = 20'000;
    for (int i = 0; i < count; ++i)
    {
        bodies.add({"particle number " + std::to_string(i), 1});
    }
    io::hdf5(path).write(bodies);
    const auto settings = settings_bytes(*io::hdf5_reader<double>(path).metadata()->settings);
    const auto actual = existing_size(path) - frames_bytes<double>(1, count, true);
    EXPECT_GE(settings, actual);
    EXPECT_LE(settings, 2 * actual);
    std::filesystem::remove(path);
}
} // namespace
