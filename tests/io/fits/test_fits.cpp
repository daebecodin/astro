/* Load and save particles and trajectories as FITS files. */
#include "astro.h"
#include "io.h"
#include "tests/io/round_trips.h"

#include <cstdint>
#include <filesystem>
#include <fstream>
#include <functional>
#include <gtest/gtest.h>
#include <random>
#include <sstream>
#include <string>
#include <vector>

#if __has_include(<sys/resource.h>)
#include <csignal>
#include <sys/resource.h>
#endif

/* Most tests use double. This builds loading for float as well. */
template astro::nbody::initial_conditions<float> io::fits::load<float>(const astro::unit_system &,
                                                                       io::load_options) const;

namespace
{
using namespace astro;
using namespace round_trips;
using io::detail::fits_column;
using io::detail::fits_file;
using particle::particle_batch;

class FitsTest : public ::testing::Test
{
  protected:
    std::filesystem::path path =
        std::filesystem::temp_directory_path() / ("astro-fits-" + std::to_string(std::random_device{}()) + ".fits");
    const std::filesystem::path partial_path = io::detail::partial_path(path);
    const io::fits file{path};

    void TearDown() override
    {
        std::filesystem::remove(path);
        std::filesystem::remove(partial_path);
    }

    /** Fill a file with EleFits alone, like another program would. */
    void create(const std::function<void(Euclid::Fits::MefFile &)> &fill) const
    {
        std::filesystem::remove(path);
        auto other = fits_file::create(path);
        fill(other.get());
        other.close();
    }

    /** Change one table of an existing file. */
    void edit(const char *table, const std::function<void(const Euclid::Fits::BintableColumns &)> &change) const
    {
        Euclid::Fits::MefFile other(path.string(), Euclid::Fits::FileMode::Edit);
        change(other.find<Euclid::Fits::BintableHdu>(table).columns());
    }
};

template <class R> class FitsRoundTrip : public FitsTest
{
};
using Reals = ::testing::Types<float, double>;
TYPED_TEST_SUITE(FitsRoundTrip, Reals);

TYPED_TEST(FitsRoundTrip, ReturnsTheSameParticles)
{
    check_particles<TypeParam>(this->file);
}

TYPED_TEST(FitsRoundTrip, ReturnsTheSameTrajectory)
{
    check_trajectories<TypeParam>(this->file, [](const auto &, const auto &) {});
}

TEST_F(FitsTest, RestartsFromAnyFrame)
{
    (void)check_restarts(file);

    /* A file of particles holds a single state. */
    const auto bodies = presets::binary({"A", solar_masses(1)}, {"B", solar_masses(1)}, {.semi_major_axis = au(2)},
                                        units::astronomical);
    file.write(bodies, {.overwrite = true});
    expect_same(file.load({.index = 0}).particles, bodies);
    EXPECT_THROW((void)file.load({.index = 1}), std::out_of_range);
    EXPECT_NEAR(file.load(units::si).particles.masses()[0] / kilograms(solar_masses(1)).value(), 1, 1e-14);
    std::ostringstream from_file, from_memory;
    io::print(file, {.output = &from_file});
    io::print(bodies, {.output = &from_memory});
    EXPECT_EQ(from_file.str(), from_memory.str());
}

TEST_F(FitsTest, RunsOnceAndRecognizesTheResult)
{
    check_runs(file);
    EXPECT_FALSE(std::filesystem::exists(partial_path));
}

/** Frames are written in batches of up to 4,096, so a long run needs several of them. */
TEST_F(FitsTest, JoinsManyBatches)
{
    const auto sim = make_sim(presets::binary({" A", .5}, {"", .5}), fixed::leapfrog(.01));
    file.run(sim, {.duration = 100, .sampling = {.diagnostics = {.save_every = 7}}});
    auto same = sim;
    const auto expected = same.run(100, {.diagnostics = {.save_every = 7}});
    ASSERT_GT(expected.frame_count(), 2 * settings::max_batch_rows);
    expect_same_run(file.read(), expected);
    EXPECT_EQ(file.load({.index = 9000}).epoch, expected.time(9000));

    /* A program that is killed leaves what the system has at that moment. All frames in it must be complete. */
    auto killed = sim;
    auto plan = io::detail::plan_run(sim, 100, {.diagnostics = {.save_every = 7}});
    std::filesystem::remove(path);
    io::detail::fits_writer<double> writer(path, plan.settings);
    killed.record(100, plan.capture, writer, plan.endpoint);
    std::filesystem::copy_file(path, partial_path);
    writer.close();
    const auto rest = io::fits(partial_path).read();
    EXPECT_TRUE(rest.metadata()->interrupted);
    ASSERT_EQ(rest.frame_count(), 2 * settings::max_batch_rows);
    for (std::size_t frame = 0; frame < rest.frame_count(); ++frame)
    {
        ASSERT_EQ(rest.time(frame), expected.time(frame)) << frame;
        ASSERT_EQ(rest.position(frame, {1}), expected.position(frame, {1})) << frame;
        ASSERT_EQ(rest.velocity(frame, {0}), expected.velocity(frame, {0})) << frame;
    }
}

TEST_F(FitsTest, ReadsFilesFromOtherPrograms)
{
    const std::vector<std::int32_t> ids{4, 2};
    const std::vector<std::string> names{"Earth", "Moon"};
    const Euclid::Fits::ColumnInfo<std::string> full("NAME", "", 5); /* Astropy leaves no space either. */
    const std::vector<float> masses{1, .0123f};
    const std::vector<double> x{1, 1.0026}, y{0, 0}, vx{0, .001};
    create([&](auto &other) {
        const auto &columns = other.append_bintable("PARTICLES", {}, fits_column("ID", "", 1, ids)).columns();
        columns.append(Euclid::Fits::make_column(full, 2L, names.data()));
        columns.append(fits_column("MASS", "Mearth", 1, masses));
        columns.append(fits_column("X", "AU", 1, x));
        columns.append(fits_column("Y", "lyr", 1, y));
        columns.append(fits_column("Z", "km", 1, y));
        columns.append(fits_column("VX", "AU d-1", 1, vx));
        columns.append(fits_column("VY", "km/s", 1, y));
        columns.append(fits_column("VZ", "km s-1", 1, y));
    });
    const auto bodies = file.load().particles;
    EXPECT_EQ(bodies.units(), (unit_system{units::au, units::earth_mass, units::day}));
    EXPECT_EQ(bodies.names()[0], "Moon") << "A batch is ordered by ID";
    EXPECT_EQ(bodies.names()[1], "Earth");
    EXPECT_EQ(bodies.initial_state().vel.at(0).x, .001);
    EXPECT_DOUBLE_EQ(file.load(units::astronomical).particles.initial_state().vel.at(0).x,
                     units::astronomical.convert(au(.001) / days(1.)));
}

/** Other programs can save our files again, with small letters and the columns in another order. */
TEST_F(FitsTest, FindsColumnsByName)
{
    const auto history = make_sim(presets::binary(), fixed::leapfrog(.1)).run(1);
    file.write(history);
    edit("TRAJECTORY", [](const Euclid::Fits::BintableColumns &columns) {
        const auto times = columns.read<double>("TIME").container();
        columns.remove("TIME");
        columns.append(fits_column("time", "", 1, times));
        columns.update_name(std::string("X"), "x");
    });
    expect_same_run(file.read(), history);
}

/** The settings are in the same file as the frames. Without them, no call accepts the trajectory. */
TEST_F(FitsTest, NeedsTheSettingsOfATrajectory)
{
    const auto sim = make_sim(presets::binary(), fixed::leapfrog(.1));
    file.write(sim.system().particles());
    nbody::trajectory<> frames(sim.system().particles().ids(), true);
    frames.append(0, sim.state());
    EXPECT_THROW(file.write(frames, {.overwrite = true}), std::invalid_argument);
    EXPECT_EQ(file.load(units::normalized()).particles.size(), 2u) << "The previous file stays";

    const std::vector<std::uint64_t> ids{0, 1};
    const std::vector<double> time{0}, positions{1, 2};
    create([&](auto &other) {
        other.append_bintable("PARTICLES", {}, fits_column("ID", "", 1, ids));
        const auto &columns = other.append_bintable("TRAJECTORY", {}, fits_column("TIME", "s", 1, time)).columns();
        for (const auto *axis : {"X", "Y", "Z"})
        {
            columns.append(fits_column(axis, "m", 2, positions));
        }
    });
    std::ostringstream out;
    const std::vector<std::function<void()>> calls{
        [&] { (void)file.read(); }, [&] { (void)file.load(); }, [&] { file.run(sim, {.duration = 1}); },
        [&] { io::print(file, {.output = &out}); }, [&] { io::print(file, {.index = 0, .format = {.output = &out}}); }};
    for (const auto &call : calls)
    {
        const auto problem = common::capture_failure(call).value_or("accepted");
        EXPECT_TRUE(problem.contains("has no table 'RUN'")) << problem;
    }
    EXPECT_EQ(out.str(), "");
}

/** CFITSIO gives brackets, plus signs and exclamation marks in a path a meaning of their own. */
TEST_F(FitsTest, TakesPathsLiterally)
{
    const auto folder = std::filesystem::path(path).replace_extension();
    std::filesystem::create_directory(folder);
    const auto sim = make_sim(presets::binary(), fixed::leapfrog(.1));
    for (const auto *name :
         {"orbit (1).fits", "orbit[2].fits", "orbit{3}.fits", "orbit+1", "!orbit.fits", "orbit.fits.gz"})
    {
        const io::fits special(folder / name);
        special.run(sim, {.duration = 1});
        EXPECT_NO_THROW(special.run(sim, {.duration = 1})) << name;
        EXPECT_EQ(special.read().frame_count(), 11u) << name;
        EXPECT_TRUE(std::filesystem::remove(folder / name)) << name;
        EXPECT_TRUE(std::filesystem::is_empty(folder)) << name;
    }
    const io::fits compressed(folder / "orbit (1).fits.gz");
    EXPECT_THROW(compressed.write(presets::binary()), std::invalid_argument) << "It could not be compressed";
    EXPECT_TRUE(std::filesystem::is_empty(folder));
    std::filesystem::remove(folder);
}

/** Other programs know the units by their FITS names, and write ratios in several ways. */
TEST_F(FitsTest, TranslatesUnits)
{
    using io::detail::from_fits_unit;
    using io::detail::to_fits_unit;
    for (const auto unit : {"Msun", "ly", "day", "AU/day", "ly/yr", "km/s", "Mearth", ""})
    {
        EXPECT_EQ(from_fits_unit(to_fits_unit(unit)), unit);
    }
    EXPECT_EQ(to_fits_unit("ly/day"), "lyr/d");
    EXPECT_EQ(from_fits_unit("km3 s-2"), "km3/s2");
    EXPECT_EQ(from_fits_unit("lyr d-1"), "ly/day");

    /* A file names all of its units or none. */
    const auto labels = [&](const unit_system &units) {
        file.write(demanding_batch<double>(units), {.overwrite = true});
        return io::detail::fits_table(fits_file::open(path), "PARTICLES").labels();
    };
    using texts = std::vector<std::string>;
    EXPECT_EQ(labels({units::light_year, units::solar_mass, units::day}),
              (texts{"id", "name", "mass [Msun]", "radius [ly]", "x [ly]", "y [ly]", "z [ly]", "vx [ly/day]",
                     "vy [ly/day]", "vz [ly/day]"}));
    EXPECT_EQ(labels(units::custom(au(1), solar_masses(2), years(1))),
              (texts{"id", "name", "mass", "radius", "x", "y", "z", "vx", "vy", "vz"}));
}

/** A damaged or foreign file must say what is wrong. */
TEST_F(FitsTest, NamesTheProblem)
{
    const auto problem = [&] { return common::capture_failure([&] { (void)file.read(); }).value_or("accepted"); };
    EXPECT_THROW((void)file.read(), std::filesystem::filesystem_error);
    std::ofstream(path) << "SIMPLE text";
    EXPECT_TRUE(problem().contains("is not a FITS file")) << problem();
    EXPECT_THROW(file.write(presets::binary()), std::filesystem::filesystem_error) << "Existing files stay";

    file.write(presets::binary(), {.overwrite = true});
    EXPECT_TRUE(problem().contains("has no table 'TRAJECTORY'")) << problem();

    const auto sim = make_sim(presets::binary(), adaptive::dopri54({.dt = .1, .rtol = 1e-8}));
    const auto after = [&](const char *table, const auto &change) {
        file.run(sim, {.duration = 1, .sampling = {.diagnostics = {.save_every = 1}}, .overwrite = true});
        edit(table, change);
        return problem();
    };
    const std::vector<std::uint64_t> two{2};
    const std::vector<std::uint8_t> flag{2};
    const std::vector<double> infinite{std::numeric_limits<double>::infinity()};
    using columns = Euclid::Fits::BintableColumns;
    EXPECT_TRUE(after("RUN", [&](const columns &run) {
                    run.write(fits_column("FORMAT_VERSION", "", 1, two));
                }).contains("Unsupported version"));
    EXPECT_TRUE(after("RUN", [&](const columns &run) {
                    run.write(fits_column("STATISTICS_SAMPLES", "", 1, two));
                }).contains("Metadata does not match"));
    EXPECT_TRUE(after("RUN", [&](const columns &run) {
                    run.write(fits_column("RECORDING_FINAL", "", 1, flag));
                }).contains("Invalid recording flag"));
    EXPECT_TRUE(
        after("RUN", [&](const columns &run) { run.remove("SOLVER_RTOL"); }).contains("Missing setting 'SOLVER_RTOL'"));
    EXPECT_TRUE(after("PARTICLES", [&](const columns &all) {
                    all.write(fits_column("MASS", "", 1, infinite));
                }).contains("table PARTICLES, row 1, column 'mass': The value is not a finite number"));
    const std::vector<double> narrow(sim.system().particles().size() / 2);
    const std::vector<std::int32_t> whole{1, 2};
    const auto replace = [&](const char *name, const auto &column) {
        return after(name, [&](const columns &all) {
            all.remove(column.info().name);
            all.append(column);
        });
    };
    EXPECT_TRUE(replace("TRAJECTORY", fits_column("Z", "", 1, narrow)).contains("Expected 2 numbers in each row"));
    EXPECT_TRUE(replace("TRAJECTORY", fits_column("Z", "", 2, whole)).contains("Expected floating-point numbers"));
    EXPECT_NE(replace("PARTICLES", fits_column("ID", "", 1, std::vector<std::uint64_t>{1, 1})), "accepted");
    std::ostringstream out;
    EXPECT_THROW(io::print(file, {.index = 0, .format = {.output = &out}}), std::invalid_argument) << "Same ID twice";
    EXPECT_TRUE(after("DIAGNOSTICS", [&](const columns &steps) { steps.remove("TIMESTEP"); }) != "accepted");

    /* Reading doubles as floats could merge two times. The other direction is exact. */
    file.run(sim, {.duration = 1, .overwrite = true});
    EXPECT_THROW((void)file.read<float>(), std::invalid_argument);
}

/** A run that fails after a step keeps its frames, and the finished file stays. */
TEST_F(FitsTest, KeepsTheResultsOfAFailedRun)
{
    particle_batch<> colliding(units::normalized());
    colliding.add({"A", 1, 0, {-1, 0, 0}, {1, 0, 0}});
    colliding.add({"B", 1, 0, {1, 0, 0}, {-1, 0, 0}});
    file.run(make_sim(presets::binary(), fixed::leapfrog(.1)), {.duration = 1});
    EXPECT_THROW(file.run(make_sim(colliding, fixed::euler(1)),
                          {.duration = 5, .sampling = {.diagnostics = {.save_every = 1}}, .overwrite = true}),
                 std::domain_error);
    EXPECT_EQ(file.read().frame_count(), 11u);
    const auto partial = io::fits(partial_path).read();
    EXPECT_EQ(partial.frame_count(), 2u);
    EXPECT_EQ(partial.diagnostics().times.size(), 1u);
    EXPECT_TRUE(partial.metadata()->interrupted);
}

#ifdef RLIMIT_FSIZE
/** A limit on the file size works like a full disk. Without care, EleFits would end the program here. */
TEST_F(FitsTest, SurvivesAFailedWrite)
{
    const auto history = make_sim(presets::binary(), fixed::leapfrog(.001)).run(20);
    rlimit limit{};
    ASSERT_EQ(getrlimit(RLIMIT_FSIZE, &limit), 0);
    const auto previous = std::signal(SIGXFSZ, SIG_IGN);
    for (const rlim_t size : {4000, 500'000, 2'000'000})
    {
        const rlimit small{size, limit.rlim_max};
        ASSERT_EQ(setrlimit(RLIMIT_FSIZE, &small), 0);
        std::error_code error;
        try
        {
            file.write(history);
        }
        catch (const std::filesystem::filesystem_error &failure)
        {
            error = failure.code();
        }
        setrlimit(RLIMIT_FSIZE, &limit);
        EXPECT_EQ(error, std::errc::file_too_large) << size;
        EXPECT_FALSE(file.exists() || std::filesystem::exists(partial_path));
    }
    std::signal(SIGXFSZ, previous);
}
#endif
} // namespace
