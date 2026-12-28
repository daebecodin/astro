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

    /* This name would come back without its space, and the run would look like another one. */
    EXPECT_THROW(
        file.run(make_sim(presets::binary({"A ", .5}, {"B", .5}), fixed::rk4(.1)), {.duration = 1, .overwrite = true}),
        std::invalid_argument);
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

    /* A trajectory without settings has no step data and no units either. */
    nbody::trajectory<> frames(expected.ids(), false);
    frames.append(1, same.state());
    file.write(frames, {.overwrite = true});
    expect_same_frames(file.read(), frames);
    EXPECT_FALSE(file.read().metadata());
    EXPECT_THROW((void)file.load(), std::invalid_argument);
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

    /* A trajectory: two times with a list for each axis. */
    const std::vector<double> times{0, 86400};
    const std::vector<double> positions{1, 2, 3, 4};
    const auto fill = [&](const char *y_unit, std::size_t width) {
        create([&](auto &other) {
            other.append_bintable("PARTICLES", {}, fits_column("ID", "", 1, ids));
            const auto &columns =
                other.append_bintable("TRAJECTORY", {}, fits_column("X", "km", 2, positions)).columns();
            columns.append(fits_column("TIME", "s", 1, times)); /* The order of the columns does not matter. */
            columns.append(fits_column("Y", y_unit, 2, positions));
            columns.append(fits_column("Z", "km", width, std::vector<double>(2 * width)));
        });
    };
    fill("m", 2);
    const auto history = file.read();
    EXPECT_EQ(history.time(1), 86400);
    EXPECT_EQ(history.units().length.meters, units::kilometer.meters);
    EXPECT_EQ(history.position(1, {4}).x, 3);
    EXPECT_DOUBLE_EQ(history.position(1, {2}).y, .004);
    EXPECT_FALSE(history.has_velocities());

    /* Names of columns mean the same in small letters, which many Python programs use. */
    edit("TRAJECTORY", [](const auto &columns) {
        for (const auto *name : {"time", "x", "y", "z"})
        {
            columns.update_name(io::detail::fits_name(name), name);
        }
    });
    expect_same_frames(file.read(), history);

    /* A trajectory without settings keeps its units. */
    file.write(history, {.overwrite = true});
    EXPECT_EQ(file.read().units().length.meters, units::kilometer.meters);
    expect_same_frames(file.read(), history);

    const auto problem = [&] { return common::capture_failure([&] { (void)file.read(); }).value_or("accepted"); };
    fill("", 2);
    EXPECT_TRUE(problem().contains("table TRAJECTORY, column 'y': The column names no unit")) << problem();
    fill("solMass", 2);
    EXPECT_TRUE(problem().contains("column 'y [Msun]': Unknown unit 'Msun'")) << problem();
    fill("m", 3);
    EXPECT_TRUE(problem().contains("Expected 2 numbers in each row")) << problem();
    const auto with_column = [&](const auto &column) {
        fill("m", 2);
        edit("TRAJECTORY", [&](const auto &columns) {
            if (columns.has(column.info().name))
            {
                columns.remove(column.info().name);
            }
            columns.append(column);
        });
        return problem();
    };
    EXPECT_TRUE(with_column(fits_column("W", "m", 2, positions)).contains("Unknown column 'w [m]'")) << problem();
    EXPECT_TRUE(with_column(fits_column("Z", "km", 2, std::vector<std::int32_t>(4)))
                    .contains("column 'z [km]': Expected floating-point numbers"))
        << problem();

    /* Every particle needs its own ID, even if only one frame is read. */
    fill("m", 2);
    edit("PARTICLES", [](const auto &columns) { columns.write(fits_column("ID", "", 1, std::vector{4, 4})); });
    std::ostringstream out;
    EXPECT_THROW(io::print(file, {.index = 0, .format = {.output = &out}}), std::invalid_argument);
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
    const io::fits brackets(path.parent_path() / "orbit (1).fits");
    EXPECT_THROW(brackets.write(presets::binary()), std::invalid_argument);
    EXPECT_FALSE(brackets.exists());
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
