/* Load and save particles and trajectories as CSV files. */
#include "astro.h"
#include "io.h"
#include "units/system/normalization.h"

#include <filesystem>
#include <fstream>
#include <gtest/gtest.h>
#include <limits>
#include <random>
#include <string>
#include <vector>

#if __has_include(<sys/resource.h>)
#include <csignal>
#include <sys/resource.h>
#endif

/* Most tests use double. This builds loading and saving for float as well. */
template astro::particle::particle_batch<float> io::csv::load<float>(std::optional<astro::unit_system>) const;
template void io::csv::write<float>(const astro::particle::particle_batch<float> &, io::csv_options) const;

namespace
{
using namespace astro;
using particle::particle_batch;
using particle::particle_id;

class CsvTest : public ::testing::Test
{
  protected:
    std::filesystem::path path =
        std::filesystem::temp_directory_path() / ("astro-csv-" + std::to_string(std::random_device{}()) + ".csv");
    const io::csv file{path};

    void TearDown() override
    {
        std::filesystem::remove(path);
    }

    /** Load particles from a file with this text. */
    particle_batch<> load(const std::string &text, std::optional<unit_system> units = units::astronomical) const
    {
        std::ofstream(path, std::ios::binary) << text;
        return file.load(units);
    }

    /** Read a trajectory from a file with this text. */
    nbody::trajectory<> read(const std::string &text) const
    {
        std::ofstream(path, std::ios::binary) << text;
        return file.read();
    }

    /** Return the message for a file that must be refused, without the path. */
    std::string problem(auto &&action) const
    {
        try
        {
            (void)action();
        }
        catch (const std::invalid_argument &error)
        {
            const std::string message = error.what();
            const auto start = path.string() + ", ";
            EXPECT_TRUE(message.starts_with(start)) << message;
            return message.substr(start.size());
        }
        return "no error";
    }

    std::string contents() const
    {
        std::ifstream in(path, std::ios::binary);
        return {std::istreambuf_iterator<char>(in), {}};
    }
};

template <class R> void expect_same(const particle_batch<R> &a, const particle_batch<R> &b)
{
    EXPECT_TRUE(std::ranges::equal(a.ids(), b.ids()));
    EXPECT_TRUE(std::ranges::equal(a.names(), b.names()));
    EXPECT_TRUE(std::ranges::equal(a.masses(), b.masses()));
    EXPECT_TRUE(std::ranges::equal(a.radii(), b.radii()));
    EXPECT_TRUE(a.initial_state().pos == b.initial_state().pos);
    EXPECT_TRUE(a.initial_state().vel == b.initial_state().vel);
}

/** Numbers in a named unit must match the same tagged numbers in code. */
TEST_F(CsvTest, ConvertsTheUnitOfEachColumn)
{
    const auto bodies = load("id,name,mass [Msun],radius [km],x [AU],y [km],z [ly],vx [km/s],vy [AU/day],vz [ m / s ]\n"
                             "0,Sun,1,695700,0,0,0,0,0,0\n"
                             "1,Earth,3.003e-06,6371,1,2e8,3e-5,29.78,0.017,-5\n");
    ASSERT_EQ(bodies.size(), 2u);
    EXPECT_EQ(bodies.units(), units::astronomical);
    EXPECT_EQ(bodies.names()[1], "Earth");
    EXPECT_EQ(bodies.masses()[1], 3.003e-06);
    EXPECT_DOUBLE_EQ(bodies.radii()[1], units::astronomical.convert(kilometers(6371.0)));
    const auto [x, y, z] = bodies.initial_state().pos.at(1);
    EXPECT_EQ(x, 1);
    EXPECT_DOUBLE_EQ(y, units::astronomical.convert(kilometers(2e8)));
    EXPECT_DOUBLE_EQ(z, units::astronomical.convert(light_years(3e-5)));
    const auto [vx, vy, vz] = bodies.initial_state().vel.at(1);
    EXPECT_DOUBLE_EQ(vx, units::astronomical.convert(kilometers_per_second(29.78)));
    EXPECT_DOUBLE_EQ(vy, units::astronomical.convert(au(0.017) / days(1.0)));
    EXPECT_DOUBLE_EQ(vz, units::astronomical.convert(meters_per_second(-5.0)));

    /* The batch goes straight into a simulation, without shifting the center of mass. */
    auto sim = make_sim(bodies, fixed::leapfrog(days(1)));
    EXPECT_EQ(sim.state().pos.at(0), (vec3<double>{0, 0, 0}));
    EXPECT_EQ(sim.run(days(2)).frame_count(), 3u);
}

/** Without a choice, the first column of each kind decides. The result is the same as choosing its unit. */
TEST_F(CsvTest, UsesTheUnitsOfTheFile)
{
    const std::string body = "\n1,6371,1,2e8,3,4,5,6e3\n";
    const std::string header = "mass [Mearth],radius [km],x [AU],y [km],z [AU],vx [AU/day],vy [AU/day],vz [km/s]";
    const auto bodies = load(header + body, std::nullopt);
    const unit_system expected{units::au, units::earth_mass, units::day};
    EXPECT_EQ(bodies.units(), expected);
    expect_same(bodies, load(header + body, expected));
    EXPECT_EQ(bodies.initial_state().vel.at(0).x, 4);

    /* G depends on every unit, so nothing is guessed if the file leaves one of them open. */
    const std::string hint = ". Choose the units, as in load(units::astronomical)";
    const std::vector<std::pair<std::string, std::string>> cases{
        {"mass,x,y,z,vx,vy,vz\n", "line 1, column 'mass': The column names no unit" + hint},
        {"id,mass [kg],x [m],y [m],z,vx [m/s],vy [m/s],vz [m/s]\n",
         "line 1, column 'z': The column names no unit" + hint},
        {"mass [Msun],x [AU],y [AU],z [AU],vx [km/s],vy [km/s],vz [km/s]\n",
         "line 1, column 'vx [km/s]': The velocity uses another length than 'x [AU]'" + hint},
        {"gm [km3/s2],x [km],y [km],z [km],vx [km/s],vy [km/s],vz [km/s]\n",
         "line 1, column 'gm [km3/s2]': A gm column leaves the mass unit open" + hint},
        {"x [m],y [m],z [m],vx [m/s],vy [m/s],vz [m/s]\n", "line 1: Missing column 'mass'"},
        {"mass [kg],x [m],y [m],z [m],vx [m],vy [m/s],vz [m/s]\n",
         "line 1, column 'vx [m]': The unit 'm' is not a ratio such as km/s or km3/s2"},
    };
    for (const auto &[text, message] : cases)
    {
        EXPECT_EQ(problem([&] { return load(text, std::nullopt); }), message) << text;
    }
}

/** Only mass, position and velocity are required. Plain numbers use the units given to load(). */
TEST_F(CsvTest, ReadsPlainNumbersInBatchUnits)
{
    const std::string text = "vz,vy,vx,z,y,x,mass\n6,5,4,3,2,1,0.5\n\n  \n,,,,,,\n0,0,0,0,0,+1.5e1, 0 \r\n";
    for (const auto &scales : {units::astronomical, units::si, units::normalized(2)})
    {
        const auto bodies = load(text, scales);
        ASSERT_EQ(bodies.size(), 2u);
        EXPECT_EQ(bodies.units(), scales);
        EXPECT_EQ(bodies.ids()[1], particle_id{1});
        EXPECT_EQ(bodies.names()[0], "");
        EXPECT_EQ(bodies.radii()[0], 0);
        EXPECT_EQ(bodies.masses()[0], .5);
        EXPECT_EQ(bodies.initial_state().pos.at(0), (vec3<double>{1, 2, 3}));
        EXPECT_EQ(bodies.initial_state().vel.at(0), (vec3<double>{4, 5, 6}));
        EXPECT_EQ(bodies.initial_state().pos.at(1), (vec3<double>{15, 0, 0}));
    }
}

/** A gm column must give the same mass as the `mu` of a body in code. */
TEST_F(CsvTest, ReadsGmInsteadOfMass)
{
    const auto mass = [&](const std::string &label, const std::string &value, unit_system units) {
        return load(label + ",x,y,z,vx,vy,vz\n" + value + ",0,0,0,0,0,0\n", units).masses()[0];
    };
    const auto expected = [](const gm_input &mu, unit_system units) {
        particle_batch<> batch(units);
        batch.add(particle::cartesian_body{{.name = "body", .mu = mu}});
        return batch.masses()[0];
    };
    const auto earth = expected(kilometers_cubed_per_second_squared(398600.4418), units::astronomical);
    for (const std::string label : {"gm [km3/s2]", "gm [km^3/s^2]", "gm [km³/s²]", "gm [km3 / s2]"})
    {
        EXPECT_DOUBLE_EQ(mass(label, "398600.4418", units::astronomical), earth) << label;
    }
    EXPECT_DOUBLE_EQ(mass("gm [m3/s2]", "398600441800000", units::astronomical), earth);
    const auto sun = au(2.9591220828559e-4) * au(1.0) * au(1.0) / (days(1.0) * days(1.0));
    EXPECT_DOUBLE_EQ(mass("gm [AU3/day2]", "2.9591220828559e-4", units::astronomical),
                     expected(sun, units::astronomical));
    EXPECT_DOUBLE_EQ(mass("gm", "39.5", units::astronomical), expected(39.5, units::astronomical));
    EXPECT_EQ(mass("gm", "3", units::normalized(2)), 1.5);
}

/** Every message must lead to the place in the file. Lines count like in a text editor. */
TEST_F(CsvTest, NamesTheLineAndTheColumnOfAProblem)
{
    const std::string header = "id,name,mass,radius,x,y,z,vx,vy,vz\n";
    const std::string sun = "0,Sun,1,0,0,0,0,0,0,0\n";
    const std::vector<std::pair<std::string, std::string>> cases{
        {header + sun + "1,Earth,1,0,abc,0,0,0,0,0\n", "line 3, column 'x': 'abc' is not a finite number"},
        {header + sun + "\n\n1,Earth,1,0,0,0,0,0,0,\n", "line 5, column 'vz': '' is not a finite number"},
        {header + "0,\"two\nlines\",1,0,0,0,0,0,0,0\n1,B,1,0,0,1e,0,0,0,0\n",
         "line 4, column 'y': '1e' is not a finite number"},
        {header + "0,Sun,1,0,nan,0,0,0,0,0\n", "line 2, column 'x': 'nan' is not a finite number"},
        {header + "0,Sun,1,0,+-1,0,0,0,0,0\n", "line 2, column 'x': '+-1' is not a finite number"},
        {header + "0,Sun,1,0,1e999,0,0,0,0,0\n", "line 2, column 'x': '1e999' is outside the range of the number type"},
        {header + "0,Sun,-1,0,0,0,0,0,0,0\n", "line 2, column 'mass': The value must not be negative"},
        {header + "0,Sun,1,-2,0,0,0,0,0,0\n", "line 2, column 'radius': The value must not be negative"},
        {header + "-1,Sun,1,0,0,0,0,0,0,0\n", "line 2, column 'id': '-1' is not a whole number from 0"},
        {header + sun + "1,B,1,0,0,0,0,0,0,0\n0,C,1,0,0,0,0,0,0,0\n",
         "line 4, column 'id': ID 0 is already used in line 2"},
        {header + sun + "1,Earth,1\n", "line 3: Found 3 fields for 10 columns"},
        {header + sun + "1,Earth,1,0,0,0,0,0,0,0,0\n", "line 3: Found 11 fields for 10 columns"},
        {"", "line 1: Expected either a 'mass' or a 'gm' column"},
        {"mass,gm,x,y,z,vx,vy,vz\n", "line 1: Expected either a 'mass' or a 'gm' column"},
        {"mass,x,y,z,vx,vy\n", "line 1: Missing column 'vz'"},
        {"mass,x,y,z,vx,vy,vz,color\n", "line 1: Unknown column 'color'"},
        {"mass,x [m],y,z,vx,vy,vz,x [km]\n", "line 1: Column 'x' appears twice"},
        {"mass,x [au],y,z,vx,vy,vz\n", "line 1, column 'x [au]': Unknown unit 'au'. Use one of: m km AU pc kpc Mpc ly"},
        {"mass,x [AU,y,z,vx,vy,vz\n", "line 1, column 'x [AU': The unit has no closing bracket"},
        {"mass,x,y,z,vx [km],vy,vz\n", "line 1, column 'vx [km]': The unit 'km' is not a ratio such as km/s or km3/s2"},
        {"gm [km/s2],x,y,z,vx,vy,vz\n", "line 1, column 'gm [km/s2]': 'km' lacks a power. Write the unit like km3/s2"},
    };
    for (const auto &[text, message] : cases)
    {
        EXPECT_EQ(problem([&] { return load(text); }), message) << text;
    }
    EXPECT_EQ(problem([&] { return load("mass,x [AU],y,z,vx,vy,vz\n", units::normalized()); }),
              "line 1, column 'x [AU]': A unit needs a batch with physical units");

    /* Trajectories share the checks above. These are the ones that only they need. */
    const std::string pair = "time,id,name,x,y,z\n0,0,Sun,0,0,0\n0,1,Earth,1,0,0\n";
    const std::vector<std::pair<std::string, std::string>> trajectories{
        {"id,x,y,z\n0,0,0,0\n", "line 1: Missing column 'time'"},
        {"time [days],x [m],y [m],z [m]\n",
         "line 1, column 'time [days]': Unknown unit 'days'. Use one of: s min h day yr Myr Gyr"},
        {"id,time,x [AU],y [AU],z [AU]\n",
         "line 1, column 'time': The column names no unit, but 'x [AU]' does. Name all units or none"},
        {"time,x,y,z,vy\n", "line 1: Missing column 'vx'"},
        {"time,x,y,z,mass\n", "line 1: Unknown column 'mass'"},
        {"time,x,y,z\n", "line 1: The file has no samples"},
        {"time,x,y,z\n1,0,0,0\n0,0,0,0\n", "line 3, column 'time': The times must increase. Sort the lines by time"},
        {pair + "1,0,Sun,0,0,0\n2,0,Sun,0,0,0\n", "line 5: ID 1 is missing at time 1"},
        {pair + "1.50,1,Earth,0,0,0\n", "line 4: ID 0 is missing at time 1.50"},
        {pair + "1,2,Mars,0,0,0\n", "line 4, column 'id': ID 2 does not appear at the first time"},
        {pair + "0,0,Sun,0,0,0\n", "line 4, column 'id': Line 2 already has ID 0 at this time"},
        {pair + "1,1,Mars,0,0,0\n", "line 4, column 'name': ID 1 is 'Earth' at the first time"},
        {"time,x,y,z\n0,0,0,0\n1,0,0,0\n1,1,0,0\n", "line 4: ID 1 does not appear at the first time"},
    };
    for (const auto &[text, message] : trajectories)
    {
        EXPECT_EQ(problem([&] { return read(text); }), message) << text;
    }
}

/**
 * Samples may come in any order within a time. The first time decides the order of the particles, and
 * the columns `time` and `x` decide the units.
 */
TEST_F(CsvTest, ReadsATrajectory)
{
    const auto history = read("name,id,time [day],y [km],x [AU],z [AU],vx [km/s],vy [AU/day],vz [AU/yr]\n"
                              "Earth,7,0,149597870.7,0,0,0,6,0\n"
                              "Sun,3,0,0,0,0,0,0,0\n"
                              "\n"
                              "Sun,3,365.25,1,2,3,0,0,0\n"
                              "Earth,7,365.25,0,1,0,29.78,5,365.25\n");
    EXPECT_TRUE(std::ranges::equal(history.ids(), std::vector{particle_id{7}, particle_id{3}}));
    ASSERT_EQ(history.frame_count(), 2u);
    EXPECT_EQ(history.time(0), 0);
    EXPECT_EQ(history.time(1), 365.25);
    EXPECT_DOUBLE_EQ(history.position(0, particle_id{7}).y, 1);
    EXPECT_EQ(history.position(1, particle_id{7}), (vec3<double>{1, 0, 0}));
    const auto [vx, vy, vz] = history.velocity(1, particle_id{7});
    const unit_system expected{.length = units::au, .time = units::day};
    EXPECT_DOUBLE_EQ(vx, expected.convert(kilometers_per_second(29.78)));
    EXPECT_EQ(vy, 5);
    EXPECT_DOUBLE_EQ(vz, 1);

    /* The trajectory knows these units, but the file has no masses for energies. */
    const auto data = physical(history);
    EXPECT_DOUBLE_EQ(years(data.time(1)).value(), 1);
    EXPECT_DOUBLE_EQ(kilometers(data.position(0, particle_id{7}).y).value(), 149597870.7);
    EXPECT_DOUBLE_EQ(kilometers_per_second(data.velocity(1, particle_id{7}).x).value(), 29.78);
    EXPECT_THROW((void)data.mass(particle_id{7}), std::invalid_argument);
    EXPECT_THROW((void)analyze(history).total_energy(), std::invalid_argument);

    /* A plain file needs only times and positions. It gives a trajectory without names and units. */
    const std::string plain = "time,id,x,y,z\n0,0,1,2,3\n0,1,4,5,6\n0.5,0,7,8,9\n0.5,1,0,0,0\n";
    const auto positions = read("z,y,x,time\n3,2,1,0\n6,5,4,0\n9,8,7,0.5\n0,0,0,0.5\n");
    EXPECT_FALSE(positions.has_velocities());
    EXPECT_FALSE(positions.has_physical_units());
    file.write(positions, {.overwrite = true});
    EXPECT_EQ(contents(), plain);
}

/** Numbers, names and gaps between the IDs must all survive a file, whatever the units. */
template <class R> particle_batch<R> demanding_batch(unit_system units)
{
    using limits = std::numeric_limits<R>;
    particle_batch<R> bodies(units);
    bodies.add({"A, B", limits::max(), limits::denorm_min(), {R(.1), -R(1) / 3, 0}, {limits::min(), 1, 2}});
    const auto erased = bodies.add({"erased", 1, 1, {}, {}});
    /* The only positive float that changes if its text is read as a double first. */
    constexpr float fragile = 7.038531e-26f;
    bodies.add({"say \"hi\"", R(fragile), R(1e-10), {limits::lowest(), 1, 1}, {R(6.674e-11), 1, 1}});
    bodies.add({"two\nlines", 0, 0, {1, 2, 3}, {4, 5, 6}});
    bodies.add({"", 1, 1, {limits::epsilon(), 1, 1}, {}});
    bodies.erase(erased);
    return bodies;
}

template <class R> class CsvRoundTrip : public CsvTest
{
};
using Reals = ::testing::Types<float, double>;
TYPED_TEST_SUITE(CsvRoundTrip, Reals);

/** Units, and which files can name them. A file needs a symbol for each unit that it uses. */
struct unit_example
{
    unit_system units;
    bool in_particles;  /**< Mass, length and time have a symbol. */
    bool in_trajectory; /**< Length and time have one. */
};
const std::vector<unit_example> all_kinds_of_units{
    {units::si, true, true},
    {units::astronomical, true, true},
    {units::galactic, true, true},
    {units::custom(au(1), solar_masses(2), years(1)), false, true},
    {units::normalized(au(1), solar_masses(1)), false, false}, /* The time that fits has no symbol. */
    {units::normalized(au(2), solar_masses(3)), false, false},
    {units::normalized(units::values::G), false, false}, /* The numbers of SI, but without its units. */
};

TYPED_TEST(CsvRoundTrip, ReturnsTheSameParticles)
{
    for (const auto &example : all_kinds_of_units)
    {
        const auto bodies = demanding_batch<TypeParam>(example.units);
        this->file.write(bodies, {.overwrite = true});
        expect_same(this->file.template load<TypeParam>(example.units), bodies);
        if (example.in_particles)
        {
            const auto copy = this->file.template load<TypeParam>();
            EXPECT_EQ(copy.units(), example.units);
            expect_same(copy, bodies);
        }
        else
        {
            EXPECT_THROW((void)this->file.load(), std::invalid_argument);
        }
    }
}

TYPED_TEST(CsvRoundTrip, ReturnsTheSameTrajectory)
{
    using R = TypeParam;
    for (const auto &example : all_kinds_of_units)
    {
        particle_batch<R> bodies(example.units);
        bodies.add({"A, B", 1, 0, {R(.1), 0, 0}, {0, R(.3), 0}});
        bodies.add({"C", 1, 0, {-R(1) / 3, 0, 0}, {0, -R(.7), R(1e-7)}});
        bodies.add({"not recorded", 0, 0, {5, 5, 5}, {}});
        auto sim = make_sim<ode::ode_leapfrog<R>>(bodies, R(.01));
        const auto history = sim.run(R(.1), {.particles = {particle_id{1}, particle_id{0}}});
        this->file.write(history, {.overwrite = true});
        const auto copy = this->file.template read<R>();

        ASSERT_EQ(copy.has_physical_units(), example.in_trajectory);
        if (example.in_trajectory)
        {
            EXPECT_EQ(copy.units().length.meters, example.units.length.meters);
            EXPECT_EQ(copy.units().time.seconds, example.units.time.seconds);
            EXPECT_EQ(analysis::differences(copy, history).position, std::vector<R>(history.frame_count()));
        }
        EXPECT_TRUE(std::ranges::equal(copy.ids(), history.ids()));
        ASSERT_EQ(copy.frame_count(), 11u);
        for (std::size_t frame = 0; frame < copy.frame_count(); ++frame)
        {
            EXPECT_EQ(copy.time(frame), history.time(frame));
            for (const auto id : history.ids())
            {
                EXPECT_EQ(copy.position(frame, id), history.position(frame, id));
                EXPECT_EQ(copy.velocity(frame, id), history.velocity(frame, id));
            }
        }
    }
}

TEST_F(CsvTest, WritesTheUnitsOfTheBatch)
{
    particle_batch<> bodies(units::astronomical);
    bodies.add({"Earth", 3e-6, 4.26e-5, {1, 0, 0}, {0, 6.28, 0}});
    file.write(bodies);
    EXPECT_EQ(contents(), "id,name,mass [Msun],radius [AU],x [AU],y [AU],z [AU],vx [AU/yr],vy [AU/yr],vz [AU/yr]\n"
                          "0,Earth,3e-06,4.26e-05,1,0,0,0,6.28,0\n");

    /* One unit without a symbol leaves every column plain. Nobody could tell what its numbers mean. */
    for (const auto &scales : {units::normalized(), units::custom(au(1), solar_masses(2), years(1))})
    {
        file.write(particle_batch<>(scales), {.overwrite = true});
        EXPECT_EQ(contents(), "id,name,mass,radius,x,y,z,vx,vy,vz\n");
        EXPECT_EQ(file.load(scales).size(), 0u);
    }

    /* Particles without mass move in a straight line, so the text of their trajectory is known. */
    particle_batch<> probes(units::astronomical);
    probes.add({"at rest", 0, 0, {1, 0, 0}, {}});
    probes.add({"moving", 0, 0, {0, 3, 0}, {2, 0, 0}});
    auto sim = make_sim(probes, fixed::leapfrog(years(.25)));
    file.write(sim.run(years(.25)), {.overwrite = true});
    EXPECT_EQ(contents(), "time [yr],id,name,x [AU],y [AU],z [AU],vx [AU/yr],vy [AU/yr],vz [AU/yr]\n"
                          "0,0,at rest,1,0,0,0,0,0\n"
                          "0,1,moving,0,3,0,2,0,0\n"
                          "0.25,0,at rest,1,0,0,0,0,0\n"
                          "0.25,1,moving,0.5,3,0,2,0,0\n");
}

/** Catch the error of a file operation. */
std::error_code file_error(auto &&action)
{
    try
    {
        action();
    }
    catch (const std::filesystem::filesystem_error &error)
    {
        return error.code();
    }
    return {};
}

TEST_F(CsvTest, KeepsExistingFilesAndReportsMissingOnes)
{
    EXPECT_FALSE(file.exists());
    EXPECT_EQ(file_error([&] { (void)file.load(); }), std::errc::no_such_file_or_directory);
    const auto bodies = presets::binary();
    file.write(bodies);
    EXPECT_TRUE(file.exists());
    const auto saved = contents();
    EXPECT_EQ(file_error([&] { file.write(particle_batch<>(units::si)); }), std::errc::file_exists);
    EXPECT_EQ(contents(), saved);
    const io::csv elsewhere(path / "folder.csv");
    EXPECT_TRUE(file_error([&] { elsewhere.write(bodies); }));
}

#if __has_include(<sys/resource.h>)
/** A limit on the size of new files stands in for a full disk. */
TEST_F(CsvTest, RemovesAPartialFile)
{
    particle_batch<> bodies(units::si);
    for (int i = 0; i < 2'000; ++i)
    {
        bodies.add({"body", 1, 1, {1. / 3, 1. / 3, 1. / 3}, {}});
    }
    rlimit before{};
    getrlimit(RLIMIT_FSIZE, &before);
    const auto handler = std::signal(SIGXFSZ, SIG_IGN);
    const rlimit small{50'000, before.rlim_max};
    setrlimit(RLIMIT_FSIZE, &small);
    const auto error = file_error([&] { file.write(bodies); });
    setrlimit(RLIMIT_FSIZE, &before);
    std::signal(SIGXFSZ, handler);
    EXPECT_EQ(error, std::errc::file_too_large);
    EXPECT_FALSE(file.exists());
}
#endif
} // namespace
