// Tests of simulation(): the CSV file that the Python analysis reads.

#include "simulation.hpp"
#include "test_utils.hpp"

#include <doctest/doctest.h>

#include <array>
#include <cstddef>
#include <filesystem>
#include <fstream>
#include <limits>
#include <sstream>
#include <stdexcept>
#include <string>
#include <vector>

namespace tu = testutil;

namespace {

// A file in the temporary directory, removed at the end of the test.
struct TemporaryCsv {
  std::filesystem::path path;

  explicit TemporaryCsv(std::string const &name)
      : path{std::filesystem::temp_directory_path() /
             ("double_pendulum_test_" + name + ".csv")} {
    std::filesystem::remove(path);
  }
  ~TemporaryCsv() {
    std::error_code ignored;
    std::filesystem::remove(path, ignored);
  }
  TemporaryCsv(TemporaryCsv const &) = delete;
  TemporaryCsv &operator=(TemporaryCsv const &) = delete;

  std::string name() const { return path.string(); }
};

struct Trajectory {
  std::string header;
  std::vector<pnd::State> rows;
};

Trajectory read_csv(std::string const &filename) {
  std::ifstream file(filename);
  REQUIRE(file.is_open());

  Trajectory result;
  std::getline(file, result.header);
  for (std::string line; std::getline(file, line);) {
    std::istringstream stream{line};
    std::array<double, 4> values{};
    for (std::size_t i = 0; i < values.size(); ++i) {
      std::string field;
      REQUIRE(std::getline(stream, field, ','));
      values[i] = std::stod(field);
    }
    CHECK(stream.eof()); // no fifth column
    result.rows.push_back({values[0], values[1], values[2], values[3]});
  }
  return result;
}

} // namespace

TEST_SUITE_BEGIN("simulation");

TEST_CASE("the CSV holds the initial state and the state after every step") {
  TemporaryCsv const csv{"every_step"};
  constexpr double dt = 0.004;
  constexpr int n_steps = 500;
  simulation(120., 30., csv.name(), dt, n_steps);

  Trajectory const t = read_csv(csv.name());
  CHECK(t.header == "Theta1,Theta2,Omega1,Omega2");
  REQUIRE(t.rows.size() == n_steps + 1);

  // The same evolution done by hand. The file has enough digits to read back
  // exactly the same doubles, so the comparison is exact.
  pnd::DoublePendulum pend{{120. * tu::pi / 180., 30. * tu::pi / 180., 0., 0.}};
  for (std::size_t i = 0; i < t.rows.size(); ++i) {
    INFO("row " << i);
    CHECK(t.rows[i].theta1 == pend.state().theta1);
    CHECK(t.rows[i].theta2 == pend.state().theta2);
    CHECK(t.rows[i].omega1 == pend.state().omega1);
    CHECK(t.rows[i].omega2 == pend.state().omega2);
    pend.evolution(dt);
  }
}

TEST_CASE("different time steps describe the same motion") {
  // Same physical duration (2 s), different dt and number of steps: the final
  // states may only differ by the truncation error of RK4 (< 1e-5 here).
  TemporaryCsv const coarse{"coarse"};
  TemporaryCsv const fine{"fine"};
  simulation(45., 60., coarse.name(), 0.01, 200);
  simulation(45., 60., fine.name(), 0.0025, 800);

  Trajectory const a = read_csv(coarse.name());
  Trajectory const b = read_csv(fine.name());
  REQUIRE(a.rows.size() == 201);
  REQUIRE(b.rows.size() == 801);
  CHECK_LT(tu::state_distance(a.rows.back(), b.rows.back()), 1e-5);
}

TEST_CASE("zero steps: only the initial state, with wrapped angles") {
  TemporaryCsv const csv{"initial_only"};
  simulation(270., -450., csv.name(), 0.001, 0);

  Trajectory const t = read_csv(csv.name());
  REQUIRE(t.rows.size() == 1);
  CHECK(t.rows[0].theta1 == doctest::Approx(-tu::pi / 2.));
  CHECK(t.rows[0].theta2 == doctest::Approx(-tu::pi / 2.));
  CHECK(t.rows[0].omega1 == 0.);
  CHECK(t.rows[0].omega2 == 0.);
}

TEST_CASE("invalid input is rejected without creating the file") {
  TemporaryCsv const csv{"invalid"};
  double const nan = std::numeric_limits<double>::quiet_NaN();
  double const inf = std::numeric_limits<double>::infinity();

  CHECK_THROWS_AS(simulation(10., 10., csv.name(), 0., 10),
                  std::invalid_argument);
  CHECK_THROWS_AS(simulation(10., 10., csv.name(), -0.01, 10),
                  std::invalid_argument);
  CHECK_THROWS_AS(simulation(10., 10., csv.name(), nan, 10),
                  std::invalid_argument);
  CHECK_THROWS_AS(simulation(10., 10., csv.name(), inf, 10),
                  std::invalid_argument);
  CHECK_THROWS_AS(simulation(10., 10., csv.name(), 0.01, -1),
                  std::invalid_argument);
  CHECK_THROWS_AS(simulation(nan, 10., csv.name(), 0.01, 10),
                  std::invalid_argument);
  CHECK_FALSE(std::filesystem::exists(csv.path));
}

TEST_CASE("a file that cannot be opened is reported") {
  auto const path = std::filesystem::temp_directory_path() /
                    "double_pendulum_missing_dir" / "out.csv";
  CHECK_THROWS_AS(simulation(10., 10., path.string(), 0.01, 10),
                  std::runtime_error);
}

TEST_SUITE_END();
