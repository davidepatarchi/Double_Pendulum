// Tests of physical properties of the double pendulum that can be compared with
// exact analytic results: equilibria, small oscillations, symmetries and the
// geometry of the model.

#include "test_utils.hpp"

#include <doctest/doctest.h>

#include <algorithm>
#include <array>
#include <cmath>

namespace tu = testutil;

namespace {

// ---------------------------------------------------------------------------
// Normal modes of the linearised system
// ---------------------------------------------------------------------------
// For small angles the equations of motion (m = L = 1) reduce to
//
//     2 theta1'' + theta2'' + 2 g theta1 = 0
//       theta1'' + theta2'' +   g theta2 = 0
//
// whose solutions theta = u cos(omega t) have omega^2 = g (2 -+ sqrt(2)) and
// u2 = +- sqrt(2) u1: in phase (slow mode) and in antiphase (fast mode).
struct NormalMode {
  double omega; // angular frequency
  double u1;    // unit-norm eigenvector (amplitudes of theta1 and theta2)
  double u2;
};

std::array<NormalMode, 2> normal_modes() {
  double const u1 = 1. / std::sqrt(3.);
  double const u2 = std::sqrt(2. / 3.);
  return {{{std::sqrt(tu::g * (2. - std::sqrt(2.))), u1, u2},
           {std::sqrt(tu::g * (2. + std::sqrt(2.))), u1, -u2}}};
}

} // namespace

TEST_SUITE_BEGIN("physics");

// ---------------------------------------------------------------------------
// Geometry of the model
// ---------------------------------------------------------------------------
TEST_CASE("geometry: positions follow the documented convention") {
  // Convention (README): angles from the DOWNWARD vertical, x to the right,
  // y upwards; bob 2 is positioned relative to bob 1 (pos_x2/pos_y2 take the
  // position of bob 1 as origin, as main.cpp does). Both rods have length 1.
  pnd::DoublePendulum pend{{0., 0., 0., 0.}};

  SUBCASE("rest configuration: both bobs straight below the pivot") {
    double const x1 = pend.pos_x1(0.);
    double const y1 = pend.pos_y1(0.);
    CHECK(x1 == 0.);
    CHECK(y1 == -1.);
    CHECK(pend.pos_x2(x1) == 0.);
    CHECK(pend.pos_y2(y1) == -2.);
  }

  SUBCASE("positive theta moves the bob to the right (+x)") {
    // theta1 = pi/2: first rod horizontal to the right. theta2 = -pi/2: second
    // rod horizontal to the LEFT of bob 1.
    pend.state() = {tu::pi / 2., -tu::pi / 2., 0., 0.};
    double const x1 = pend.pos_x1(0.);
    double const y1 = pend.pos_y1(0.);
    CHECK(x1 == doctest::Approx(1.).epsilon(1e-15));
    CHECK(std::abs(y1) < 1e-15);
    CHECK(std::abs(pend.pos_x2(x1)) < 1e-15);
    CHECK(std::abs(pend.pos_y2(y1)) < 1e-15);
  }

  SUBCASE("the origin only translates the picture") {
    pend.state() = {0.7, -1.9, 0., 0.};
    CHECK(pend.pos_x1(2.5) == doctest::Approx(2.5 + pend.pos_x1(0.)));
    CHECK(pend.pos_y1(-4.) == doctest::Approx(-4. + pend.pos_y1(0.)));
  }
}

TEST_CASE("geometry: the rods are rigid for every configuration") {
  pnd::DoublePendulum pend{{0., 0., 0., 0.}};

  for (double th1 : tu::grid_angles) {
    for (double th2 : tu::grid_angles) {
      pend.state() = {th1, th2, 0., 0.};
      double const x1 = pend.pos_x1(0.);
      double const y1 = pend.pos_y1(0.);
      double const x2 = pend.pos_x2(x1);
      double const y2 = pend.pos_y2(y1);

      CHECK(std::hypot(x1, y1) == doctest::Approx(1.).epsilon(1e-13));
      CHECK(std::hypot(x2 - x1, y2 - y1) == doctest::Approx(1.).epsilon(1e-13));
    }
  }
}

// ---------------------------------------------------------------------------
// Equilibria
// ---------------------------------------------------------------------------
TEST_CASE("the four equilibrium configurations are fixed points") {
  // With each rod pointing straight down or straight up and zero velocities
  // the net torque on every rod is zero (sin 0 = sin pi = 0), so the state
  // must not evolve.
  //  - (0, 0), stable: sin(0) = 0 exactly, the vector field is exactly zero
  //    and the state must remain bitwise unchanged.
  //  - The others are unstable: sin(pi) = 1.2e-16 in floating point is a tiny
  //    perturbation, which can grow at most like exp(lambda t) with lambda <
  //    ~6 /s for this system (about 400x in 1 s). The deviation after 1 s
  //    is therefore ~1e-14; the tolerance 1e-9 leaves a wide margin and is
  //    still ~9 orders of magnitude smaller than any real motion.
  for (double th1 : {0., tu::pi}) {
    for (double th2 : {0., tu::pi}) {
      pnd::State const rest{th1, th2, 0., 0.};
      pnd::DoublePendulum pend{rest};

      for (int i = 0; i < 1000; ++i) {
        pend.evolution();
      }

      double const distance = tu::state_distance(pend.state(), rest);
      INFO("equilibrium (" << th1 << ", " << th2 << ")");
      if (th1 == 0. && th2 == 0.) {
        CHECK(distance == 0.);
      } else {
        CHECK_LT(distance, 1e-9);
      }
    }
  }
}

TEST_CASE("gravity is restoring near the stable equilibrium") {
  // Negative control for the test above (it must not pass because the
  // system never moves): released at rest at a small positive theta1, the first
  // rod is pulled back towards the vertical, i.e. towards negative theta1.
  pnd::DoublePendulum pend{{0.1, 0., 0., 0.}};

  CHECK(pend.derive(pend.state()).omega1 < 0.);

  for (int i = 0; i < 100; ++i) { // 0.1 s
    pend.evolution();
  }
  CHECK(pend.state().theta1 < 0.1);
  CHECK(pend.state().omega1 < 0.);
}

// ---------------------------------------------------------------------------
// Small oscillations: exact normal modes
// ---------------------------------------------------------------------------
TEST_CASE("small oscillations reproduce the analytic normal modes") {
  // Released at rest along an eigenvector with a small amplitude, the system
  // must oscillate as a single harmonic: theta_i(t) = eps u_i cos(omega t).
  //
  // The only deviation from the harmonic solution is the leading nonlinear
  // correction, relative O(eps^2): measured max relative errors over 3 periods
  // are 5e-9 (slow mode) and 1e-7 (fast mode) for eps = 1e-4. A relative error
  // of only 1e-6 in omega would already give a phase error ~ 2e-5.
  constexpr double eps = 1e-4;
  constexpr double relative_tolerance = 1e-6;

  for (auto const &mode : normal_modes()) {
    pnd::DoublePendulum pend{{eps * mode.u1, eps * mode.u2, 0., 0.}};

    double const period = 2. * tu::pi / mode.omega;
    int const steps = tu::steps_for(3. * period, pnd::constants::dt);
    double max_angle_error = 0.;
    double max_omega_error = 0.;
    for (int i = 1; i <= steps; ++i) {
      pend.evolution();
      double const t = i * pnd::constants::dt;
      double const c = std::cos(mode.omega * t);
      double const s = std::sin(mode.omega * t);
      auto const &now = pend.state();
      max_angle_error =
          std::max({max_angle_error, std::abs(now.theta1 - eps * mode.u1 * c),
                    std::abs(now.theta2 - eps * mode.u2 * c)});
      max_omega_error =
          std::max({max_omega_error,
                    std::abs(now.omega1 + eps * mode.u1 * mode.omega * s),
                    std::abs(now.omega2 + eps * mode.u2 * mode.omega * s)});
    }

    INFO("normal mode with omega = " << mode.omega << " rad/s");
    CHECK_LT(max_angle_error / eps, relative_tolerance);
    CHECK_LT(max_omega_error / (eps * mode.omega), relative_tolerance);
  }
}

// ---------------------------------------------------------------------------
// Symmetries
// ---------------------------------------------------------------------------
TEST_CASE("mirror symmetry x -> -x is preserved by the evolution") {
  // The system is invariant under reflection through the vertical axis:
  // (theta1, theta2, omega1, omega2) -> -(theta1, theta2, omega1, omega2).
  // The vector field is odd in this change of variables (sin and the
  // velocity-quadratic terms flip sign consistently, cos is even), and
  // floating-point negation is exact, so the mirrored trajectory must be the
  // exact mirror image up to the last-bit behaviour of sin/cos. The tolerance
  // 1e-12 (measured: 0 on this run) is thus a pure rounding-level tolerance.
  pnd::DoublePendulum pend_a{{1.1, -0.4, 0.3, 0.9}};
  pnd::DoublePendulum pend_b{{-1.1, 0.4, -0.3, -0.9}};

  double max_asymmetry = 0.;
  for (int i = 0; i < 5000; ++i) { // 5 s
    pend_a.evolution();
    pend_b.evolution();
    pnd::State const &x = pend_a.state();
    pnd::State const &y = pend_b.state();
    max_asymmetry = std::max(
        max_asymmetry,
        tu::state_distance(x, {-y.theta1, -y.theta2, -y.omega1, -y.omega2}));
  }
  CHECK_LT(max_asymmetry, 1e-12);
}

TEST_CASE("the motion is reversible in time") {
  // Evolve for 2 s, invert the velocities, evolve for 2 s again: the pendulum
  // must come back to the initial state. RK4 is not exactly reversible: the
  // measured mismatch is 7e-10, tolerance 1e-8.
  pnd::State const initial{2.0, -1.0, 0.5, -0.3};
  pnd::DoublePendulum pend{initial};

  auto const run_and_invert = [&pend]() {
    for (int i = 0; i < 2000; ++i) {
      pend.evolution();
    }
    pend.state().omega1 = -pend.state().omega1;
    pend.state().omega2 = -pend.state().omega2;
  };
  run_and_invert();
  run_and_invert();

  CHECK_LT(tu::state_distance(pend.state(), initial), 1e-8);
}

TEST_SUITE_END();
