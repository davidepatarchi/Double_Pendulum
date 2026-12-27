// Tests of the equations of motion and of the numerical integrator
// (pnd::DoublePendulum::derive and pnd::DoublePendulum::evolution, which is a
// classical fourth-order Runge-Kutta scheme).

#include "test_utils.hpp"

#include <doctest/doctest.h>

#include <algorithm>
#include <array>
#include <cmath>
#include <limits>
#include <stdexcept>
#include <vector>

namespace tu = testutil;

TEST_SUITE_BEGIN("dynamics");

// ---------------------------------------------------------------------------
// State: the building block of the Runge-Kutta stages
// ---------------------------------------------------------------------------
TEST_CASE("State arithmetic is componentwise") {
  // RK4 is a linear combination of States, so a wrong operator would corrupt
  // the integrator. The values are exactly representable in binary floating
  // point and each operation is a single IEEE operation, so the comparison is
  // exact.
  pnd::State a{1., 2., 3., 4.};
  pnd::State b{0.5, -2., 8., 0.25};

  pnd::State const sum = a + b;
  CHECK(sum.theta1 == 1.5);
  CHECK(sum.theta2 == 0.);
  CHECK(sum.omega1 == 11.);
  CHECK(sum.omega2 == 4.25);

  pnd::State const scaled = a * 0.5;
  CHECK(scaled.theta1 == 0.5);
  CHECK(scaled.theta2 == 1.);
  CHECK(scaled.omega1 == 1.5);
  CHECK(scaled.omega2 == 2.);
}

// ---------------------------------------------------------------------------
// derive(): the vector field  d/dt (theta1, theta2, omega1, omega2)
// ---------------------------------------------------------------------------
TEST_CASE("derive: kinematic equations and absence of side effects") {
  // d(theta_i)/dt = omega_i is an identity of the model: the first two
  // components of the vector field are copies of the velocities (exact).
  pnd::State const s{0.3, -0.7, 1.2, -0.4};
  pnd::State initial{0.1, 0.2, 0.3, 0.4};
  pnd::DoublePendulum pend{initial};

  pnd::State const f = pend.derive(s);
  CHECK(f.theta1 == s.omega1);
  CHECK(f.theta2 == s.omega2);

  // derive() evaluates the vector field at an arbitrary state: it must not
  // modify the state of the pendulum (RK4 relies on this for its stages).
  CHECK(pend.state().theta1 == 0.1);
  CHECK(pend.state().theta2 == 0.2);
  CHECK(pend.state().omega1 == 0.3);
  CHECK(pend.state().omega2 == 0.4);
}

TEST_CASE("derive reproduces the Lagrange equations of motion") {
  // Reference: the same equations obtained from the Lagrangian and solved as a
  // 2x2 linear system (tu::reference_accelerations). Both are exact algebra,
  // so they may only differ by floating-point rounding.
  constexpr double relative_tolerance = 1e-11;
  pnd::DoublePendulum const pend{{0., 0., 0., 0.}};

  tu::for_each_grid_state([&](pnd::State const &s) {
    auto const [alpha1, alpha2] = tu::reference_accelerations(s);
    pnd::State const f = pend.derive(s);

    INFO("state=(" << s.theta1 << ", " << s.theta2 << ", " << s.omega1 << ", "
                   << s.omega2 << ")");
    // Relative error with a floor of 1 rad/s^2, to stay meaningful where the
    // acceleration happens to be close to zero.
    CHECK(std::abs(f.omega1 - alpha1) / (1. + std::abs(alpha1)) <
          relative_tolerance);
    CHECK(std::abs(f.omega2 - alpha2) / (1. + std::abs(alpha2)) <
          relative_tolerance);
  });
}

// ---------------------------------------------------------------------------
// evolution(): order of the integrator
// ---------------------------------------------------------------------------
TEST_CASE("RK4 converges to the exact solution with fourth order") {
  // The global error of a p-th order method is C dt^p, so halving dt must
  // reduce the error by 2^p. This distinguishes the expected truncation error
  // of RK4 (p = 4) from an implementation error: Euler (p = 1), midpoint or
  // Heun (p = 2) or a wrongly weighted RK4 would give a different order.
  //
  // Reference: independent high-accuracy solution (released at 45/60 deg) at
  // t = 1 s, accurate to ~1e-12 (see
  // tests/reference/generate_reference.py).
  pnd::State const expected{-0.50647009028914791, -0.70517224132566925,
                            -1.7263411633491399, -1.2404204436786146};
  constexpr double t_final = 1.0;
  constexpr std::array<double, 3> dts{1e-2, 5e-3, 2.5e-3};

  std::array<double, 3> errors{};
  for (std::size_t i = 0; i < dts.size(); ++i) {
    pnd::State initial{0.7853981633974483, 1.0471975511965976, 0., 0.};
    pnd::DoublePendulum pend{initial};
    int const n = tu::steps_for(t_final, dts[i]);
    for (int k = 0; k < n; ++k) {
      pend.evolution(dts[i]);
    }
    errors[i] = tu::state_distance(pend.state(), expected);
  }

  // The finest error must be far above the accuracy of the reference
  // (~1e-12), otherwise the measured order would be polluted by it.
  REQUIRE(errors[2] > 1e-10);

  // Observed order p = log2(e(dt) / e(dt/2)). For RK4 it is 4 up to O(dt)
  // corrections: measured 4.05 and 4.03 here; the window [3.8, 4.2] still
  // excludes any method of a different order.
  double const order_coarse = std::log2(errors[0] / errors[1]);
  double const order_fine = std::log2(errors[1] / errors[2]);
  CAPTURE(errors[0]);
  CAPTURE(errors[1]);
  CAPTURE(errors[2]);
  CHECK(order_coarse > 3.8);
  CHECK(order_coarse < 4.2);
  CHECK(order_fine > 3.8);
  CHECK(order_fine < 4.2);
}

// ---------------------------------------------------------------------------
// Regression tests against independent high-accuracy solutions
// ---------------------------------------------------------------------------
namespace {

struct Checkpoint {
  double time;
  pnd::State expected;
};

struct ReferenceCase {
  char const *name;
  pnd::State initial;
  std::vector<Checkpoint> checkpoints;
  // Max-norm tolerance on (theta1, theta2, omega1, omega2) [rad, rad/s].
  double tolerance;
};

// Expected states come from tests/reference/generate_reference.py: equations
// of motion derived symbolically from the Lagrangian (sympy), integrated with
// DOP853 at rtol = atol = 1e-13 and cross-checked with the implicit Radau
// method (the two agree to better than 1.6e-12). They are NOT produced by the
// code under test. Angles are unwrapped there; the comparison is modulo 2 pi.
//
// Tolerances: the discrepancy at the default dt = 1e-3 s is the truncation
// error of RK4, which was measured (max over the checkpoints) as
//     release_45_60            9.1e-11   -> tolerance 1e-9   (~10x)
//     large_amplitude          5.6e-10   -> tolerance 1e-8   (~15x)
//     rotating_wraps_angles    4.1e-8    -> tolerance 5e-7   (~12x)
// Any error in the equations (sign, coefficient) changes the trajectory by
// orders of magnitude more than these tolerances.
std::vector<ReferenceCase> reference_cases() {
  return {
      {"release_45_60",
       {0.7853981633974483, 1.0471975511965976, 0., 0.},
       {{0.5,
         {0.29317459520204125, 0.49039810403488659, -1.4028232609573428,
          -2.5324437496107377}},
        {1.0,
         {-0.50647009028914791, -0.70517224132566925, -1.7263411633491399,
          -1.2404204436786146}},
        {2.0,
         {-0.089881289942947931, -0.15555809441824128, 0.96183102717628888,
          3.5099990750135501}},
        {3.0,
         {0.64193412502461678, 0.8577920301958023, -1.6488474901334773,
          -0.35466203771005855}}},
       1e-9},

      {"large_amplitude",
       {2.0, -1.0, 0.5, -0.3},
       {{0.5,
         {1.1252487781930083, -1.0836983084384373, -3.5645759797464649,
          1.3126009541183692}},
        {1.0,
         {-1.3007509735980343, 1.049945482513281, -3.1158961404025152,
          1.3061324591644754}},
        {2.0,
         {-0.19572218864888946, 0.65118339659544611, 5.8663772625244732,
          -6.5270716049302093}}},
       1e-8},

      // Angles go beyond +-pi several times (up to ~15 rad ~ 2.4 turns):
      // exercises the wrap-around in evolution().
      {"rotating_wraps_angles",
       {0., 0., 10., 6.},
       {{0.5,
         {3.875206316491671, 3.606138237190434, 6.9396255617883469,
          7.4129659142231272}},
        {1.0,
         {7.6579590106421174, 7.8980522025732558, 7.3129470684490041,
          8.6262552627156008}},
        {2.0,
         {15.40584168465389, 15.263083209953972, 6.4547083849104157,
          7.7339999774505657}}},
       5e-7},
  };
}

} // namespace

TEST_CASE("trajectories agree with independent high-accuracy references") {
  for (auto const &c : reference_cases()) {
    pnd::State initial = c.initial;
    pnd::DoublePendulum pend{initial};

    int done = 0; // steps already performed
    for (auto const &checkpoint : c.checkpoints) {
      int const target = tu::steps_for(checkpoint.time, pnd::constants::dt);
      for (; done < target; ++done) {
        pend.evolution();
      }

      double const error =
          tu::state_distance(pend.state(), checkpoint.expected);
      INFO(c.name << " at t = " << checkpoint.time << " s");
      CHECK_LT(error, c.tolerance);
    }
  }
}

// ---------------------------------------------------------------------------
// Angle wrapping
// ---------------------------------------------------------------------------
TEST_CASE("angles are wrapped into [-pi, pi] without changing the physics") {
  SUBCASE("range of the angles during a fast rotation") {
    // Both rods spin through several full turns: the angles must stay in
    // [-pi, pi] at every step.
    //
    // Staying in range is not enough: shifting an angle by pi instead of 2 pi
    // would also land in range, but would change the physical state. A correct
    // wrap leaves sin(theta) and cos(theta) untouched, so between consecutive
    // steps they can change by at most |Delta theta| ~ |omega| dt (|sin'| and
    // |cos'| are <= 1). The bound uses the largest |omega| of the run, with a
    // 10% margin for the variation of omega inside a step.
    pnd::State initial{0., 0., 10., 6.};
    pnd::DoublePendulum pend{initial};

    bool in_range = true;
    bool wrapped_at_least_once = false;
    double max_trig_change = 0.;
    double max_omega = 0.;
    for (int i = 0; i < 2000; ++i) {
      pnd::State const before = pend.state();
      pend.evolution();
      pnd::State const after = pend.state();

      in_range = in_range && std::abs(after.theta1) <= tu::pi &&
                 std::abs(after.theta2) <= tu::pi;
      // A jump of about 2 pi between consecutive steps can only be the wrap.
      wrapped_at_least_once = wrapped_at_least_once ||
                              std::abs(after.theta1 - before.theta1) > tu::pi ||
                              std::abs(after.theta2 - before.theta2) > tu::pi;

      max_trig_change = std::max(
          {max_trig_change,
           std::abs(std::sin(after.theta1) - std::sin(before.theta1)),
           std::abs(std::cos(after.theta1) - std::cos(before.theta1)),
           std::abs(std::sin(after.theta2) - std::sin(before.theta2)),
           std::abs(std::cos(after.theta2) - std::cos(before.theta2))});
      max_omega =
          std::max({max_omega, std::abs(before.omega1), std::abs(before.omega2),
                    std::abs(after.omega1), std::abs(after.omega2)});
    }
    CHECK(in_range);
    CHECK(wrapped_at_least_once); // the scenario really exercises the wrap
    CAPTURE(max_omega);
    CHECK_LT(max_trig_change, 1.1 * max_omega * pnd::constants::dt);
  }

  SUBCASE("theta and theta + 2 pi describe the same physical state") {
    // The equations depend on the angles only through sin and cos, hence two
    // initial conditions differing by 2 pi must evolve into the same physical
    // state. The first one starts close to pi and crosses it, so the wrap is
    // triggered. Rounding of 3.0 - 2 pi (~4e-16) is amplified only mildly in
    // this short, regular run: 1e-12 leaves a wide margin.
    pnd::State a{3.0, 0.5, 2.0, 0.};
    pnd::State b{3.0 - 2. * tu::pi, 0.5, 2.0, 0.};
    pnd::DoublePendulum pend_a{a};
    pnd::DoublePendulum pend_b{b};

    for (int i = 0; i < 500; ++i) {
      pend_a.evolution();
      pend_b.evolution();
    }
    CHECK_LT(tu::state_distance(pend_a.state(), pend_b.state()), 1e-12);
  }

  SUBCASE("an initial state several turns away is wrapped immediately") {
    pnd::DoublePendulum pend{{0.3 + 6. * tu::pi, -0.4 - 4. * tu::pi, 1., 2.}};
    CHECK(pend.state().theta1 == doctest::Approx(0.3));
    CHECK(pend.state().theta2 == doctest::Approx(-0.4));
    CHECK(pend.state().omega1 == 1.);
    CHECK(pend.state().omega2 == 2.);
  }
}

// ---------------------------------------------------------------------------
// Input validation (the simulation must fail loudly, not silently diverge)
// ---------------------------------------------------------------------------
TEST_CASE("non-physical input is rejected") {
  double const nan = std::numeric_limits<double>::quiet_NaN();
  double const inf = std::numeric_limits<double>::infinity();

  auto construct = [](pnd::State const &state) {
    pnd::DoublePendulum pend{state};
    (void)pend;
  };

  CHECK_NOTHROW(construct({0.1, 0.2, 0., 0.}));

  // state: all four components finite
  CHECK_THROWS_AS(construct({nan, 0., 0., 0.}), std::invalid_argument);
  CHECK_THROWS_AS(construct({0., inf, 0., 0.}), std::invalid_argument);
  CHECK_THROWS_AS(construct({0., 0., nan, 0.}), std::invalid_argument);
  CHECK_THROWS_AS(construct({0., 0., 0., -inf}), std::invalid_argument);

  // A velocity so large that omega^2 overflows makes the integration diverge:
  // evolution() has to detect it instead of propagating inf/NaN.
  pnd::DoublePendulum pend{{0., 0., 1e200, 0.}};
  CHECK_THROWS_AS(pend.evolution(), std::invalid_argument);
}

TEST_SUITE_END();
