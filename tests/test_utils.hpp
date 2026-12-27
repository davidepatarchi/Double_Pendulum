#ifndef TEST_UTILS_HPP
#define TEST_UTILS_HPP

// Helpers shared by the test files.
//
// Everything here is written WITHOUT reusing the formulas of the code under
// test (pnd::DoublePendulum::derive): the reference
// implementations below follow different derivations, so that a mistake in
// the production code cannot be silently reproduced by the tests.

#include "pendulum.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <numbers>

namespace testutil {

inline constexpr double pi = std::numbers::pi;
inline constexpr double g = pnd::constants::g;

// The reference values in the tests (Python/sympy, see tests/reference) and the
// tolerances calibrated on the truncation error of RK4 assume these values.
// Fail at compile time, with an explicit message, if they ever change.
static_assert(pnd::constants::g == 9.81,
              "reference solutions assume g = 9.81 m/s^2: regenerate them with "
              "tests/reference/generate_reference.py");
static_assert(pnd::constants::dt == 1e-3,
              "tolerances of the default-dt tests were calibrated for "
              "dt = 1e-3 s: recalibrate them if the default time step changes");

// Number of steps of size dt that cover a time t.
inline int steps_for(double t, double dt) {
  return static_cast<int>(std::lround(t / dt));
}

// Signed difference of two angles, in (-pi, pi]. Angles are defined modulo
// 2 pi (the simulation wraps them), so they must never be subtracted directly.
inline double angle_difference(double a, double b) {
  return std::remainder(a - b, 2. * pi);
}

// Max-norm distance between two states (angles compared modulo 2 pi).
inline double state_distance(pnd::State const &a, pnd::State const &b) {
  return std::max({std::abs(angle_difference(a.theta1, b.theta1)),
                   std::abs(angle_difference(a.theta2, b.theta2)),
                   std::abs(a.omega1 - b.omega1),
                   std::abs(a.omega2 - b.omega2)});
}

// Angular accelerations from the Lagrange equations (m1 = m2 = L1 = L2 = 1)
// written in matrix form, M(theta) alpha = b(theta, omega):
//
//     M = | 2           cos(delta) |      delta = theta1 - theta2
//         | cos(delta)  1          |
//
//     b1 = -omega2^2 sin(delta) - 2 g sin(theta1)
//     b2 = +omega1^2 sin(delta) -   g sin(theta2)
//
// solved with Cramer's rule, a different route from the one in pendulum.cpp.
inline std::array<double, 2> reference_accelerations(pnd::State const &s) {
  double const delta = s.theta1 - s.theta2;
  double const c = std::cos(delta);
  double const sn = std::sin(delta);

  double const b1 = -s.omega2 * s.omega2 * sn - 2. * g * std::sin(s.theta1);
  double const b2 = s.omega1 * s.omega1 * sn - g * std::sin(s.theta2);

  double const det = 2. - c * c;
  return {(b1 - c * b2) / det, (2. * b2 - c * b1) / det};
}

// Mechanical energy E = T + V, with V = 0 at the rest position, computed from
// the Cartesian velocities and heights of the two bobs. It is not part of the
// library (the analysis is done in Python): the tests need it to check that the
// simulation conserves it.
inline double energy(pnd::State const &s) {
  double const v1x = s.omega1 * std::cos(s.theta1);
  double const v1y = s.omega1 * std::sin(s.theta1);
  double const v2x = v1x + s.omega2 * std::cos(s.theta2);
  double const v2y = v1y + s.omega2 * std::sin(s.theta2);
  double const kinetic =
      0.5 * (v1x * v1x + v1y * v1y) + 0.5 * (v2x * v2x + v2y * v2y);
  double const h1 = 1. - std::cos(s.theta1);
  double const h2 = h1 + 1. - std::cos(s.theta2);
  return kinetic + g * (h1 + h2);
}

// A small deterministic grid of generic states (no RNG: reproducible on every
// platform). It includes zero and non-zero velocities and angles on both
// sides of the vertical.
inline constexpr std::array<double, 4> grid_angles{-2.8, -1.1, 0.4, 2.0};
inline constexpr std::array<double, 3> grid_omega1{-3.0, 0.0, 0.7};
inline constexpr std::array<double, 3> grid_omega2{-2.0, 0.0, 1.9};

template <typename Callable> void for_each_grid_state(Callable &&callable) {
  for (double th1 : grid_angles) {
    for (double th2 : grid_angles) {
      for (double w1 : grid_omega1) {
        for (double w2 : grid_omega2) {
          callable(pnd::State{th1, th2, w1, w2});
        }
      }
    }
  }
}

} // namespace testutil

#endif
