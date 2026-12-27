// Tests of the mechanical energy E = T + V (tu::energy):
//   - agreement of the test formula with the symbolic values,
//   - consistency of the energy with the equations of motion (dE/dt = 0),
//   - conservation during a simulation and scaling of the drift with dt.

#include "test_utils.hpp"

#include <doctest/doctest.h>

#include <algorithm>
#include <array>
#include <cmath>

namespace tu = testutil;

namespace {

// Largest |E(t) - E(0)| / E(0) over a simulation of the given duration.
double max_relative_energy_drift(pnd::State const &initial, double dt,
                                 double duration) {
  pnd::DoublePendulum pend{initial};
  double const e0 = tu::energy(pend.state());

  double max_drift = 0.;
  int const steps = tu::steps_for(duration, dt);
  for (int i = 0; i < steps; ++i) {
    pend.evolution(dt);
    max_drift =
        std::max(max_drift, std::abs(tu::energy(pend.state()) - e0) / e0);
  }
  return max_drift;
}

} // namespace

TEST_SUITE_BEGIN("energy");

TEST_CASE("energy of the reference states matches the symbolic value") {
  // Computed independently with sympy from the Lagrangian
  // (tests/reference/generate_reference.py).
  struct Reference {
    pnd::State state;
    double energy;
  };
  std::array<Reference, 3> const references{{
      {{0.7853981633974483, 1.0471975511965976, 0., 0.}, 10.651564953119934},
      {{2.0, -1.0, 0.5, -0.3}, 32.737934186978549},
      {{0., 0., 10., 6.}, 178.},
  }};

  CHECK(tu::energy({0., 0., 0., 0.}) == 0.);
  for (auto const &r : references) {
    CHECK(tu::energy(r.state) == doctest::Approx(r.energy).epsilon(1e-13));
  }
}

TEST_CASE("total energy is a first integral of the equations of motion") {
  // For the exact dynamics dE/dt = 0. Along the vector field f = derive(s),
  //   dE/dt = (E(s + h f) - E(s - h f)) / (2 h) + O(h^2).
  // It holds only if the energy and derive() describe the SAME system, so it
  // catches a sign or coefficient error in the equations.
  //
  // h = 1e-5: truncation error O(h^2) ~ 1e-10 and rounding error
  // ~ eps E / h ~ 1e-9. Tolerance: 1e-6 of the natural energy rate
  // 4 g (1 + |omega1| + |omega2|).
  constexpr double h = 1e-5;
  constexpr double relative_tolerance = 1e-6;
  pnd::DoublePendulum const pend{{0., 0., 0., 0.}};

  tu::for_each_grid_state([&](pnd::State const &s) {
    pnd::State const f = pend.derive(s);
    double const dedt =
        (tu::energy(s + f * h) - tu::energy(s + f * (-h))) / (2. * h);
    double const scale =
        4. * tu::g * (1. + std::abs(s.omega1) + std::abs(s.omega2));
    INFO("state=(" << s.theta1 << ", " << s.theta2 << ", " << s.omega1 << ", "
                   << s.omega2 << ")");
    CHECK(std::abs(dedt) < relative_tolerance * scale);
  });
}

TEST_CASE("energy is conserved over 5 s at the default time step") {
  // The system is conservative, so E(t) = E(0) exactly. The integrator is RK4,
  // which is NOT symplectic: the energy error is not zero, it is the
  // truncation error ~ C dt^4 (its scaling is verified in the next test).
  // Tolerances are tied to the measured error at dt = 1e-3 s (max over 5 s)
  // with a margin of ~60-70x:
  //
  //   case                          measured    tolerance
  //   released at 45/60 deg         7.2e-13     5e-11
  //   large amplitude               1.8e-9      1e-7
  //   chaotic, near inverted        3.5e-9      2e-7
  //   fast rotation (wraps angles)  7.0e-10     5e-8
  struct Case {
    char const *name;
    pnd::State initial;
    double tolerance;
  };
  std::array<Case, 4> const cases{{
      {"released at 45/60 deg",
       {0.7853981633974483, 1.0471975511965976, 0., 0.},
       5e-11},
      {"large amplitude", {2.0, -1.0, 0.5, -0.3}, 1e-7},
      {"chaotic, near the inverted position", {3.0, 2.5, 0., 0.}, 2e-7},
      {"fast rotation", {0., 0., 6., -4.}, 5e-8},
  }};

  for (auto const &c : cases) {
    double const drift =
        max_relative_energy_drift(c.initial, pnd::constants::dt, 5.);
    INFO(c.name);
    CHECK_LT(drift, c.tolerance);
  }
}

TEST_CASE("energy drift scales as dt^4 (RK4 truncation error)") {
  // Halving dt must reduce the error of a 4th-order method by 2^4 = 16 (about
  // 15.6 is measured here). Euler would give 2, RK2 4, RK3 8. The window
  // [12, 20] corresponds to an order between 3.6 and 4.3.
  pnd::State const initial{2.0, -1.0, 0.5, -0.3};

  double const drift_coarse = max_relative_energy_drift(initial, 2e-3, 5.);
  double const drift_middle = max_relative_energy_drift(initial, 1e-3, 5.);
  double const drift_fine = max_relative_energy_drift(initial, 5e-4, 5.);

  // Must stay well above the rounding noise floor of E (~1e-15), otherwise the
  // ratio would measure rounding instead of truncation error.
  REQUIRE(drift_fine > 1e-12);

  double const ratio_coarse = drift_coarse / drift_middle;
  double const ratio_fine = drift_middle / drift_fine;
  CAPTURE(drift_coarse);
  CAPTURE(drift_middle);
  CAPTURE(drift_fine);
  CHECK(ratio_coarse > 12.);
  CHECK(ratio_coarse < 20.);
  CHECK(ratio_fine > 12.);
  CHECK(ratio_fine < 20.);
}

TEST_SUITE_END();
