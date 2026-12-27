#include "pendulum.hpp"

#include <cmath>
#include <stdexcept>

namespace pnd {
// STATE
State State::operator+(State const &state) const {
  return {theta1 + state.theta1, theta2 + state.theta2, omega1 + state.omega1,
          omega2 + state.omega2};
}
State State::operator*(double x) const {
  return {theta1 * x, theta2 * x, omega1 * x, omega2 * x};
}
// STATE

// DOUBLE PENDULUM
void DoublePendulum::check_state() const {
  if (!std::isfinite(state_.theta1) || !std::isfinite(state_.theta2) ||
      !std::isfinite(state_.omega1) || !std::isfinite(state_.omega2)) {
    throw std::invalid_argument("Error: invalid state");
  }
}

// brings the angles back to [-pi, pi], however many turns away they are
void DoublePendulum::wrap_angles() {
  state_.theta1 = std::remainder(state_.theta1, 2. * std::numbers::pi);
  state_.theta2 = std::remainder(state_.theta2, 2. * std::numbers::pi);
}

DoublePendulum::DoublePendulum(State const &state) : state_{state} {
  check_state();
  wrap_angles();
}

double DoublePendulum::pos_x1(double origin_x) const {
  return origin_x + std::sin(state_.theta1);
}
double DoublePendulum::pos_y1(double origin_y) const {
  return origin_y - std::cos(state_.theta1);
}
double DoublePendulum::pos_x2(double origin_x) const {
  return origin_x + std::sin(state_.theta2);
}
double DoublePendulum::pos_y2(double origin_y) const {
  return origin_y - std::cos(state_.theta2);
}

State &DoublePendulum::state() { return state_; }

// Equations of motion for m1 = m2 = 1 and L1 = L2 = 1
State DoublePendulum::derive(State const &state) const {
  double const th1 = state.theta1;
  double const th2 = state.theta2;
  double const w1 = state.omega1;
  double const w2 = state.omega2;
  double const s = std::sin(th1 - th2);
  double const c = std::cos(th1 - th2);
  double const denominator = 1. + s * s;

  double const alpha1 = (-w1 * w1 * s * c + constants::g * std::sin(th2) * c -
                         w2 * w2 * s - 2. * constants::g * std::sin(th1)) /
                        denominator;
  double const alpha2 = (2. * (w1 * w1 * s + constants::g * std::sin(th1) * c -
                               constants::g * std::sin(th2)) +
                         w2 * w2 * s * c) /
                        denominator;

  return {w1, w2, alpha1, alpha2};
}

void DoublePendulum::evolution(double dt) {
  // RK4 evolution
  State const k1 = derive(state_);
  State const k2 = derive(state_ + k1 * (dt / 2));
  State const k3 = derive(state_ + k2 * (dt / 2));
  State const k4 = derive(state_ + k3 * dt);

  state_ = state_ + (k1 + k2 * 2. + k3 * 2. + k4) * (dt / 6);

  check_state();
  wrap_angles();
}
// PENDULUM

} // namespace pnd
