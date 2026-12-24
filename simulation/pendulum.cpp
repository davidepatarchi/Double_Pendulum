#include "pendulum.hpp"

#include <cmath>
#include <stdexcept>

namespace pnd {
// STATE
State State::operator+(State const &state) {
  return {theta1 + state.theta1, theta2 + state.theta2, omega1 + state.omega1,
          omega2 + state.omega2};
}
State State::operator*(double x) {
  return {theta1 * x, theta2 * x, omega1 * x, omega2 * x};
}
// STATE

// DOUBLE PENDULUM
void DoublePendulum::check_state() {
  if (isfinite(state_.theta1) == false || isfinite(state_.theta2) == false ||
      isfinite(state_.omega1) == false || isfinite(state_.omega2) == false) {
    throw std::invalid_argument("Error: invalid state");
  }
}

DoublePendulum::DoublePendulum(State &state) : state_{state} { check_state(); }

double DoublePendulum::pos_x1(double origin_x) {
  return origin_x + std::sin(state_.theta1);
}
double DoublePendulum::pos_y1(double origin_y) {
  return origin_y - std::cos(state_.theta1);
}
double DoublePendulum::pos_x2(double origin_x) {
  return origin_x + std::sin(state_.theta2);
}
double DoublePendulum::pos_y2(double origin_y) {
  return origin_y - std::cos(state_.theta2);
}

State &DoublePendulum::state() { return state_; }

State DoublePendulum::derive(State const &state) {
  double m1 = 1.;
  double m2 = 1.;
  double L1 = 1.;
  double L2 = 1.;
  double th1 = state.theta1;
  double th2 = state.theta2;
  double w1 = state.omega1;
  double w2 = state.omega2;
  double delta = th1 - th2;
  State derived;

  derived.theta1 = w1;
  derived.theta2 = w2;
  derived.omega1 = (-m2 * L1 * w1 * w1 * std::sin(delta) * std::cos(delta) +
                    m2 * constants::g * std::sin(th2) * std::cos(delta) -
                    m2 * L2 * w2 * w2 * std::sin(delta) -
                    (m1 + m2) * constants::g * std::sin(th1)) /
                   (L1 * (m1 + m2 * std::sin(delta) * std::sin(delta)));
  derived.omega2 =
      ((m1 + m2) * (L1 * w1 * w1 * std::sin(delta) +
                    constants::g * std::sin(th1) * std::cos(delta) -
                    constants::g * std::sin(th2)) +
       m2 * L2 * w2 * w2 * std::sin(delta) * std::cos(delta)) /
      (L2 * (m1 + m2 * std::sin(delta) * std::sin(delta)));

  return derived;
}

void DoublePendulum::evolution(double dt) {
  // RK4 evolution
  State k1 = derive(state_);
  State k2 = derive(state_ + k1 * (dt / 2));
  State k3 = derive(state_ + k2 * (dt / 2));
  State k4 = derive(state_ + k3 * dt);

  state_ = state_ + (k1 + k2 * 2. + k3 * 2. + k4) * (dt / 6);

  check_state();
  if (state_.theta1 < -std::numbers::pi) {
    state_.theta1 += 2 * std::numbers::pi;
  }
  if (state_.theta1 > std::numbers::pi) {
    state_.theta1 -= 2 * std::numbers::pi;
  }
  if (state_.theta2 < -std::numbers::pi) {
    state_.theta2 += 2 * std::numbers::pi;
  }
  if (state_.theta2 > std::numbers::pi) {
    state_.theta2 -= 2 * std::numbers::pi;
  }
}
// PENDULUM

} // namespace pnd