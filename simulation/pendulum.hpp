#ifndef PENDULUM_HPP
#define PENDULUM_HPP

#include <numbers>

namespace pnd {
namespace constants {
inline constexpr double dt = 0.001;
inline constexpr double g = 9.81;
} // namespace constants

// Both masses and both rod lengths are equal to 1.
struct State {
  double theta1;
  double theta2;
  double omega1;
  double omega2;

  State operator+(State const &state) const;
  State operator*(double x) const;
};

class DoublePendulum {
private:
  State state_;
  void check_state() const;
  void wrap_angles();

public:
  explicit DoublePendulum(State const &state);

  // the "origin" of bob 1 is the pivot, the "origin" of bob 2 is bob 1
  double pos_x1(double origin_x) const;
  double pos_y1(double origin_y) const;
  double pos_x2(double origin_x) const;
  double pos_y2(double origin_y) const;

  State &state();

  State derive(State const &state) const;
  void evolution(double dt = constants::dt);
};

} // namespace pnd
#endif
