#ifndef PENDULUM_HPP
#define PENDULUM_HPP

#include <numbers>

namespace pnd {
namespace constants {
inline constexpr double dt = 0.001;
inline constexpr double g = 9.81;
} // namespace constants

struct State {
  double theta1;
  double theta2;
  double omega1;
  double omega2;

  State operator+(State const &state);
  State operator*(double x);
};

class DoublePendulum {
private:
  State state_;
  void check_state();

public:
  DoublePendulum(State &state);

  double pos_x1(double origin_x1);
  double pos_y1(double origin_y1);
  double pos_x2(double origin_x);
  double pos_y2(double origin_x);

  State &state();

  State derive(State const &state);
  void evolution(double dt = constants::dt);
};

} // namespace pnd
#endif
