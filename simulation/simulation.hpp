#pragma once
#include <string>

// Releases the pendulum at rest from (theta1, theta2), given in DEGREES,
// evolves it for n_steps steps of size dt [s] and writes the trajectory to
// `filename`.
//
// CSV columns: Theta1,Theta2 [rad, in [-pi, pi]], Omega1,Omega2 [rad/s].
// n_steps + 1 data rows: row i (starting from 0, the initial state) is the
// state at time t = i * dt.
//
// Throws std::invalid_argument for invalid input, std::runtime_error if the
// file cannot be written.
void simulation(double theta1, double theta2, const std::string &filename,
                double dt, long n_steps);
