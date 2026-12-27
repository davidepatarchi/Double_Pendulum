#include "simulation.hpp"
#include "pendulum.hpp"

#include <cmath>
#include <fstream>
#include <iomanip>
#include <limits>
#include <stdexcept>

void simulation(double theta1, double theta2, const std::string &filename,
                double dt, long n_steps) {
  if (!std::isfinite(dt) || dt <= 0.) {
    throw std::invalid_argument("Error: dt must be positive and finite");
  }
  if (n_steps < 0) {
    throw std::invalid_argument("Error: n_steps must not be negative");
  }

  // the pendulum is created (and the angles checked) before opening the file,
  // so that invalid input never overwrites existing data
  pnd::State const initial{theta1 * std::numbers::pi / 180.,
                           theta2 * std::numbers::pi / 180., 0., 0.};
  pnd::DoublePendulum pend{initial};

  std::ofstream file(filename);
  if (!file.is_open()) {
    throw std::runtime_error("Could not open " + filename);
  }

  // enough digits to read back exactly the same doubles
  file << std::setprecision(std::numeric_limits<double>::max_digits10);
  file << "Theta1,Theta2,Omega1,Omega2\n";

  auto write_row = [&]() {
    file << pend.state().theta1 << ',' << pend.state().theta2 << ','
         << pend.state().omega1 << ',' << pend.state().omega2 << '\n';
  };

  write_row(); // initial state, t = 0
  for (long i = 0; i < n_steps; ++i) {
    pend.evolution(dt);
    write_row();
  }

  file.flush();
  if (!file) {
    throw std::runtime_error("Error while writing " + filename);
  }
}
