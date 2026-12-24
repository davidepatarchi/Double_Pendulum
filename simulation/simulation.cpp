#include "simulation.hpp"
#include "pendulum.hpp"

#include <fstream>
#include <iomanip>
#include <stdexcept>

void simulation(double theta1, double theta2, const std::string &filename,
                double dt, long n_steps) {
  theta1 *= std::numbers::pi / 180.;
  theta2 *= std::numbers::pi / 180.;

  std::ofstream file(filename);
  if (!file.is_open())
    throw std::runtime_error("Could not open " + filename);

  file << std::setprecision(17);
  file << "Theta1,Theta2,Omega1,Omega2\n";

  pnd::State state{theta1, theta2, 0., 0.};
  pnd::DoublePendulum pend{state};

  auto write_row = [&]() {
    file << pend.state().theta1 << ',' << pend.state().theta2 << ','
         << pend.state().omega1 << ',' << pend.state().omega2 << '\n';
  };

  // write_row(0.); // stato iniziale
  for (long i = 0; i < n_steps; ++i) {
    pend.evolution(dt);
    write_row();
  }
}
