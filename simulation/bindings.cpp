
#include "simulation.hpp"
#include <pybind11/pybind11.h>

namespace py = pybind11;

PYBIND11_MODULE(pendulum_sim, m) {
  m.doc() = "Double pendulum simulation";

  m.def("simulation", &simulation, py::arg("theta1"), py::arg("theta2"),
        py::arg("filename"), py::arg("dt"), py::arg("n_steps"),
        py::call_guard<py::gil_scoped_release>());
}
