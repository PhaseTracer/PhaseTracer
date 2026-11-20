// ====================================================================
// This file is part of PhaseTracer

// This program is free software: you can redistribute it and/or modify
// it under the terms of the GNU General Public License as published by
// the Free Software Foundation, either version 3 of the License, or
// (at your option) any later version.

// This program is distributed in the hope that it will be useful,
// but WITHOUT ANY WARRANTY; without even the implied warranty of
// MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
// GNU General Public License for more details.

// You should have received a copy of the GNU General Public License
// along with this program.  If not, see <http://www.gnu.org/licenses/>.
// ====================================================================

#include "bindings.hpp"

#include <string>

using PhaseTracer::FalseVacuumDecayRate;

void bind_false_vacuum_decay_rate(py::module_ &m) {

  py::class_<FalseVacuumDecayRate, std::shared_ptr<FalseVacuumDecayRate>> cls(
      m, "FalseVacuumDecayRate",
      "Splined bounce action S(T) and decay rate Gamma(T) of one transition.\n\n"
      "    dr = FalseVacuumDecayRate(transition, ac)\n"
      "    dr.t_min, dr.t_max = transition.false_phase.T[0], transition.TC\n"
      "    dr.calculate()\n\n"
      "Also obtained from ThermalParameterSet.decay_rate(). Keeps the transition and the\n"
      "ActionCalculator alive.");

  cls.def(py::init([](const PhaseTracer::Transition &transition, const PhaseTracer::ActionCalculator &ac) {
            return std::make_shared<FalseVacuumDecayRate>(transition, ac);
          }),
          py::arg("transition"), py::arg("action_calculator"), py::keep_alive<1, 2>(), py::keep_alive<1, 3>());

  cls.def("calculate", &FalseVacuumDecayRate::calculate, long_call(),
          "Evaluate the action on spline_evaluations temperatures in [t_min, t_max] and spline it")
      .def("is_calculated", &FalseVacuumDecayRate::is_calculated)
      .def("get_action", &FalseVacuumDecayRate::get_action, py::arg("T"), "Bounce action S(T)")
      .def("get_action_deriv", &FalseVacuumDecayRate::get_action_deriv, py::arg("T"), "dS/dT")
      .def("get_action_double_deriv", &FalseVacuumDecayRate::get_action_double_deriv, py::arg("T"), "d2S/dT2")
      .def("get_gamma", &FalseVacuumDecayRate::get_gamma, py::arg("T"), "Decay rate per unit volume Gamma(T)")
      .def("get_prefactor", &FalseVacuumDecayRate::get_prefactor, py::arg("T"))
      .def("decay_rate_prefactor", &FalseVacuumDecayRate::decay_rate_prefactor, py::arg("T"), py::arg("action_on_T"),
           py::arg("bounce"), "The prefactor the decay rate uses, for a given bounce")
      .def("get_bubble_profile", &FalseVacuumDecayRate::get_bubble_profile, py::arg("T"), long_call(),
           "Bubble profile (an ActionResult) at T")
      .def("write", &FalseVacuumDecayRate::write, py::arg("filename"), py::arg("n_steps") = 100, long_call(),
           "Write T, action, prefactor and rate to a CSV file");

  cls.PT_PROPERTY(FalseVacuumDecayRate, t_min)
      .PT_PROPERTY(FalseVacuumDecayRate, t_max)
      .PT_PROPERTY(FalseVacuumDecayRate, spline_evaluations)
      .PT_PROPERTY(FalseVacuumDecayRate, warm_start_chunk_size)
      .PT_PROPERTY(FalseVacuumDecayRate, smoothing_window)
      .PT_PROPERTY(FalseVacuumDecayRate, smoothing_order)
      .PT_PROPERTY(FalseVacuumDecayRate, laurent_tail)
      .def_property("prefactor_function", &FalseVacuumDecayRate::get_prefactor_function,
                    &FalseVacuumDecayRate::set_prefactor_function,
                    "Callable[[float T, float S_over_T, ActionResult], float] giving the prefactor; set before calculate()")
      .def("get_prefactor_function", &FalseVacuumDecayRate::get_prefactor_function)
      .def("set_prefactor_function", &FalseVacuumDecayRate::set_prefactor_function, py::arg("prefactor_function"));

  cls.def("__repr__", [](const FalseVacuumDecayRate &dr) {
    std::ostringstream out;
    out << "<FalseVacuumDecayRate T in [" << dr.get_t_min() << ", " << dr.get_t_max()
        << "] calculated=" << (dr.is_calculated() ? "True" : "False") << ">";
    return out.str();
  });
}
