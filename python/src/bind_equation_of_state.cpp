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

using PhaseTracer::EquationOfState;

void bind_equation_of_state(py::module_ &m) {

  py::class_<EquationOfState, std::shared_ptr<EquationOfState>> cls(
      m, "EquationOfState",
      "Equation of state in the false and true phases of one transition, in closed form from splines of V(T).\n"
      "Pair-valued getters return (false phase, true phase); *_plus is the false phase, *_minus the true phase.\n\n"
      "    eos = EquationOfState(transition)\n"
      "    eos.background_dof = 100        # set before calculate(), which captures it\n"
      "    eos.calculate()\n\n"
      "Also obtained from ThermalParameterSet.equation_of_state(). Keeps the transition alive.");

  cls.def(py::init([](const PhaseTracer::Transition &transition) { return std::make_shared<EquationOfState>(transition); }),
          py::arg("transition"), py::keep_alive<1, 2>());

  cls.def("calculate", &EquationOfState::calculate, long_call(),
          "Spline V(T) along each phase; background_dof and energy_norm are captured here")
      .def("is_calculated", &EquationOfState::is_calculated)
      .def("eval_false_potential", &EquationOfState::eval_false_potential, py::arg("T"), "(V, dV/dT, d2V/dT2) in the false phase")
      .def("eval_true_potential", &EquationOfState::eval_true_potential, py::arg("T"), "(V, dV/dT, d2V/dT2) in the true phase")
      .def("get_energy", &EquationOfState::get_energy, py::arg("T"))
      .def("get_pressure", &EquationOfState::get_pressure, py::arg("T"))
      .def("get_enthalpy", &EquationOfState::get_enthalpy, py::arg("T"))
      .def("get_entropy", &EquationOfState::get_entropy, py::arg("T"))
      .def("get_energy_derivs", &EquationOfState::get_energy_derivs, py::arg("T"))
      .def("get_pressure_derivs", &EquationOfState::get_pressure_derivs, py::arg("T"))
      .def("get_sound_speed", &EquationOfState::get_sound_speed, py::arg("T"))
      .def("get_theta", &EquationOfState::get_theta, py::arg("T"), py::arg("use_munu") = false)
      .def("get_energy_plus", &EquationOfState::get_energy_plus, py::arg("T"))
      .def("get_energy_minus", &EquationOfState::get_energy_minus, py::arg("T"))
      .def("get_pressure_plus", &EquationOfState::get_pressure_plus, py::arg("T"))
      .def("get_pressure_minus", &EquationOfState::get_pressure_minus, py::arg("T"))
      .def("get_enthalpy_plus", &EquationOfState::get_enthalpy_plus, py::arg("T"))
      .def("get_enthalpy_minus", &EquationOfState::get_enthalpy_minus, py::arg("T"))
      .def("get_entropy_plus", &EquationOfState::get_entropy_plus, py::arg("T"))
      .def("get_entropy_minus", &EquationOfState::get_entropy_minus, py::arg("T"))
      .def("get_energy_derivs_plus", &EquationOfState::get_energy_derivs_plus, py::arg("T"))
      .def("get_energy_derivs_minus", &EquationOfState::get_energy_derivs_minus, py::arg("T"))
      .def("get_pressure_derivs_plus", &EquationOfState::get_pressure_derivs_plus, py::arg("T"))
      .def("get_pressure_derivs_minus", &EquationOfState::get_pressure_derivs_minus, py::arg("T"))
      .def("get_sound_speed_plus", &EquationOfState::get_sound_speed_plus, py::arg("T"))
      .def("get_sound_speed_minus", &EquationOfState::get_sound_speed_minus, py::arg("T"))
      .def("get_theta_plus", &EquationOfState::get_theta_plus, py::arg("T"), py::arg("use_munu") = true)
      .def("get_theta_minus", &EquationOfState::get_theta_minus, py::arg("T"), py::arg("use_munu") = true)
      .def("write", &EquationOfState::write, py::arg("filename"), "Write the equation of state on n_temp temperatures");

  cls.PT_PROPERTY(EquationOfState, t_min)
      .PT_PROPERTY(EquationOfState, t_max)
      .PT_PROPERTY(EquationOfState, t_min_false)
      .PT_PROPERTY(EquationOfState, t_max_false)
      .PT_PROPERTY(EquationOfState, t_min_true)
      .PT_PROPERTY(EquationOfState, t_max_true)
      .PT_PROPERTY(EquationOfState, n_temp)
      .PT_PROPERTY(EquationOfState, background_dof)
      .PT_PROPERTY(EquationOfState, energy_norm);

  cls.def("__repr__", [](const EquationOfState &eos) {
    std::ostringstream out;
    out << "<EquationOfState T in [" << eos.get_t_min() << ", " << eos.get_t_max()
        << "] calculated=" << (eos.is_calculated() ? "True" : "False") << ">";
    return out.str();
  });
}
