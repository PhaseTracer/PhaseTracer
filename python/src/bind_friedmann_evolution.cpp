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

#include <cmath>
#include <string>

using PhaseTracer::FriedmannEvolution;

void bind_friedmann_evolution(py::module_ &m) {

  py::class_<PhaseTracer::FriedmannSystem>(
      m, "FriedmannSystem",
      "Solution of the Friedmann equations on the time grid: energy (e), pressure (p), enthalpy (w) and\n"
      "entropy (s) of the true (_t) and false (_f) phases, temperatures, Hubble rate, scale factor,\n"
      "decay rate, action and the integrals I_0..I_3")
      .def_readonly("log_time", &PhaseTracer::FriedmannSystem::log_time)
      .def_readonly("time", &PhaseTracer::FriedmannSystem::time)
      .def_readonly("e_t", &PhaseTracer::FriedmannSystem::e_t)
      .def_readonly("p_t", &PhaseTracer::FriedmannSystem::p_t)
      .def_readonly("w_t", &PhaseTracer::FriedmannSystem::w_t)
      .def_readonly("s_t", &PhaseTracer::FriedmannSystem::s_t)
      .def_readonly("e_f", &PhaseTracer::FriedmannSystem::e_f)
      .def_readonly("p_f", &PhaseTracer::FriedmannSystem::p_f)
      .def_readonly("w_f", &PhaseTracer::FriedmannSystem::w_f)
      .def_readonly("s_f", &PhaseTracer::FriedmannSystem::s_f)
      .def_readonly("T_f", &PhaseTracer::FriedmannSystem::T_f)
      .def_readonly("T_t", &PhaseTracer::FriedmannSystem::T_t)
      .def_readonly("hubble", &PhaseTracer::FriedmannSystem::hubble)
      .def_readonly("a", &PhaseTracer::FriedmannSystem::a)
      .def_readonly("gamma", &PhaseTracer::FriedmannSystem::gamma)
      .def_readonly("action", &PhaseTracer::FriedmannSystem::action)
      .def_readonly("I_0", &PhaseTracer::FriedmannSystem::I_0)
      .def_readonly("I_1", &PhaseTracer::FriedmannSystem::I_1)
      .def_readonly("I_2", &PhaseTracer::FriedmannSystem::I_2)
      .def_readonly("I_3", &PhaseTracer::FriedmannSystem::I_3)
      .def_readonly("nucleation_rate", &PhaseTracer::FriedmannSystem::nucleation_rate)
      .def_readonly("number_density", &PhaseTracer::FriedmannSystem::number_density)
      .def_readonly("mean_bubble_radius", &PhaseTracer::FriedmannSystem::mean_bubble_radius) 
      .def("write", &PhaseTracer::FriedmannSystem::write, py::arg("filename"), py::arg("vw") = 1. / std::sqrt(3.));

  py::class_<PhaseTracer::LifetimeDistribution>(m, "LifetimeDistribution", "Distribution of bubble lifetimes")
      .def_readonly("timescale", &PhaseTracer::LifetimeDistribution::timescale)
      .def_readonly("mean_lifetime", &PhaseTracer::LifetimeDistribution::mean_lifetime)
      .def_readonly("chi_values", &PhaseTracer::LifetimeDistribution::chi_values)
      .def_readonly("lifetime_values", &PhaseTracer::LifetimeDistribution::lifetime_values)
      .def_readonly("distribution_values", &PhaseTracer::LifetimeDistribution::distribution_values);

  py::class_<FriedmannEvolution, std::shared_ptr<FriedmannEvolution>> cls(
      m, "FriedmannEvolution",
      "Evolves the Friedmann equations through a transition and finds its milestones.\n\n"
      "    fe = FriedmannEvolution(decay_rate, eos)   # both calculated\n"
      "    fe.vw = 0.6\n"
      "    fe.solve()\n\n"
      "Also obtained from ThermalParameterSet.friedmann_evolution(). Keeps the decay rate and the\n"
      "equation of state alive.");

  cls.def(py::init([](PhaseTracer::FalseVacuumDecayRate &decay_rate, PhaseTracer::EquationOfState &eos) {
            return std::make_shared<FriedmannEvolution>(decay_rate, eos);
          }),
          py::arg("decay_rate"), py::arg("eos"), py::keep_alive<1, 2>(), py::keep_alive<1, 3>());

  cls.def("solve", &FriedmannEvolution::solve, long_call(), "Solve the Friedmann system")
      .def("is_solved", &FriedmannEvolution::is_solved)
      .def("compute_milestones", &FriedmannEvolution::compute_milestones, long_call())
      .def("compute_nucleation_history", &FriedmannEvolution::compute_nucleation_history, py::arg("t_min"),
           py::arg("t_max"), long_call())
      .def("get_hubble_rate", py::overload_cast<const double &>(&FriedmannEvolution::get_hubble_rate, py::const_),
           py::arg("T_false"))
      .def("get_time_temperature_false", &FriedmannEvolution::get_time_temperature_false, py::arg("T_false"))
      .def("get_scale_factor", &FriedmannEvolution::get_scale_factor, py::arg("T_false"))
      .def("get_scale_factor_ratio", &FriedmannEvolution::get_scale_factor_ratio, py::arg("T_top"), py::arg("T_bottom"))
      .def("get_false_vacuum_fraction", &FriedmannEvolution::get_false_vacuum_fraction, py::arg("T_false"))
      .def("get_false_vacuum_fraction_deriv", &FriedmannEvolution::get_false_vacuum_fraction_deriv, py::arg("T_false"))
      .def("get_nucleation_rate", &FriedmannEvolution::get_nucleation_rate, py::arg("T_false"))
      .def("get_bubble_density", &FriedmannEvolution::get_bubble_density, py::arg("T_false"))
      .def("get_mean_bubble_radius", &FriedmannEvolution::get_mean_bubble_radius, py::arg("T_false"))
      .def("get_t", &FriedmannEvolution::get_t, py::arg("T"))
      .def("get_T_true", &FriedmannEvolution::get_T_true, py::arg("T"))
      .def("get_action_expansion", &FriedmannEvolution::get_action_expansion, py::arg("T_false"))
      .def("get_t_min", &FriedmannEvolution::get_t_min)
      .def("get_t_max", &FriedmannEvolution::get_t_max)
      .def_property_readonly("t_min", &FriedmannEvolution::get_t_min)
      .def_property_readonly("t_max", &FriedmannEvolution::get_t_max)
      .def("get_transition_milestone", &FriedmannEvolution::get_transition_milestone, py::arg("type"), long_call())
      .def("get_lifetime_distribution", &FriedmannEvolution::get_lifetime_distribution, py::arg("timescale"),
           py::arg("lifetime_min_fraction") = 1e-6, long_call())
      .def_readonly("early_exit", &FriedmannEvolution::early_exit)
      .def_readonly("system", &FriedmannEvolution::system)
      .def_readonly("onset_milestone", &FriedmannEvolution::onset_milestone)
      .def_readonly("percolation_milestone", &FriedmannEvolution::percolation_milestone)
      .def_readonly("completion_milestone", &FriedmannEvolution::completion_milestone)
      .def_readonly("nucleation_milestone", &FriedmannEvolution::nucleation_milestone)
      .def_readonly("nucleation_history", &FriedmannEvolution::nucleation_history);

  cls.PT_PROPERTY(FriedmannEvolution, volume_term_integration_steps)
      .PT_PROPERTY(FriedmannEvolution, use_bag_dtdT)
      .PT_PROPERTY(FriedmannEvolution, vw)
      .PT_PROPERTY(FriedmannEvolution, percolation_target)
      .PT_PROPERTY(FriedmannEvolution, completion_target)
      .PT_PROPERTY(FriedmannEvolution, onset_target)
      .PT_PROPERTY(FriedmannEvolution, nucleation_target)
      .PT_PROPERTY(FriedmannEvolution, temperature_abs_tol)
      .PT_PROPERTY(FriedmannEvolution, ode_abs_tol)
      .PT_PROPERTY(FriedmannEvolution, ode_rel_tol)
      .PT_PROPERTY(FriedmannEvolution, ode_max_step)
      .PT_PROPERTY(FriedmannEvolution, root_tol)
      .PT_PROPERTY(FriedmannEvolution, initial_temperature_offset);

  cls.def("__repr__", [](const FriedmannEvolution &fe) {
    std::ostringstream out;
    out << "<FriedmannEvolution solved=" << (fe.is_solved() ? "True" : "False") << " vw=" << fe.get_vw() << ">";
    return out.str();
  });
}
