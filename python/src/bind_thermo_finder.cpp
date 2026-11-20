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
#include <optional>
#include <utility>

using PhaseTracer::ThermalParameterSet;
using PhaseTracer::ThermoFinder;

namespace {

/** Aliasing pointer to a sub-object of a ThermalParameterSet, keeping the set alive */
template <typename T>
std::shared_ptr<T> part_of(const std::shared_ptr<ThermalParameterSet> &tps, T &part) {
  return std::shared_ptr<T>(tps, &part);
}

} // namespace

void bind_thermo_finder(py::module_ &m) {

  // ------------------------------------------------------------------ ThermalParameterSet

  py::class_<ThermalParameterSet, std::shared_ptr<ThermalParameterSet>> tps_cls(
      m, "ThermalParameterSet",
      "Thermal parameters of one transition: TC, the onset, nucleation, percolation and completion\n"
      "milestones, and the decay rate, equation of state and Friedmann evolution they came from.\n"
      "Usually obtained from ThermoFinder.get_thermal_parameters(); constructing one runs the whole calculation.");

  tps_cls
      .def(py::init([](const PhaseTracer::Transition &transition, const PhaseTracer::ActionCalculator &ac,
                       int action_spline_evaluations, int warm_start_chunk_size, int action_smoothing_window,
                       int action_smoothing_order, bool action_laurent_tail, int eos_spline_evaluations,
                       double eos_background_dof, double percolation_target, double completion_target,
                       double onset_target, double nucleation_target, bool use_bag_dtdT, double temperature_abs_tol,
                       double vw, PhaseTracer::FalseVacuumDecayRate::PrefactorFunction prefactor_function) {
             return run_without_gil([&] {
               return std::make_shared<ThermalParameterSet>(
                   transition, ac, action_spline_evaluations, warm_start_chunk_size, action_smoothing_window,
                   action_smoothing_order, action_laurent_tail, eos_spline_evaluations, eos_background_dof,
                   percolation_target, completion_target, onset_target, nucleation_target, use_bag_dtdT,
                   temperature_abs_tol, vw, prefactor_function);
             });
           }),
           py::arg("transition"), py::arg("action_calculator"), py::arg("action_spline_evaluations") = 50,
           py::arg("warm_start_chunk_size") = 0, py::arg("action_smoothing_window") = 0,
           py::arg("action_smoothing_order") = 3, py::arg("action_laurent_tail") = false,
           py::arg("eos_spline_evaluations") = 100, py::arg("eos_background_dof") = 0.0,
           py::arg("percolation_target") = 0.71, py::arg("completion_target") = 1e-8,
           py::arg("onset_target") = 1 - 1e-8, py::arg("nucleation_target") = 1.00, py::arg("use_bag_dtdT") = false,
           py::arg("temperature_abs_tol") = 1e-8, py::arg("vw") = 1 / std::sqrt(3.0),
           py::arg("prefactor_function") = py::none(), py::keep_alive<1, 3>(),
           "Compute the thermal parameters of a transition (copied) with an ActionCalculator (kept alive)")
      .def_readonly("TC", &ThermalParameterSet::TC)
      .def("get_TC", &ThermalParameterSet::get_TC)
      .def_readonly("onset", &ThermalParameterSet::onset)
      .def_readonly("nucleation", &ThermalParameterSet::nucleation)
      .def_readonly("percolation", &ThermalParameterSet::percolation)
      .def_readonly("completion", &ThermalParameterSet::completion)
      .def_readonly("profiles", &ThermalParameterSet::profiles,
                    "Thermal profiles (filled when ThermoFinder.compute_profiles is set)")
      .def_readonly("nucleation_history", &ThermalParameterSet::nucleation_history);

  // the owned sub-objects, under their C++ getter names and short aliases
  const auto decay_rate = [](const std::shared_ptr<ThermalParameterSet> &tps) {
    return part_of(tps, tps->get_decay_rate());
  };
  const auto equation_of_state = [](const std::shared_ptr<ThermalParameterSet> &tps) {
    return part_of(tps, tps->get_equation_of_state());
  };
  const auto friedmann_evolution = [](const std::shared_ptr<ThermalParameterSet> &tps) {
    return part_of(tps, tps->get_friedmann_evolution());
  };
  tps_cls.def("get_decay_rate", decay_rate, py::keep_alive<0, 1>(), "Splined action and decay rate (FalseVacuumDecayRate)")
      .def("decay_rate", decay_rate, py::keep_alive<0, 1>(), "Alias of get_decay_rate")
      .def("get_equation_of_state", equation_of_state, py::keep_alive<0, 1>(), "Equation of state")
      .def("equation_of_state", equation_of_state, py::keep_alive<0, 1>(), "Alias of get_equation_of_state")
      .def("get_friedmann_evolution", friedmann_evolution, py::keep_alive<0, 1>(), "Friedmann evolution")
      .def("friedmann_evolution", friedmann_evolution, py::keep_alive<0, 1>(), "Alias of get_friedmann_evolution")
      .def("__repr__", &repr_from_stream<ThermalParameterSet>);

  // ------------------------------------------------------------------ ThermoFinder

  py::class_<ThermoFinder, std::shared_ptr<ThermoFinder>> cls(
      m, "ThermoFinder",
      "Thermal parameters (milestones, alpha, beta/H, ...) of the transitions of a TransitionFinder.\n\n"
      "    tm = ThermoFinder(tf, ac, config.thermo_finder)\n"
      "    tm.find_thermal_parameters()\n"
      "    for tps in tm.get_thermal_parameters(): print(tps.percolation.temperature)\n\n"
      "The ThermoFinder takes a copy of the TransitionFinder, so build it after tf.find_transitions().\n"
      "It keeps the TransitionFinder and the ActionCalculator alive. find_thermal_parameters() only\n"
      "computes once.");

  cls.def(py::init([](PhaseTracer::TransitionFinder &tf, PhaseTracer::ActionCalculator &ac,
                      std::optional<PhaseTracer::ThermoFinderConfig> config) {
            auto tm = std::make_shared<ThermoFinder>(std::optional<PhaseTracer::TransitionFinder>(tf), ac);
            if (config) {
              PhaseTracer::apply(*config, *tm);
            }
            return tm;
          }),
          py::arg("transition_finder"), py::arg("action_calculator"), py::arg("config") = py::none(),
          py::keep_alive<1, 2>(), py::keep_alive<1, 3>())
      .def(py::init([](PhaseTracer::ActionCalculator &ac) { return std::make_shared<ThermoFinder>(ac); }),
           py::arg("action_calculator"), py::keep_alive<1, 2>(),
           "ThermoFinder without transitions: only get_thermal_parameter_set(transition) works");

  cls.def("find_thermal_parameters", &ThermoFinder::find_thermal_parameters, long_call(),
          "Compute the thermal parameters of the transitions that pass the filter")
      .def(
          "get_thermal_parameters",
          [](py::object self) {
            auto tm = self.cast<std::shared_ptr<ThermoFinder>>();
            run_without_gil([&] { tm->get_thermal_parameters(); });
            py::list sets;
            for (auto &tps : tm->thermal_parameters) {
              sets.append(cast_keeping_alive(std::shared_ptr<ThermalParameterSet>(tm, &tps), self));
            }
            return sets;
          },
          "Thermal parameters of each analysed transition (computing them if needed)")
      .def(
          "get_thermal_parameter_set",
          [](ThermoFinder &tm, const PhaseTracer::Transition &transition) {
            return run_without_gil(
                [&] { return std::make_shared<ThermalParameterSet>(tm.get_thermal_parameter_set(transition)); });
          },
          py::arg("transition"), py::keep_alive<0, 1>(), "Thermal parameters of one transition, with these settings")
      .def("get_failure_messages", &ThermoFinder::get_failure_messages,
           "Why transitions that passed the filter have no thermal parameters")
      .def_readonly("calculated_thermal_parameters", &ThermoFinder::calculated_thermal_parameters)
      .def("compute_thermal_profiles", &ThermoFinder::compute_thermal_profiles, py::arg("decay_rate"),
           py::arg("friedmann_evolution"), long_call())
      // physics helpers, as in C++
      .def("get_wall_velocity", &ThermoFinder::get_wall_velocity, py::arg("T"), py::arg("friedmann_evolution"),
           py::arg("eos"))
      .def("get_alpha", &ThermoFinder::get_alpha, py::arg("T"), py::arg("eos"), py::arg("use_munu") = false)
      .def("get_alpha_bar", &ThermoFinder::get_alpha_bar, py::arg("T"), py::arg("eos"), py::arg("friedmann_evolution"))
      .def("get_g_eff", &ThermoFinder::get_g_eff, py::arg("T"), py::arg("eos"))
      .def("get_h_eff", &ThermoFinder::get_h_eff, py::arg("T"), py::arg("eos"))
      .def("get_betaH", &ThermoFinder::get_betaH, py::arg("T"), py::arg("decay_rate"))
      .def("get_betaH_eff", &ThermoFinder::get_betaH_eff, py::arg("vw"), py::arg("cs"), py::arg("RsH"))
      .def("get_betaH_1", &ThermoFinder::get_betaH_1, py::arg("T"), py::arg("decay_rate"),
           py::arg("friedmann_evolution"))
      .def("get_betaH_2", &ThermoFinder::get_betaH_2, py::arg("T"), py::arg("decay_rate"),
           py::arg("friedmann_evolution"))
      .def("get_H", &ThermoFinder::get_H, py::arg("T"), py::arg("friedmann_evolution"))
      .def("get_we", &ThermoFinder::get_we, py::arg("T"), py::arg("eos"))
      .def("get_cs", &ThermoFinder::get_cs, py::arg("T"), py::arg("eos"), "(cs_plus, cs_minus)")
      .def("get_n", &ThermoFinder::get_n, py::arg("T"), py::arg("friedmann_evolution"))
      .def("get_Rbar", &ThermoFinder::get_Rbar, py::arg("T"), py::arg("friedmann_evolution"))
      .def("get_dt", &ThermoFinder::get_dt, py::arg("T"), py::arg("friedmann_evolution"));

  cls.PT_PROPERTY(ThermoFinder, default_print_style)
      .PT_PROPERTY(ThermoFinder, onset_print_setting)
      .PT_PROPERTY(ThermoFinder, percolation_print_setting)
      .PT_PROPERTY(ThermoFinder, nucleation_print_setting)
      .PT_PROPERTY(ThermoFinder, completion_print_setting)
      .PT_PROPERTY(ThermoFinder, update_percolation_temperature)
      .PT_PROPERTY(ThermoFinder, compute_profiles)
      .PT_PROPERTY(ThermoFinder, n_temp_profiles)
      .PT_PROPERTY(ThermoFinder, vw)
      .PT_PROPERTY(ThermoFinder, temperature_threshold)
      .PT_PROPERTY(ThermoFinder, vev_threshold)
      .PT_PROPERTY(ThermoFinder, default_validation_method)
      .PT_PROPERTY(ThermoFinder, transition_filter)
      .PT_PROPERTY(ThermoFinder, action_spline_evaluations)
      .PT_PROPERTY(ThermoFinder, warm_start_chunk_size)
      .PT_PROPERTY(ThermoFinder, action_smoothing_window)
      .PT_PROPERTY(ThermoFinder, action_smoothing_order)
      .PT_PROPERTY(ThermoFinder, action_laurent_tail)
      .PT_PROPERTY(ThermoFinder, eos_spline_evaluations)
      .PT_PROPERTY(ThermoFinder, eos_background_dof)
      .PT_PROPERTY(ThermoFinder, percolation_target)
      .PT_PROPERTY(ThermoFinder, completion_target)
      .PT_PROPERTY(ThermoFinder, onset_target)
      .PT_PROPERTY(ThermoFinder, nucleation_target)
      .PT_PROPERTY(ThermoFinder, use_bag_dtdT)
      .PT_PROPERTY(ThermoFinder, temperature_abs_tol)
      .def_property("prefactor_function", &ThermoFinder::get_prefactor_function, &ThermoFinder::set_prefactor_function,
                    "Callable[[float T, float S_over_T, ActionResult], float] for the decay-rate prefactor; None for "
                    "the default")
      .def("get_prefactor_function", &ThermoFinder::get_prefactor_function)
      .def("set_prefactor_function", &ThermoFinder::set_prefactor_function, py::arg("prefactor_function"));

  cls.def("__repr__", &repr_from_stream<ThermoFinder>);

  def_config_apply<PhaseTracer::ThermoFinderConfig, ThermoFinder>("ThermoFinder");
}
