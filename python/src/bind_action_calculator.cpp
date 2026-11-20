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

#include <optional>
#include <vector>

#include "logger.hpp"

using PhaseTracer::ActionCalculator;
using PhaseTracer::Phase;

void bind_action_calculator(py::module_ &m) {

  py::class_<ActionCalculator, std::shared_ptr<ActionCalculator>> cls(
      m, "ActionCalculator",
      "Bounce actions between phases or vacua.\n\n"
      "    ac = ActionCalculator(pf, config.action)\n\n"
      "The ActionCalculator takes a copy of the PhaseFinder, so build it after pf.find_phases();\n"
      "later changes to the PhaseFinder are not seen.");

  cls.def(py::init([](PhaseTracer::PhaseFinder &pf, std::optional<PhaseTracer::ActionCalculatorConfig> config) {
            if (pf.get_phases().empty()) {
              LOG(warning) << "ActionCalculator built from a PhaseFinder with no phases; it keeps a copy, so "
                              "call find_phases() first if actions between phases are needed";
            }
            auto ac = std::make_shared<ActionCalculator>(pf);
            if (config) {
              PhaseTracer::apply(*config, *ac);
            }
            return ac;
          }),
          py::arg("phase_finder"), py::arg("config") = py::none(), py::keep_alive<1, 2>(),
          "ActionCalculator for the PhaseFinder's model, optionally configured with an ActionCalculatorConfig");

  // get_action / get_action_full: phases or vacua, as in C++
  cls.def(
         "get_action",
         [](const ActionCalculator &ac, const Phase &phase1, const Phase &phase2, double T, size_t i_unique) {
           return ac.get_action(phase1, phase2, T, i_unique);
         },
         py::arg("phase1"), py::arg("phase2"), py::arg("T"), py::arg("i_unique") = 0, long_call(),
         "Bounce action S from phase2 (false vacuum) to phase1 (true vacuum) at T")
      .def(
          "get_action",
          [](const ActionCalculator &ac, const Eigen::VectorXd &true_vacuum, const Eigen::VectorXd &false_vacuum,
             double T) { return ac.get_action(true_vacuum, false_vacuum, T); },
          py::arg("true_vacuum"), py::arg("false_vacuum"), py::arg("T"), long_call(),
          "Bounce action S between two field points at T")
      .def(
          "get_action_full",
          [](const ActionCalculator &ac, const Phase &phase1, const Phase &phase2, double T, size_t i_unique,
             const std::optional<std::vector<Eigen::VectorXd>> &path_guess) {
            return path_guess ? ac.get_action_full(phase1, phase2, T, i_unique, *path_guess)
                              : ac.get_action_full(phase1, phase2, T, i_unique);
          },
          py::arg("phase1"), py::arg("phase2"), py::arg("T"), py::arg("i_unique") = 0,
          py::arg("path_guess") = py::none(), long_call(),
          "Bounce action with its bubble profile and tunnelling path (an ActionResult)")
      .def(
          "get_action_full",
          [](const ActionCalculator &ac, const Eigen::VectorXd &true_vacuum, const Eigen::VectorXd &false_vacuum,
             double T, const std::vector<Eigen::VectorXd> &path_guess) {
            return ac.get_action_full(true_vacuum, false_vacuum, T, path_guess);
          },
          py::arg("true_vacuum"), py::arg("false_vacuum"), py::arg("T"),
          py::arg("path_guess") = std::vector<Eigen::VectorXd>{}, long_call())
      .def("get_vacua_at_T", &ActionCalculator::get_vacua_at_T, py::arg("phase1"), py::arg("phase2"), py::arg("T"),
           py::arg("i_unique") = 0, long_call(), "[false vacuum, true vacuum] of the two phases at T")
      .def("reanchored_path", &ActionCalculator::reanchored_path, py::arg("guess"), py::arg("true_vacuum"),
           py::arg("false_vacuum"), "A path guess moved onto new end points");

  cls.def_property("method", &ActionCalculator::get_action_calculator, &ActionCalculator::set_action_calculator,
                   "Bounce action method (an ActionMethod)")
      .def("get_action_calculator", &ActionCalculator::get_action_calculator)
      .def("set_action_calculator", &ActionCalculator::set_action_calculator, py::arg("method"))
      .PT_PROPERTY(ActionCalculator, num_dims)
      .PT_PROPERTY(ActionCalculator, BP_use_perturbative)
      .PT_PROPERTY(ActionCalculator, BP_initial_step_size)
      .PT_PROPERTY(ActionCalculator, BP_interpolation_points_fraction)
      .PT_PROPERTY(ActionCalculator, PD_xtol)
      .PT_PROPERTY(ActionCalculator, PD_phitol)
      .PT_PROPERTY(ActionCalculator, PD_thin_cutoff)
      .PT_PROPERTY(ActionCalculator, PD_npoints)
      .PT_PROPERTY(ActionCalculator, PD_rmin)
      .PT_PROPERTY(ActionCalculator, PD_rmax)
      .PT_PROPERTY(ActionCalculator, PD_max_iter)
      .PT_PROPERTY(ActionCalculator, PD_nb)
      .PT_PROPERTY(ActionCalculator, PD_kb)
      .PT_PROPERTY(ActionCalculator, PD_save_all_steps)
      .PT_PROPERTY(ActionCalculator, PD_v2min)
      .PT_PROPERTY(ActionCalculator, PD_step_maxiter)
      .PT_PROPERTY(ActionCalculator, PD_path_maxiter)
      .PT_PROPERTY(ActionCalculator, PD_V_spline_samples)
      .PT_PROPERTY(ActionCalculator, PD_extend_to_minima)
      .PT_PROPERTY(ActionCalculator, PD_deformation_npoints)
      .PT_PROPERTY(ActionCalculator, PD_fRatioConv)
      .PT_PROPERTY(ActionCalculator, PD_warm_start_fRatioConv);

  cls.def("__repr__", [](const ActionCalculator &ac) {
    std::ostringstream out;
    out << "<ActionCalculator method=" << static_cast<int>(ac.get_action_calculator())
        << " num_dims=" << ac.get_num_dims() << ">";
    return out.str();
  });

  def_config_apply<PhaseTracer::ActionCalculatorConfig, ActionCalculator>("ActionCalculator");
}
