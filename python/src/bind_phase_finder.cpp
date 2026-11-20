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

using PhaseTracer::PhaseFinder;

void bind_phase_finder(py::module_ &m) {

  py::class_<PhaseFinder, std::shared_ptr<PhaseFinder>> cls(
      m, "PhaseFinder",
      "Finds and traces the minima of a potential in temperature.\n\n"
      "    pf = PhaseFinder(model, config.phase_finder)   # or set properties: pf.t_high = 200\n"
      "    pf.find_phases()\n\n"
      "Keeps the model alive. Settings are properties (with set_x/get_x aliases, as in C++).");

  cls.def(py::init([](EffectivePotential::Potential &model, std::optional<PhaseTracer::PhaseFinderConfig> config) {
            auto pf = std::make_shared<PhaseFinder>(model);
            if (config) {
              PhaseTracer::apply(*config, *pf);
            }
            return pf;
          }),
          py::arg("model"), py::arg("config") = py::none(), py::keep_alive<1, 2>(),
          "PhaseFinder for a model, optionally configured with a PhaseFinderConfig");

  cls.def("find_phases", &PhaseFinder::find_phases, long_call(), "Find and trace every phase between t_low and t_high")
      .def("get_phases", [](const PhaseFinder &pf) { return pf.get_phases(); }, "Copies of the phases found")
      .def("set_phases", &PhaseFinder::set_phases, py::arg("phases"), "Replace the phases (e.g. with edited copies)")
      .def("find_minima_at_t", &PhaseFinder::find_minima_at_t, py::arg("T"), long_call(),
           "All minima of the potential at temperature T")
      .def("generate_test_points", &PhaseFinder::generate_test_points, "Starting points of the global minimisation")
      .def("phase_at_T", &PhaseFinder::phase_at_T, py::arg("phase"), py::arg("T"), long_call(),
           "Location of a phase at temperature T")
      .def("delta_potential_at_T", &PhaseFinder::delta_potential_at_T, py::arg("phase1"), py::arg("phase2"),
           py::arg("T"), long_call(), "V(phase1) - V(phase2) at temperature T")
      .def("symmetric_partners", &PhaseFinder::symmetric_partners, py::arg("x"),
           "x and its images under the model's symmetries")
      .def("identical_within_tol", &PhaseFinder::identical_within_tol, py::arg("a"), py::arg("b"))
      .def("phases_overlap", &PhaseFinder::phases_overlap, py::arg("phase1"), py::arg("phase2"), py::arg("T"))
      .def("get_minima_at_t_low", &PhaseFinder::get_minima_at_t_low, long_call())
      .def("get_minima_at_t_high", &PhaseFinder::get_minima_at_t_high, long_call())
      .def("get_phases_at_T", &PhaseFinder::get_phases_at_T, py::arg("T"), "Phases that exist at temperature T")
      .def("get_deepest_phase_at_T", &PhaseFinder::get_deepest_phase_at_T, py::arg("T"), long_call())
      .def("get_potential", &PhaseFinder::get_potential, py::return_value_policy::reference_internal,
           "The model this PhaseFinder was built for");

  cls.PT_PROPERTY(PhaseFinder, x_abs_identical)
      .PT_PROPERTY(PhaseFinder, x_rel_identical)
      .PT_PROPERTY(PhaseFinder, x_abs_jump)
      .PT_PROPERTY(PhaseFinder, x_rel_jump)
      .PT_PROPERTY(PhaseFinder, find_min_x_tol_rel)
      .PT_PROPERTY(PhaseFinder, find_min_x_tol_abs)
      .PT_PROPERTY(PhaseFinder, find_min_algorithm)
      .PT_PROPERTY(PhaseFinder, find_min_max_f_eval)
      .PT_PROPERTY(PhaseFinder, find_min_min_step)
      .PT_PROPERTY(PhaseFinder, find_min_max_time)
      .PT_PROPERTY(PhaseFinder, find_min_trace_abs_step)
      .PT_PROPERTY(PhaseFinder, find_min_locate_abs_step)
      .PT_PROPERTY(PhaseFinder, n_test_points)
      .PT_PROPERTY(PhaseFinder, lower_bounds)
      .PT_PROPERTY(PhaseFinder, upper_bounds)
      .PT_PROPERTY(PhaseFinder, t_low)
      .PT_PROPERTY(PhaseFinder, t_high)
      .PT_PROPERTY(PhaseFinder, dt_start_rel)
      .PT_PROPERTY(PhaseFinder, dt_min_rel_split_phase)
      .PT_PROPERTY(PhaseFinder, t_jump_rel)
      .PT_PROPERTY(PhaseFinder, dt_max_abs)
      .PT_PROPERTY(PhaseFinder, dt_max_rel)
      .PT_PROPERTY(PhaseFinder, dt_min_rel)
      .PT_PROPERTY(PhaseFinder, dt_min_abs)
      .PT_READONLY_PROPERTY(PhaseFinder, n_scalars)
      .PT_PROPERTY(PhaseFinder, n_ew_scalars)
      .PT_PROPERTY(PhaseFinder, v)
      .PT_PROPERTY(PhaseFinder, check_vacuum_at_low)
      .PT_PROPERTY(PhaseFinder, check_vacuum_at_high)
      .PT_PROPERTY(PhaseFinder, check_dx_min_dt)
      .PT_PROPERTY(PhaseFinder, hessian_singular_rel_tol)
      .PT_PROPERTY(PhaseFinder, linear_algebra_rel_tol)
      .PT_PROPERTY(PhaseFinder, seed)
      .PT_PROPERTY(PhaseFinder, check_hessian_singular)
      .PT_PROPERTY(PhaseFinder, hessian_eig_max_rel_change)
      .PT_PROPERTY(PhaseFinder, check_midpoint_hessian)
      .PT_PROPERTY(PhaseFinder, trace_max_iter)
      .PT_PROPERTY(PhaseFinder, guess_points)
      .PT_PROPERTY(PhaseFinder, check_merge_phase_gaps)
      .PT_PROPERTY(PhaseFinder, dt_merge_phases)
      .PT_PROPERTY(PhaseFinder, dx_merge_phases);

  cls.def("__repr__", &repr_from_stream<PhaseFinder>);

  def_config_apply<PhaseTracer::PhaseFinderConfig, PhaseFinder>("PhaseFinder");
}
