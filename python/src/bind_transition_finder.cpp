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

using PhaseTracer::TransitionFinder;

void bind_transition_finder(py::module_ &m) {

  py::class_<TransitionFinder, std::shared_ptr<TransitionFinder>> cls(
      m, "TransitionFinder",
      "Finds the critical temperatures of transitions between the phases of a PhaseFinder.\n\n"
      "    tf = TransitionFinder(pf, config.transition_finder)\n"
      "    tf.find_transitions()\n\n"
      "Refers to the PhaseFinder (keeping it alive) and reads its phases when find_transitions() runs.\n"
      "find_transitions() only computes once; build a new TransitionFinder to start again.");

  cls.def(py::init([](PhaseTracer::PhaseFinder &pf, std::optional<PhaseTracer::TransitionFinderConfig> config) {
            auto tf = std::make_shared<TransitionFinder>(pf);
            if (config) {
              PhaseTracer::apply(*config, *tf);
            }
            return tf;
          }),
          py::arg("phase_finder"), py::arg("config") = py::none(), py::keep_alive<1, 2>(),
          "TransitionFinder for a PhaseFinder, optionally configured with a TransitionFinderConfig");

  cls.def("find_transitions", &TransitionFinder::find_transitions, long_call(),
          "Find the transitions between the PhaseFinder's phases")
      .def("get_transitions", [](const TransitionFinder &tf) { return tf.get_transitions(); },
           "Copies of the transitions found")
      .def("get_phases", &TransitionFinder::get_phases, "Copies of the PhaseFinder's phases")
      .def("append_subcritical_transitions", &TransitionFinder::append_subcritical_transitions, long_call())
      .def("find_transition_paths", &TransitionFinder::find_transition_paths, py::arg("model"),
           py::arg("known_high_t_phase"), long_call(), "Find the possible histories of phases as the universe cools")
      .def("get_transition_paths", &TransitionFinder::get_transition_paths)
      .def("get_vacua_at_T", &TransitionFinder::get_vacua_at_T, py::arg("phase1"), py::arg("phase2"), py::arg("T"),
           py::arg("i_unique") = 0, long_call());

  cls.PT_PROPERTY(TransitionFinder, n_ew_scalars)
      .PT_PROPERTY(TransitionFinder, assume_only_one_transition)
      .PT_PROPERTY(TransitionFinder, n_TC_scan)
      .PT_PROPERTY(TransitionFinder, TC_tol_rel)
      .PT_PROPERTY(TransitionFinder, max_iter)
      .PT_PROPERTY(TransitionFinder, change_rel_tol)
      .PT_PROPERTY(TransitionFinder, change_abs_tol)
      .PT_PROPERTY(TransitionFinder, check_subcritical_transitions);

  cls.def("__repr__", &repr_from_stream<TransitionFinder>);

  def_config_apply<PhaseTracer::TransitionFinderConfig, TransitionFinder>("TransitionFinder");
}
