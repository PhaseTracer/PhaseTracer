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

#include <memory>
#include <string>
#include <vector>

using PhaseTracer::Config;
using PhaseTracer::RunStages;
using PhaseTracer::Runner;

namespace {

/**
 * The stage of the Runner's last run, as an aliasing pointer into that run's RunStages. The result
 * keeps the Runner (and so the model) alive; the next run() starts a new RunStages, so the result
 * stays a valid snapshot of this run.
 */
template <typename T>
py::object stage_of(py::object self, T &(Runner::*getter)(), std::unique_ptr<T> RunStages::*member) {
  auto &runner = self.cast<Runner &>();
  (runner.*getter)();  // throws std::logic_error if the last run did not build this stage
  const auto stages = runner.stages();
  return cast_keeping_alive(std::shared_ptr<T>(stages, (stages.get()->*member).get()), self);
}

} // namespace

void bind_runner(py::module_ &m) {

  py::class_<Runner>(
      m, "Runner",
      "Runs the full PhaseTracer pipeline for a model:\n"
      "PhaseFinder -> ActionCalculator -> TransitionFinder -> ThermoFinder -> GravWaveCalculator.\n\n"
      "    runner = Runner(model, config)\n"
      "    status = runner.run()\n\n"
      "The Runner keeps the model alive. Stage objects obtained from it (runner.phase_finder(), ...) are the\n"
      "same classes you can build yourself; each is a snapshot of the run it came from and stays valid\n"
      "after the Runner runs again.")
      .def(py::init<EffectivePotential::Potential &, Config>(), py::arg("model"), py::arg("config") = Config(),
           py::keep_alive<1, 2>())
      .def("run", &Runner::run, long_call(),
           "Rebuild every stage from scratch and run up to config.pipeline.stop_after.\n"
           "Returns a RunStatus, or raises RunnerError if config.pipeline.throw_on_error is set.")
      .def_property_readonly("status", &Runner::status, "RunStatus of the last run()")
      .def_property(
          "config", [](Runner &r) -> Config & { return r.config(); },
          [](Runner &r, const Config &c) { r.config() = c; }, py::return_value_policy::reference_internal,
          "Settings used by the next run(); edit in place or assign a new Config")
      .def_property_readonly("run_id", &Runner::run_id, "Number of times run() has been called")
      .def("has", &Runner::has, py::arg("stage"), "Whether the stage object was built in the last run()")

      // stage objects of the last run
      .def("phase_finder", [](py::object self) { return stage_of(self, &Runner::phase_finder, &RunStages::pf); })
      .def("action_calculator",
           [](py::object self) { return stage_of(self, &Runner::action_calculator, &RunStages::ac); })
      .def("transition_finder",
           [](py::object self) { return stage_of(self, &Runner::transition_finder, &RunStages::tf); })
      .def("thermo_finder", [](py::object self) { return stage_of(self, &Runner::thermo_finder, &RunStages::tm); })
      .def("gravwave_calculator",
           [](py::object self) { return stage_of(self, &Runner::gravwave_calculator, &RunStages::gw); })

      // results
      .def("get_phases", [](const Runner &r) { return std::vector<PhaseTracer::Phase>(r.get_phases()); },
           "Copies of the phases found by PhaseFinder")
      .def("get_transitions",
           [](const Runner &r) { return std::vector<PhaseTracer::Transition>(r.get_transitions()); },
           "Copies of the transitions found by TransitionFinder")
      .def("get_thermal_parameters",
           [](py::object self) {
             return stage_of(self, &Runner::thermo_finder, &RunStages::tm).attr("get_thermal_parameters")();
           },
           "Thermal parameters of each analysed transition (ThermoFinder.get_thermal_parameters())")
      .def("get_spectra",
           [](const Runner &r) { return std::vector<PhaseTracer::GravWaveSpectrum>(r.get_spectra()); },
           "Copies of the gravitational wave spectra")
      .def("__repr__", [](const Runner &r) {
        return "<Runner run_id=" + std::to_string(r.run_id()) + " status=" +
               PhaseTracer::to_string(r.status().code) + ">";
      });
}
