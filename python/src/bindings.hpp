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

#ifndef PHASETRACER_PYTHON_BINDINGS_HPP_
#define PHASETRACER_PYTHON_BINDINGS_HPP_

#include <pybind11/pybind11.h>
#include <pybind11/eigen.h>
#include <pybind11/functional.h>
#include <pybind11/iostream.h>
#include <pybind11/stl.h>

#include <memory>
#include <sstream>
#include <string>
#include <type_traits>

// not phasetracer.hpp: its plotting helpers are non-inline functions defined in the headers
#include "runner.hpp"
#include "hydrodynamics.hpp"   // PhaseTracer-level hydrodynamics; never include HydroGrav headers here

namespace py = pybind11;

// These classes cannot be copied, but std::is_copy_constructible says otherwise (ThermoFinder holds a
// vector of move-only ThermalParameterSets; the others delete their copy constructors yet pybind11
// would still try to instantiate one for return-by-value). They are only ever returned by shared_ptr.
namespace pybind11 {
namespace detail {
template <> struct is_copy_constructible<PhaseTracer::ThermoFinder> : std::false_type {};
template <> struct is_copy_constructible<PhaseTracer::ThermalParameterSet> : std::false_type {};
template <> struct is_copy_constructible<PhaseTracer::FalseVacuumDecayRate> : std::false_type {};
template <> struct is_copy_constructible<PhaseTracer::EquationOfState> : std::false_type {};
template <> struct is_copy_constructible<PhaseTracer::FriedmannEvolution> : std::false_type {};
} // namespace detail
} // namespace pybind11

void bind_potential(py::module_ &m);
void bind_models(py::module_ &m);
void bind_models_test(py::module_ &m);
void bind_models_xsm(py::module_ &m);
void bind_models_rss(py::module_ &m);
void bind_models_bsm(py::module_ &m);
void bind_models_thdm(py::module_ &m);
void bind_status(py::module_ &m);
void bind_config(py::module_ &m);
void bind_results(py::module_ &m);
void bind_phase_finder(py::module_ &m);
void bind_action_calculator(py::module_ &m);
void bind_transition_finder(py::module_ &m);
void bind_false_vacuum_decay_rate(py::module_ &m);
void bind_equation_of_state(py::module_ &m);
void bind_friedmann_evolution(py::module_ &m);
void bind_thermo_finder(py::module_ &m);
void bind_gravwave_calculator(py::module_ &m);
void bind_hydrodynamics(py::module_ &m);
void bind_runner(py::module_ &m);

/**
 * Lifetimes of the bound pipeline objects
 * =======================================
 * Every pipeline class is held by std::shared_ptr. Objects that live inside another object (a
 * ThermalParameterSet inside its ThermoFinder, a decay rate inside its ThermalParameterSet, the stages
 * of a Runner run) are returned as aliasing shared_ptrs, which keep their owner's memory alive.
 * What a C++ object refers to but does not own (the model, the stages it was built from, a Transition
 * passed in) is owned by other Python objects; those are kept alive with keep_alive.
 */

/**
 * @brief Binds a PROPERTY(type, name, default) as a Python property plus set_name/get_name methods.
 *
 * Use after a dot: cls.PT_PROPERTY(PhaseTracer::PhaseFinder, seed)
 */
#define PT_PROPERTY(Type, name)                                                   \
  def_property(#name, &Type::get_##name, &Type::set_##name)                       \
      .def("get_" #name, &Type::get_##name)                                       \
      .def("set_" #name, &Type::set_##name, py::arg(#name))

/** @brief Binds a getter-only PROPERTY as a read-only Python property plus get_name. */
#define PT_READONLY_PROPERTY(Type, name)                                          \
  def_property_readonly(#name, &Type::get_##name).def("get_" #name, &Type::get_##name)

/** @brief Builds a Python __repr__ from a type's operator<<. */
template <typename T>
std::string repr_from_stream(const T &value) {
  std::ostringstream out;
  out << value;
  return out.str();
}

/** @brief Converts obj to Python and keeps `parent` alive for as long as the result lives. */
template <typename T>
py::object cast_keeping_alive(std::shared_ptr<T> obj, py::handle parent) {
  py::object out = py::cast(std::move(obj));
  py::detail::keep_alive_impl(out, parent);
  return out;
}

/** @brief Adds Config.apply(obj) to the already bound StageConfig, calling PhaseTracer::apply. */
template <typename StageConfig, typename Stage>
void def_config_apply(const char *stage_name) {
  auto cls = py::reinterpret_borrow<py::class_<StageConfig>>(py::type::of<StageConfig>());
  cls.def(
      "apply", [](const StageConfig &config, Stage &stage) { PhaseTracer::apply(config, stage); }, py::arg("obj"),
      (std::string("Apply these settings to a ") + stage_name + " (the setters these fields mirror)").c_str());
}

/** @brief Release the GIL and send C++ output to Python's sys.stdout/sys.stderr, for long calls. */
using long_call = py::call_guard<py::scoped_ostream_redirect, py::scoped_estream_redirect, py::gil_scoped_release>;

/** @brief Runs f as long_call does, for the part of a binding that needs no Python objects. */
template <typename F>
decltype(auto) run_without_gil(F &&f) {
  py::scoped_ostream_redirect out;
  py::scoped_estream_redirect err;
  py::gil_scoped_release release;
  return f();
}

#endif // PHASETRACER_PYTHON_BINDINGS_HPP_
