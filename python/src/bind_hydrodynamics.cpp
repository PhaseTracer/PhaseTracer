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

// PhaseTracer-level hydrodynamics (include/hydrodynamics.hpp). The bindings never see HydroGrav
// itself: without HydroGrav the same functions exist and raise RuntimeError.

#include "bindings.hpp"

void bind_hydrodynamics(py::module_ &m) {

  m.def("hydrograv_available", &PhaseTracer::hydrograv_available,
        "Whether PhaseTracer was built with HydroGrav, which provides fluid profiles and the sound shell model");

  m.def("calc_fluid_profile", &PhaseTracer::calc_fluid_profile, py::arg("thermal_parameters"), py::arg("milestone"),
        py::arg("vw") = -1.0, py::arg("n_points") = 5000, long_call(),
        "Self-similar fluid profile (a FluidProfile) of a transition at a reached milestone, using its equation\n"
        "of state; vw < 0 uses milestone.vw. Raises RuntimeError without HydroGrav.");

  m.def("calc_fluid_profile_bag", &PhaseTracer::calc_fluid_profile_bag, py::arg("vw"), py::arg("alpha"),
        py::arg("cs_plus_sq") = 1. / 3., py::arg("cs_minus_sq") = 1. / 3., py::arg("n_points") = 5000, long_call(),
        "Self-similar fluid profile in the bag model (mu-nu model if the sound speeds differ from 1/3).\n"
        "Raises RuntimeError without HydroGrav.");
}
