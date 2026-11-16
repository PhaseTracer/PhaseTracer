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

// hydrograv_available() and, when built without HydroGrav, the stand-ins for the functions in
// hydrodynamics.hpp. With HydroGrav they are defined in hydrograv_interface.cpp.

#include "hydrodynamics.hpp"

#include <stdexcept>
#include <string>

namespace PhaseTracer {

bool hydrograv_available()
{
#ifdef BUILD_WITH_HG
    return true;
#else
    return false;
#endif
}

#ifndef BUILD_WITH_HG

namespace {

[[noreturn]] void throw_no_hydrograv(const char *what)
{
    throw std::runtime_error(std::string(what) + ": PhaseTracer was built without HydroGrav (BUILD_WITH_HG=OFF)");
}

} // namespace

FluidProfile calc_fluid_profile(const ThermalParameterSet &, const TransitionMilestone &, double, std::size_t)
{
    throw_no_hydrograv("calc_fluid_profile");
}

FluidProfile calc_fluid_profile_bag(double, double, double, double, std::size_t)
{
    throw_no_hydrograv("calc_fluid_profile_bag");
}

#endif // BUILD_WITH_HG

} // namespace PhaseTracer
