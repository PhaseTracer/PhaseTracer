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

#ifndef PHASETRACER_HYDRODYNAMICS_HPP_
#define PHASETRACER_HYDRODYNAMICS_HPP_

/**
 * PhaseTracer-level access to the hydrodynamics of HydroGrav.
 *
 * This header never includes HydroGrav, so code using it compiles whether or not PhaseTracer was
 * built with HydroGrav (BUILD_WITH_HG). Without HydroGrav the functions below throw
 * std::runtime_error; check hydrograv_available() first.
 */

#include <cstddef>

#include "gravwave_calculator.hpp"
#include "thermo_finder.hpp"
#include "transition_milestones.hpp"

namespace PhaseTracer {

/** @brief Whether PhaseTracer was built with HydroGrav (BUILD_WITH_HG). */
bool hydrograv_available();

/**
 * @brief Self-similar fluid profile around a bubble wall, for the equation of state of a transition.
 *
 * @param tps Thermal parameters of the transition (supplies the equation of state).
 * @param milestone The milestone to evaluate at, e.g. tps.percolation; it must have status YES.
 * @param vw Wall speed; a negative value uses milestone.vw.
 * @param n_points Number of integration steps of the profile.
 * @throws std::runtime_error if built without HydroGrav.
 * @throws std::invalid_argument if the milestone was not reached.
 */
FluidProfile calc_fluid_profile(const ThermalParameterSet &tps, const TransitionMilestone &milestone, double vw = -1, std::size_t n_points = 5000);

/**
 * @brief Self-similar fluid profile in the bag model, or the mu-nu model if the sound speeds differ from 1/3.
 *
 * @param vw Wall speed, in (0, 1).
 * @param alpha Transition strength at nucleation.
 * @param cs_plus_sq Sound speed squared in the symmetric (false vacuum) phase.
 * @param cs_minus_sq Sound speed squared in the broken (true vacuum) phase.
 * @param n_points Number of integration steps of the profile.
 * @throws std::runtime_error if built without HydroGrav.
 * @throws std::invalid_argument for vw outside (0, 1) or a non-positive alpha.
 */
FluidProfile calc_fluid_profile_bag(double vw, double alpha, double cs_plus_sq = 1. / 3., double cs_minus_sq = 1. / 3., std::size_t n_points = 5000);

} // namespace PhaseTracer

#endif // PHASETRACER_HYDRODYNAMICS_HPP_
