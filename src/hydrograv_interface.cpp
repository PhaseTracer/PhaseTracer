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

#ifdef BUILD_WITH_HG

#include <algorithm>
#include <cmath>
#include <limits>
#include <mutex>
#include <stdexcept>
#include <string>
#include "logger.hpp"
#include "hydrograv_interface.hpp"
#include "hydrodynamics.hpp"
#include "scale.hpp"

namespace PhaseTracer {
namespace HydroGravBridge {

namespace {

double to_GeV(double E) { return E / scale(); }
double to_inv_GeV(double L) { return L * scale(); }

} // namespace

void
install_logger()
{
    static std::once_flag installed;
    std::call_once(installed, [] {
        logging::set_sink([](logging::Level level, const std::string &msg) {
            switch (level) {
                case logging::Level::Error:
                    LOG(error) << msg;
                    break;
                case logging::Level::Warn:
                    LOG(warning) << msg;
                    break;
                case logging::Level::Info:
                    LOG(debug) << msg;
                    break;
                default:
                    LOG(trace) << msg;
                    break;
            }
        });

        logging::set_level(logging::Level::Info);
    });
}

HydroGrav::PhaseTransition::EquationOfState
to_hydrograv_eos(const PhaseTracer::EquationOfState &eos)
{
    const double t_min = eos.get_t_min();
    const double t_max = eos.get_t_max();
    const int n_temp = eos.get_n_temp();
    const double dt = (t_max - t_min) / (n_temp - 1);

    std::vector<double> t_vals, p_plus_vals, p_minus_vals, e_plus_vals, e_minus_vals;
    const double s4 = std::pow(scale(), 4);

    for (int i = 0; i < n_temp; ++i)
    {
        // clamp, as rounding can put the last point just above t_max
        double T = std::min(t_min + i * dt, t_max);
        auto [p_plus, p_minus] = eos.get_pressure(T);
        auto [e_plus, e_minus] = eos.get_energy(T);

        if(p_plus < 0 || p_minus < 0 || e_plus < 0 || e_minus < 0) { continue; }

        t_vals.push_back(to_GeV(T));
        p_plus_vals.push_back(p_plus / s4);
        p_minus_vals.push_back(p_minus / s4);
        e_plus_vals.push_back(e_plus / s4);
        e_minus_vals.push_back(e_minus / s4);
    }

    return HydroGrav::PhaseTransition::EquationOfState(t_vals, p_plus_vals, p_minus_vals, e_plus_vals, e_minus_vals);
}

HydroGrav::PhaseTransition::Universe
to_hydrograv_universe(const TransitionMilestone &milestone)
{
    if (milestone.status != MilestoneStatus::YES)
    {
        return HydroGrav::PhaseTransition::Universe();
    }

    if (milestone.temperature <= 0 || milestone.H <= 0)
    {
        throw std::invalid_argument("Invalid thermal parameters for universe creation");
    }

    return HydroGrav::PhaseTransition::Universe(to_GeV(milestone.temperature), milestone.g_eff, to_GeV(milestone.H));
}

const char *
to_hydrograv_nuc_type(NucleationType nucleation_type)
{
    switch (nucleation_type)
    {
        case NucleationType::SIMULTANEOUS: return "sim";
        case NucleationType::EXPONENTIAL:  return "exp";
    }
    return "exp";
}

HydroGrav::PhaseTransition::PTParams_Veff
to_hydrograv_pt_params(const ThermalParameterSet &tps, const TransitionMilestone &milestone, const double &vw)
{
    return HydroGrav::PhaseTransition::PTParams_Veff(
        (vw == -1) ? milestone.vw : vw,
        milestone.alpha_munu,
        to_GeV(milestone.temperature),
        to_GeV(milestone.betaH_eff * milestone.H),
        to_inv_GeV(milestone.Rs / milestone.H),
        to_hydrograv_nuc_type(milestone.nucleation_type),
        to_hydrograv_universe(milestone),
        to_hydrograv_eos(tps.get_equation_of_state())
    );
}

FluidProfile
to_phasetracer_profile(const HydroGrav::Hydrodynamics::FluidProfile &fp)
{
    FluidProfile out;

    out.xi = fp.xi_vals();
    out.v = fp.v_vals();
    out.w = fp.w_vals();
    out.lambda = fp.la_vals();
    out.T = fp.T_vals();

    out.xi_min = fp.xi_min();
    out.xi_max = fp.xi_max();
    out.cs_plus_sq = fp.cpsq();
    out.cs_minus_sq = fp.cmsq();
    out.mode = fp.mode();
    out.shock_converged = fp.shock_flag();

    return out;
}

void
fill_spectrum(GravWaveSpectrum &sp, const HydroGrav::Spectrum::PowerSpec &spec_in)
{
    sp.method = GravWaveMethod::SoundShell;

    sp.frequency = spec_in.freq();
    sp.kRs = spec_in.K();
    sp.sound_wave = spec_in.P();
    sp.dtau = spec_in.dtau() / scale();

    sp.turbulence = std::vector<double>(sp.frequency.size(), 0.0);
    sp.bubble_collision = std::vector<double>(sp.frequency.size(), 0.0);

    sp.profile = to_phasetracer_profile(spec_in.profile());
}

} // namespace HydroGravBridge

// ---------------------------------------------------------------- hydrodynamics.hpp
// Each profile is translated before its PTParams goes out of scope: HydroGrav's FluidProfile
// keeps a raw pointer to the parameters it was built from.

FluidProfile
calc_fluid_profile(const ThermalParameterSet &tps, const TransitionMilestone &milestone, double vw,
                   std::size_t n_points)
{
    if (milestone.status != MilestoneStatus::YES)
    {
        throw std::invalid_argument("calc_fluid_profile: the milestone was not reached (status is not YES)");
    }
    HydroGravBridge::install_logger();
    const auto pt_params = HydroGravBridge::to_hydrograv_pt_params(tps, milestone, vw < 0 ? -1.0 : vw);
    const HydroGrav::Hydrodynamics::FluidProfile profile(pt_params, n_points);
    return HydroGravBridge::to_phasetracer_profile(profile);
}

FluidProfile
calc_fluid_profile_bag(double vw, double alpha, double cs_plus_sq, double cs_minus_sq, std::size_t n_points)
{
    if (!(vw > 0 && vw < 1))
    {
        throw std::invalid_argument("calc_fluid_profile_bag: vw must lie in (0, 1)");
    }
    if (!(alpha > 0))
    {
        throw std::invalid_argument("calc_fluid_profile_bag: alpha must be positive");
    }
    HydroGravBridge::install_logger();

    // The profile depends only on vw, alpha and the sound speeds; the remaining parameters take
    // HydroGrav's defaults.
    using Defaults = HydroGrav::PhaseTransition::dflt_PTParams;
    const HydroGrav::PhaseTransition::Universe universe;
    const HydroGrav::PhaseTransition::PTParams_Bag pt_params(
        vw, alpha, Defaults::TN, Defaults::beta, HydroGrav::PhaseTransition::Rs_approx(vw, Defaults::beta),
        "exp", universe, cs_plus_sq, cs_minus_sq);
    const HydroGrav::Hydrodynamics::FluidProfile profile(pt_params, n_points);
    return HydroGravBridge::to_phasetracer_profile(profile);
}

} // namespace PhaseTracer

#endif // BUILD_WITH_HG
