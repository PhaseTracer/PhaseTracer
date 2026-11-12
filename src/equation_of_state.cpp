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

#include <algorithm>
#include <array>
#include <atomic>
#include <cmath>
#include "logger.hpp"
#include "equation_of_state.hpp"

namespace PhaseTracer {

    namespace {
        std::array<double, 3>
        eval_potential_spline(const alglib::spline1dinterpolant& potential_spline, double T)
        {
            double potential, dpotential, ddpotential;
            alglib::spline1ddiff(potential_spline, T, potential, dpotential, ddpotential);
            return {potential, dpotential, ddpotential};
        }
    }

    alglib::spline1dinterpolant
    EquationOfState::build_potential_spline(const Phase& phase)
    {
        alglib::real_1d_array t, v;
        t.setcontent(phase.T.size(), phase.T.data());
        v.setcontent(phase.V.size(), phase.V.data());
        alglib::spline1dinterpolant spline;
        alglib::spline1dbuildcubic(t, v, spline);
        return spline;
    }

    void
    EquationOfState::calculate()
    {
        calculated = false;

        if (n_temp < 2)
        {
            throw std::invalid_argument("EquationOfState n_temp must be at least 2");
        }

        false_potential_spline = build_potential_spline(transition.false_phase);
        true_potential_spline = build_potential_spline(transition.true_phase);
        radiation_coefficient = background_dof * M_PI * M_PI / 90.0;
        normalisation = energy_norm.value_or(find_normalisation(transition.true_phase));
        LOG(debug) << "Energy normalization set to " << normalisation;

        calculated = true;
    }

    EquationOfState::Thermodynamics
    EquationOfState::thermodynamics(const alglib::spline1dinterpolant& potential_spline, double T, double lo, double hi) const
    {
        const auto [V, dV, ddV] = eval_potential_spline(potential_spline, T);

        // d3V/dT3 is piecewise constant on a cubic spline: take a central difference of d2V/dT2 inside [lo, hi]
        const double h = 1e-4 * std::max(std::abs(T), 1.0);
        const double T_up = std::min(T + h, hi);
        const double T_down = std::max(T - h, lo);
        const double dddV = (eval_potential_spline(potential_spline, T_up)[2] - eval_potential_spline(potential_spline, T_down)[2]) / (T_up - T_down);

        const double a = radiation_coefficient;
        const double T2 = T * T;
        const double T3 = T2 * T;
        const double T4 = T2 * T2;

        Thermodynamics th;
        th.pressure = a * T4 - V + normalisation;
        th.energy = 3.0 * a * T4 + V - T * dV - normalisation;
        th.enthalpy = 4.0 * a * T4 - T * dV;
        th.entropy = 4.0 * a * T3 - dV;
        th.pressure_deriv = th.entropy;
        th.pressure_double_deriv = 12.0 * a * T2 - ddV;
        th.energy_deriv = 12.0 * a * T3 - T * ddV;
        th.energy_double_deriv = 36.0 * a * T2 - ddV - T * dddV;
        return th;
    }

    double
    EquationOfState::sound_speed(const Thermodynamics& th, double T, const char* phase)
    {
        const double cs_sq = th.pressure_deriv / th.energy_deriv;
        if (!(cs_sq > 0.0))
        {
            static std::atomic<bool> warned{false};
            if (!warned.exchange(true))
            {
                LOG(warning) << "EquationOfState: sound speed squared " << cs_sq << " is not positive in the " << phase
                             << " phase at T = " << T << " (dp/dT = " << th.pressure_deriv << ", de/dT = " << th.energy_deriv
                             << "); further warnings suppressed";
            }
        }
        return std::sqrt(cs_sq);
    }

    double
    EquationOfState::find_normalisation(Phase true_vacuum)
    {
        const auto& true_T = true_vacuum.T;
        const auto& true_V = true_vacuum.V;

        alglib::real_1d_array t_norm_arr, v_norm_arr;
        t_norm_arr.setcontent(true_T.size(), true_T.data());
        v_norm_arr.setcontent(true_V.size(), true_V.data());
        alglib::spline1dinterpolant true_pot_norm_spline;
        alglib::spline1dbuildcubic(t_norm_arr, v_norm_arr, true_pot_norm_spline);

        double t_min = true_T.front();
        double normalisation = alglib::spline1dcalc(true_pot_norm_spline, t_min);
        
        return normalisation;
    }

    std::array<double, 3>
    EquationOfState::eval_false_potential(double T) const
    {
        check_range_false(T, "eval_false_potential");
        return eval_potential_spline(this->false_potential_spline, T);
    }

    std::array<double, 3>
    EquationOfState::eval_true_potential(double T) const
    {
        check_range_true(T, "eval_true_potential");
        return eval_potential_spline(this->true_potential_spline, T);
    }

    std::pair<double, double>
    EquationOfState::get_energy(double T) const
    {
        check_range_both(T, "get_energy");
        return {get_energy_plus(T), get_energy_minus(T)};
    }

    std::pair<double, double>
    EquationOfState::get_pressure(double T) const
    {
        check_range_both(T, "get_pressure");
        return {get_pressure_plus(T), get_pressure_minus(T)};
    }

    std::pair<double, double>
    EquationOfState::get_enthalpy(double T) const
    {
        check_range_both(T, "get_enthalpy");
        return {get_enthalpy_plus(T), get_enthalpy_minus(T)};
    }

    std::pair<double, double>
    EquationOfState::get_entropy(double T) const
    {
        check_range_both(T, "get_entropy");
        return {get_entropy_plus(T), get_entropy_minus(T)};
    }

    std::pair<std::vector<double>, std::vector<double>>
    EquationOfState::get_energy_derivs(double T) const
    {
        check_range_both(T, "get_energy_derivs");
        return {get_energy_derivs_plus(T), get_energy_derivs_minus(T)};
    }

    std::pair<std::vector<double>, std::vector<double>>
    EquationOfState::get_pressure_derivs(double T) const
    {
        check_range_both(T, "get_pressure_derivs");
        return {get_pressure_derivs_plus(T), get_pressure_derivs_minus(T)};
    }

    std::pair<double, double>
    EquationOfState::get_sound_speed(double T) const
    {
        check_range_both(T, "get_sound_speed");
        return {get_sound_speed_plus(T), get_sound_speed_minus(T)};
    }

    std::pair<double, double>
    EquationOfState::get_theta(double T, bool use_munu) const
    {
        check_range_both(T, "get_theta");
        const auto plus = thermodynamics(false_potential_spline, T, t_min_false, t_max_false);
        const auto minus = thermodynamics(true_potential_spline, T, t_min_true, t_max_true);

        const double nu_minus_one = use_munu ? 1.0 / std::pow(sound_speed(minus, T, "true"), 2) : 3.0;
        return {(plus.energy - nu_minus_one * plus.pressure) / 4.0, (minus.energy - nu_minus_one * minus.pressure) / 4.0};
    }

    double
    EquationOfState::get_energy_plus(double T) const
    {
        check_range_false(T, "get_energy_plus");
        return thermodynamics(false_potential_spline, T, t_min_false, t_max_false).energy;
    }

    double
    EquationOfState::get_energy_minus(double T) const
    {
        check_range_true(T, "get_energy_minus");
        return thermodynamics(true_potential_spline, T, t_min_true, t_max_true).energy;
    }

    double
    EquationOfState::get_pressure_plus(double T) const
    {
        check_range_false(T, "get_pressure_plus");
        return thermodynamics(false_potential_spline, T, t_min_false, t_max_false).pressure;
    }

    double
    EquationOfState::get_pressure_minus(double T) const
    {
        check_range_true(T, "get_pressure_minus");
        return thermodynamics(true_potential_spline, T, t_min_true, t_max_true).pressure;
    }

    double
    EquationOfState::get_enthalpy_plus(double T) const
    {
        check_range_false(T, "get_enthalpy_plus");
        return thermodynamics(false_potential_spline, T, t_min_false, t_max_false).enthalpy;
    }

    double
    EquationOfState::get_enthalpy_minus(double T) const
    {
        check_range_true(T, "get_enthalpy_minus");
        return thermodynamics(true_potential_spline, T, t_min_true, t_max_true).enthalpy;
    }

    double
    EquationOfState::get_entropy_plus(double T) const
    {
        check_range_false(T, "get_entropy_plus");
        return thermodynamics(false_potential_spline, T, t_min_false, t_max_false).entropy;
    }

    double
    EquationOfState::get_entropy_minus(double T) const
    {
        check_range_true(T, "get_entropy_minus");
        return thermodynamics(true_potential_spline, T, t_min_true, t_max_true).entropy;
    }

    std::vector<double>
    EquationOfState::get_energy_derivs_plus(double T) const
    {
        check_range_false(T, "get_energy_derivs_plus");
        const auto th = thermodynamics(false_potential_spline, T, t_min_false, t_max_false);
        return {th.energy, th.energy_deriv, th.energy_double_deriv};
    }

    std::vector<double>
    EquationOfState::get_energy_derivs_minus(double T) const
    {
        check_range_true(T, "get_energy_derivs_minus");
        const auto th = thermodynamics(true_potential_spline, T, t_min_true, t_max_true);
        return {th.energy, th.energy_deriv, th.energy_double_deriv};
    }

    std::vector<double>
    EquationOfState::get_pressure_derivs_plus(double T) const
    {
        check_range_false(T, "get_pressure_derivs_plus");
        const auto th = thermodynamics(false_potential_spline, T, t_min_false, t_max_false);
        return {th.pressure, th.pressure_deriv, th.pressure_double_deriv};
    }

    std::vector<double>
    EquationOfState::get_pressure_derivs_minus(double T) const
    {
        check_range_true(T, "get_pressure_derivs_minus");
        const auto th = thermodynamics(true_potential_spline, T, t_min_true, t_max_true);
        return {th.pressure, th.pressure_deriv, th.pressure_double_deriv};
    }

    double
    EquationOfState::get_sound_speed_plus(double T) const
    {
        check_range_false(T, "get_sound_speed_plus");
        return sound_speed(thermodynamics(false_potential_spline, T, t_min_false, t_max_false), T, "false");
    }

    double
    EquationOfState::get_sound_speed_minus(double T) const
    {
        check_range_true(T, "get_sound_speed_minus");
        return sound_speed(thermodynamics(true_potential_spline, T, t_min_true, t_max_true), T, "true");
    }

    double
    EquationOfState::get_theta_plus(double T, bool use_munu) const
    {
        check_range_false(T, "get_theta_plus");
        const auto th = thermodynamics(false_potential_spline, T, t_min_false, t_max_false);
        const double nu_minus_one = use_munu ? 1.0 / std::pow(sound_speed(th, T, "false"), 2) : 3.0;
        return (th.energy - nu_minus_one * th.pressure) / 4.0;
    }

    double
    EquationOfState::get_theta_minus(double T, bool use_munu) const
    {
        check_range_true(T, "get_theta_minus");
        const auto th = thermodynamics(true_potential_spline, T, t_min_true, t_max_true);
        const double nu_minus_one = use_munu ? 1.0 / std::pow(sound_speed(th, T, "true"), 2) : 3.0;
        return (th.energy - nu_minus_one * th.pressure) / 4.0;
    }

    void
    EquationOfState::write(const std::string path) const
    {
        require_calculated("write");

        std::ofstream file(path);

        if (!file.is_open()) { throw std::runtime_error("Could not open file for writing EoS data"); }

        file << "T,P_plus,P_minus,e_plus,e_minus,w_plus,w_minus,s_plus,s_minus\n";

        double dtt = (t_max - t_min)/(n_temp-1);
        for (double tt = t_min; tt < t_max; tt += dtt) 
        {
        file << std::setprecision(15) << tt << ","
            << get_pressure_plus(tt) << "," << get_pressure_minus(tt) << ","
            << get_energy_plus(tt) << "," << get_energy_minus(tt) << ","
            << get_enthalpy_plus(tt) << "," << get_enthalpy_minus(tt) << ","
            << get_entropy_plus(tt) << "," << get_entropy_minus(tt) << "\n";
        }
    }

} // namespace PhaseTracer