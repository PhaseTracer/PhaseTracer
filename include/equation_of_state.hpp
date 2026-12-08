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

#ifndef PHASETRACER_EQUATION_OF_STATE_HPP_
#define PHASETRACER_EQUATION_OF_STATE_HPP_

#include <cmath>
#include <array>
#include <vector>
#include <optional>
#include <sstream>
#include <stdexcept>
#include <string>
#include <interpolation.h>

#include "property.hpp"
#include "phase_finder.hpp"
#include "transition_finder.hpp"

namespace PhaseTracer {

class EquationOfState 
{
public:

    // TODO is this needed?
    EquationOfState() = default;
    
    // Delete copy constructor and copy assignment to prevent shallow copies of ALGLIB splines
    EquationOfState(const EquationOfState&) = delete;
    EquationOfState& operator=(const EquationOfState&) = delete;
    
    // Allow move semantics
    EquationOfState(EquationOfState&&) = default;
    EquationOfState& operator=(EquationOfState&&) = default;

    explicit EquationOfState(const Transition& transition_in) :
    transition(transition_in),
    t_min_false(transition_in.false_phase.T.front()), t_max_false(transition_in.false_phase.T.back()),
    t_min_true(transition_in.true_phase.T.front()), t_max_true(transition_in.true_phase.T.back()) {
        t_min = transition_in.has_window() ? transition_in.T_window_low : transition_in.false_phase.T.front();
        // t_max = transition_in.TC;
        t_max = std::min(t_max_true, t_max_false);
    }

    /**
     * @brief Builds a cubic spline of the potential V(T) along each phase.
     */
    void calculate();

    /** @brief Whether calculate() has completed successfully. */
    bool is_calculated() const { return calculated; }

    /** 
     * @brief Evaluates the potential in the false vacuum.
     * @param T Temperature at which to evaluate the potential
     * @return Array containing V, dVdT, and d2VdT
     */
    std::array<double, 3> eval_false_potential(double T) const;

    /** 
     * @brief Evaluates the potential in the true vacuum.
     * @param T Temperature at which to evaluate the potential
     * @return Array containing V, dVdT, and d2VdT
     */
    std::array<double, 3> eval_true_potential(double T) const;

    /** 
     * @brief Evaluates the energy density.
     * @param T Temperature at which to evaluate the energy density.
     * @return Pair containing energy density in the false and true vacua.
     */
    std::pair<double, double> get_energy(double T) const;

    /** 
     * @brief Evaluates the pressure density.
     * @param T Temperature at which to evaluate the pressure.
     * @return Pair containing pressure in the false and true vacua.
     */
    std::pair<double, double> get_pressure(double T) const;

    /** 
     * @brief Evaluates the enthalpy density.
     * @param T Temperature at which to evaluate the enthalpy.
     * @return Pair containing enthalpy in the false and true vacua.
     */
    std::pair<double, double> get_enthalpy(double T) const;

    /** 
     * @brief Evaluates the entropy density.
     * @param T Temperature at which to evaluate the entropy.
     * @return Pair containing entropy in the false and true vacua.
     */
    std::pair<double, double> get_entropy(double T) const;

    /**
     * @brief Evaluates the first and second derivatives of the energy density.
     * @param T Temperature at which to evaluate the derivatives.
     * @return Pair of vectors containing the first and second derivatives of the energy density in the false and true vacua.
     */
    std::pair<std::vector<double>, std::vector<double>> get_energy_derivs(double T) const;

    /**
     * @brief Evaluates the first and second derivatives of the pressure density.
     * @param T Temperature at which to evaluate the derivatives.
     * @return Pair of vectors containing the first and second derivatives of the pressure density in the false and true vacua.
     */
    std::pair<std::vector<double>, std::vector<double>> get_pressure_derivs(double T) const;

    /**
     * @brief Evaluates the sound speed in both phases.
     * @param T Temperature at which to evaluate the sound speed.
     * @return Pair containing the sound speed in the false and true vacua.
     */
    std::pair<double, double> get_sound_speed(double T) const;

    /**
     * @brief Evaluates the trace anomaly in both phases.
     * @param T Temperature at which to evaluate the trace anomaly.
     * @param use_munu Whether to use the mu-nu definition of the trace anomaly.
     * @return Pair containing the trace anomaly in the false and true vacua.
     */
    std::pair<double, double> get_theta(double T, bool use_munu = false) const;

    /**
     * @brief Evaluates the energy density in the false vacuum.
     * @param T Temperature at which to evaluate the energy density.
     * @return Energy density in the false vacuum.
     */
    double get_energy_plus(double T) const;

    /**
     * @brief Evaluates the energy density in the true vacuum.
     * @param T Temperature at which to evaluate the energy density.
     * @return Energy density in the true vacuum.
     */
    double get_energy_minus(double T) const;

    /**
     * @brief Evaluates the pressure in the false vacuum.
     * @param T Temperature at which to evaluate the pressure.
     * @return Pressure in the false vacuum.
     */
    double get_pressure_plus(double T) const;

    /**
     * @brief Evaluates the pressure in the true vacuum.
     * @param T Temperature at which to evaluate the pressure.
     * @return Pressure in the true vacuum.
     */
    double get_pressure_minus(double T) const;

    /**
     * @brief Evaluates the enthalpy in the false vacuum.
     * @param T Temperature at which to evaluate the enthalpy.
     * @return Enthalpy in the false vacuum.
     */
    double get_enthalpy_plus(double T) const;

    /**
     * @brief Evaluates the enthalpy in the true vacuum.
     * @param T Temperature at which to evaluate the enthalpy.
     * @return Enthalpy in the true vacuum.
     */
    double get_enthalpy_minus(double T) const;

    /**
     * @brief Evaluates the entropy in the false vacuum.
     * @param T Temperature at which to evaluate the entropy.
     * @return Entropy in the false vacuum.
     */
    double get_entropy_plus(double T) const;

    /**
     * @brief Evaluates the entropy in the true vacuum.
     * @param T Temperature at which to evaluate the entropy.
     * @return Entropy in the true vacuum.
     */
    double get_entropy_minus(double T) const;

    /**
     * @brief Evaluates the first and second derivatives of the energy density in the false vacuum.
     * @param T Temperature at which to evaluate the derivatives.
     * @return Vector containing the first and second derivatives of the energy density in the false vacuum.
     */
    std::vector<double> get_energy_derivs_plus(double T) const;

    /**
     * @brief Evaluates the first and second derivatives of the energy density in the true vacuum.
     * @param T Temperature at which to evaluate the derivatives.
     * @return Vector containing the first and second derivatives of the energy density in the true vacuum.
     */
    std::vector<double> get_energy_derivs_minus(double T) const;

    /**
     * @brief Evaluates the first and second derivatives of the pressure density in the false vacuum.
     * @param T Temperature at which to evaluate the derivatives.
     * @return Vector containing the first and second derivatives of the pressure density in the false vacuum.
     */
    std::vector<double> get_pressure_derivs_plus(double T) const;

    /**
     * @brief Evaluates the first and second derivatives of the pressure density in the true vacuum.
     * @param T Temperature at which to evaluate the derivatives.
     * @return Vector containing the first and second derivatives of the pressure density in the true vacuum.
     */
    std::vector<double> get_pressure_derivs_minus(double T) const;

    /**
     * @brief Evaluates the sound speed in the false vacuum.
     * @param T Temperature at which to evaluate the sound speed.
     * @return Sound speed in the false vacuum.
     */
    double get_sound_speed_plus(double T) const;

    /**
     * @brief Evaluates the sound speed in the true vacuum.
     * @param T Temperature at which to evaluate the sound speed.
     * @return Sound speed in the true vacuum.
     */
    double get_sound_speed_minus(double T) const;

    /**
     * @brief Evaluates the trace anomaly in the false vacuum.
     * @param T Temperature at which to evaluate the trace anomaly.
     * @param use_munu Whether to use the mu-nu definition of the trace anomaly.
     * @return Trace anomaly in the false vacuum.
     */
    double get_theta_plus(double T, bool use_munu = true) const;

    /**
     * @brief Evaluates the trace anomaly in the true vacuum.
     * @param T Temperature at which to evaluate the trace anomaly.
     * @param use_munu Whether to use the mu-nu definition of the trace anomaly.
     * @return Trace anomaly in the true vacuum.
     */
    double get_theta_minus(double T, bool use_munu = true) const;

    /**
     * @brief Writes the equation of state to a CSV file.
     * @param path Path to the output CSV file.
     */
    void write(const std::string path) const;

private : 

    /** Reference to transition for which the equation of state is computed */
    const Transition& transition;

    /**
     * Minimum and maximum temperatures of the transition.
     */
    PROPERTY(double, t_min, 0.0);
    PROPERTY(double, t_max, 0.0);

    /**
     * Individual temperature bounds for each phase. Extrapolation can go
     * beyond the t_min and t_max above.
     */
    PROPERTY(double, t_min_false, 0.0);
    PROPERTY(double, t_max_false, 0.0);
    PROPERTY(double, t_min_true, 0.0);
    PROPERTY(double, t_max_true, 0.0);

    /** Cubic splines of the potential along each phase, from which the equation of state follows */
    alglib::spline1dinterpolant false_potential_spline;
    alglib::spline1dinterpolant true_potential_spline;

    /** Background radiation coefficient a = g pi^2 / 90 and energy normalisation, fixed by calculate() */
    double radiation_coefficient = 0.0;
    double normalisation = 0.0;

    /** Set by calculate() once the splines are built */
    bool calculated = false;

    /** Thermodynamic quantities in one phase at one temperature */
    struct Thermodynamics {
        double pressure, energy, enthalpy, entropy;
        double energy_deriv, energy_double_deriv;     // de/dT, d2e/dT2
        double pressure_deriv, pressure_double_deriv; // dp/dT = s, d2p/dT2
    };

    /** Evaluates the thermodynamics from a potential spline valid on [lo, hi] */
    Thermodynamics thermodynamics(const alglib::spline1dinterpolant& potential_spline, double T, double lo, double hi) const;

    /** Builds a cubic spline of V(T) through the points of a phase */
    static alglib::spline1dinterpolant build_potential_spline(const Phase& phase);

    /** Sound speed from the thermodynamics, with a warning when it is not real */
    static double sound_speed(const Thermodynamics& th, double T, const char* phase);

    /** Finds the normalisation from the zero-temp true vacuum energy */
    double find_normalisation(Phase true_vacuum);

    /** Throws std::out_of_range if T lies outside [lo, hi] for the named phase */
    static void
    check_range(double T, double lo, double hi, const char* phase, const char* caller)
    {
        if (T < lo || T > hi)
        {
            std::ostringstream msg;
            msg << caller << ": T = " << T << " outside " << phase << "-phase range [" << lo << ", " << hi << "]";
            throw std::out_of_range(msg.str());
        }
    }

    /** Checks the temperature against the false (plus) phase range */
    void
    check_range_false(double T, const char* caller) const
    {
        require_calculated(caller);
        check_range(T, t_min_false, t_max_false, "false", caller);
    }

    /** Checks the temperature against the true (minus) phase range */
    void
    check_range_true(double T, const char* caller) const
    {
        require_calculated(caller);
        check_range(T, t_min_true, t_max_true, "true", caller);
    }

    /** Checks the temperature against both phase ranges, for getters returning both phases */
    void
    check_range_both(double T, const char* caller) const
    {
        check_range_false(T, caller);
        check_range_true(T, caller);
    }

    /** Checks if the equation of state has been calculated */
    void
    require_calculated(const char* caller) const
    {
        if (!calculated)
        {
            throw std::logic_error(std::string("EquationOfState::") + caller + " called before calculate().");
        }
    }

    /** Number of temperatures written by write() */
    PROPERTY(int, n_temp, 200);

    /** Background degrees of freedom */
    PROPERTY(double, background_dof, 0.0);

    /** Energy normalisation for the EoS */
    PROPERTY(std::optional<double>, energy_norm, {});

}; // class EquationOfState

} // namespace PhaseTracer


#endif // PHASETRACER_EQUATION_OF_STATE_HPP_