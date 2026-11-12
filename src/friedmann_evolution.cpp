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
#include <cmath>
#include <limits>
#include "logger.hpp"
#include "friedmann_evolution.hpp"

namespace PhaseTracer {

    void
    FriedmannEvolution::solve()
    {
        solved = false;
        early_exit = false;

        if (!decay_rate.is_calculated()){decay_rate.calculate();}
        if (!eos.is_calculated()){eos.calculate();}

        t_min = decay_rate.get_t_min();
        t_max = decay_rate.get_t_max();
        LOG(debug) << "Solving FriedmannSystem with t_min = " << t_min << " and t_max = " << t_max << ".";

        system = FriedmannSystem{};
        friedmann_splines_computed = false;

        {
            auto t0 = std::chrono::high_resolution_clock::now();
            refine_temperature_bounds();
            auto dt = std::chrono::duration_cast<std::chrono::milliseconds>(std::chrono::high_resolution_clock::now() - t0);
            LOG(debug) << "Refined temperature bounds. Time: " << dt.count() << " ms";
        }

        {
            auto t0 = std::chrono::high_resolution_clock::now();
            evolve_friedmann();
            auto dt = std::chrono::duration_cast<std::chrono::milliseconds>(std::chrono::high_resolution_clock::now() - t0);
            LOG(debug) << "Solved Friedmann equations. Time: " << dt.count() << " ms";
        }

        if (system.T_f.size() < 2 || system.T_t.size() < 2 || system.time.size() < 2)
        {
            throw std::runtime_error("Friedmann solution has insufficient data points.");
        }

        t_min = system.T_f.back();
        t_max = system.T_f.front();
        LOG(debug) << "Updated t_min to " << t_min << " and t_max to " << t_max << " after Friedmann evolution.";
        
        const double I3_min = system.I_3.back();
        const double false_vacuum_fraction_min = get_false_vacuum_fraction_from_I3(I3_min);
        if (false_vacuum_fraction_min >= 0.999)
        {
            LOG(debug) << "False vacuum fraction at t_min is " << false_vacuum_fraction_min << ", indicating that the transition did not start. Exiting solve() early.";
            early_exit = true;
            return;
        }

        {
            auto t0 = std::chrono::high_resolution_clock::now();
            fit_friedmann_splines();
            auto dt = std::chrono::duration_cast<std::chrono::milliseconds>(std::chrono::high_resolution_clock::now() - t0);
            LOG(debug) << "Fit splines to Friedmann solution. Time: " << dt.count() << " ms";
        }

        solved = true;
    }

    void
    FriedmannEvolution::compute_nucleation_history(const double& t_min, const double& t_max)
    {
        require_solved("compute_nucleation_history");
        if(percolation_milestone.status == PhaseTracer::MilestoneStatus::YES)
        {
            const double t_guess = percolation_milestone.temperature;

            double lower_bound = t_min; // + 0.05 * (t_guess - t_min);
            double upper_bound = t_max; // - 0.05 * (t_max - t_guess);

            auto action_func = [this](double T){
                return this->decay_rate.get_action(T) / T;
            };

            int bits = std::numeric_limits<double>::digits;
            boost::uintmax_t max_iter = 100;

            NucleationType type_out;
            double T_m;
            try 
            {
                LOG(debug) << "Finding minimum T_m between lower bound " << lower_bound << " and upper bound " << upper_bound;

                auto result = boost::math::tools::brent_find_minima(action_func, lower_bound, upper_bound, bits, max_iter);
                T_m = result.first;
                LOG(debug) << "Found minimum T_m = " << T_m;

                if (abs(lower_bound - T_m) < 1e-4)
                {
                    LOG(debug) << "TM is at lower bound, indicating exponential nucleation. Computing beta.";
                    type_out = NucleationType::EXPONENTIAL;
                } else 
                {
                    LOG(debug) << "TM is not at lower bound, indicating simultaneous nucleation. Computing beta2.";
                    type_out = NucleationType::SIMULTANEOUS;
                }
                
            } catch (...) 
            {
                LOG(error) << "Error during minima finding.";
                T_m = 0.0;
                bool action_gradient_negative_at_t_min = decay_rate.get_action_deriv(t_min) > 0.0;
                if (action_gradient_negative_at_t_min)
                {
                    type_out = NucleationType::EXPONENTIAL;
                } else 
                {
                    type_out = NucleationType::SIMULTANEOUS;
                }
            }

            nucleation_history.nucleation_type = type_out;
            percolation_milestone.nucleation_type = type_out;
            nucleation_milestone.nucleation_type = type_out;
            nucleation_history.T_m = T_m;
        } else {
            nucleation_history.nucleation_type = NucleationType::EXPONENTIAL;
            percolation_milestone.nucleation_type = NucleationType::EXPONENTIAL;
            nucleation_milestone.nucleation_type = NucleationType::EXPONENTIAL;
        }
    }

    const double
    FriedmannEvolution::get_hubble_rate(const double& T_false) const
    {
        if(friedmann_splines_computed)
        {
            double H = alglib::spline1dcalc(hubble_rate_spline, T_false);
            return H;
        }
        const double e_false = abs(eos.get_energy_plus(T_false));
        const double H_sq = 8. * M_PI * PhaseTracer::newton_G()/3. * e_false;
        return std::sqrt(H_sq);
    }

    const double
    FriedmannEvolution::get_time_temperature_false(const double& T_false) const
    {
        const double prefac = - 3. * T_false * get_hubble_rate(T_false);
        const double cs_false = eos.get_sound_speed_plus(T_false);
        const double cs_sq = cs_false*cs_false;
        const double dT_dt = prefac * cs_sq;
        return 1. / dT_dt;
    }

    const double
    FriedmannEvolution::get_scale_factor(const double& T_false) const
    {
        require_solved("get_scale_factor");
        double scale_factor = alglib::spline1dcalc(scale_factor_spline, T_false);
        return scale_factor;
    }

    const double 
    FriedmannEvolution::get_scale_factor_ratio(const double& Ttop, const double& Tbottom) const
    {
        if (use_bag_dtdT) { return Tbottom/Ttop; }
        
        require_solved("get_scale_factor_ratio");

        double a_top = get_scale_factor(Ttop);
        double a_bottom = get_scale_factor(Tbottom);
        return a_bottom/a_top;
    }

    const double
    FriedmannEvolution::get_false_vacuum_fraction(const double& T_false) const
    {
        require_solved("get_false_vacuum_fraction");
        double log_I_3 = alglib::spline1dcalc(log_I_3_spline, T_false);
        double I_3 = std::exp(log_I_3);
        return get_false_vacuum_fraction_from_I3(I_3);
    }

    const double
    FriedmannEvolution::get_false_vacuum_fraction_deriv(const double& T_false) const
    {
        require_solved("get_false_vacuum_fraction_deriv");
        double log_I_3, dlog_I_3, d2log_I_3;
        alglib::spline1ddiff(log_I_3_spline, T_false, log_I_3, dlog_I_3, d2log_I_3);
        const double I_3 = std::exp(log_I_3);
        return get_d_false_vacuum_fraction_from_I3(I_3, I_3 * dlog_I_3);
    }

    const double
    FriedmannEvolution::get_nucleation_rate(const double& T_false) const
    {
        require_solved("get_nucleation_rate");
        double log_N = alglib::spline1dcalc(log_nucleation_rate_spline, T_false);
        return std::exp(log_N);
    }

    const double
    FriedmannEvolution::get_bubble_density(const double& T_false) const
    {
        require_solved("get_bubble_density");
        double log_n = alglib::spline1dcalc(log_bubble_number_density_spline, T_false);
        return std::exp(log_n);
    }

    const double
    FriedmannEvolution::get_mean_bubble_radius(const double& T_false) const
    {
        require_solved("get_mean_bubble_radius");
        double log_Rbar = alglib::spline1dcalc(log_mean_bubble_radius_spline, T_false);
        return std::exp(log_Rbar);
    }

    const double
    FriedmannEvolution::get_t(const double& T_false) const
    {
        if(friedmann_splines_computed)
        {
            double log_t = alglib::spline1dcalc(log_time_spline, T_false);
            return std::exp(log_t);
        }

        auto integrand = [this](double Tdash) 
        {
            double dtdT = get_time_temperature_false(Tdash);
            if(std::isnan(dtdT) || std::isinf(dtdT))
            {
                LOG(debug) << "Warning: Encountered NaN or Inf in dtdT at T = " << Tdash << ". Returning 0.";
                return 0.0;
            }
            return dtdT;
        };

        if(t_max <= 0.0)
        {
            throw std::logic_error("FriedmannEvolution::get_t requires solve() to be called first");
        }

        if(T_false >= t_max) { return 0.0; }

        double result = simpson_integrate(integrand, t_max, T_false, 1000);
        return result;
    }

    const double
    FriedmannEvolution::get_T_true(const double& T_false) const
    {
        require_solved("get_T_true");
        double T_true = alglib::spline1dcalc(reheating_spline, T_false);
        return T_true;
    }

    const std::pair<double, double>
    FriedmannEvolution::get_action_expansion(const double& T_false) const
    {
        require_solved("get_action_expansion");

        double X, dX, d2X;
        double Y, dY, d2Y;

        alglib::spline1ddiff(log_time_spline, T_false, X, dX, d2X);
        alglib::spline1ddiff(log_action_spline, T_false, Y, dY, d2Y);

        const double S = std::exp(Y);
        const double t = std::exp(X);

        const double g  = S * dY;
        const double h  = t * dX;

        const double gp = S * (dY * dY + d2Y);
        const double hp = t * (dX * dX + d2X);

        if (std::abs(h) < 1e-300)
        {
            LOG(warning) << "dt/dT ~ 0 at T = " << T_false
                        << "; cannot compute action expansion (degenerate chain rule).";
            return {0.0, 0.0};
        }

        const double dS_dt   = (S/t) * (dY/dX);
        const double d2S_dt2 = (gp * h - g * hp) / (h * h * h);

        const double beta_1 = -dS_dt;

        if (d2S_dt2 < 0.0)
        {
            LOG(warning) << "d^2S/dt^2 < 0 at T = " << T_false
                        << "; beta_2 would be imaginary. Returning beta_2 = 0.";
            return {beta_1, 0.0};
        }

        const double beta_2 = std::sqrt(d2S_dt2);

        return {beta_1, beta_2};
    }

    const TransitionMilestone 
    FriedmannEvolution::get_transition_milestone(const MilestoneType type)
    {
        auto target_function = get_target_function(type);

        TransitionMilestone output(type);

        if(early_exit)
        {
            output.status = MilestoneStatus::NO;
            return output;
        }

        require_solved("get_transition_milestone");

        double t_limit = t_max;

        const auto valid = valid_lower_bound(target_function);
        if(valid)
        {
            double t = find_temperature(target_function);
            if (abs(t_limit - t) < 1e-8)
            {
                output.status = MilestoneStatus::FAST;
                output.temperature = t;
            } else
            {
                output.status = MilestoneStatus::YES;
                output.temperature = t;
            }
        } else 
        {
            output.status = MilestoneStatus::NO;
        }

        return output;
    }

    /*
        The below function is WIP and made with assistance from Claude Code.
    */
    const LifetimeDistribution
    FriedmannEvolution::get_lifetime_distribution(const double& timescale, const double& lifetime_min_fraction)
    {
        require_solved("get_lifetime_distribution");
        LifetimeDistribution distribution_out;
        distribution_out.timescale = timescale;

        const size_t n_grid = system.log_time.size();
        const double n_asymptotic = system.number_density.back();

        LOG(debug) << "Calculating lifetime distribution with timescale = " << timescale << " and lifetime_min_fraction = " << lifetime_min_fraction;
        LOG(debug) << "Number of grid points: " << n_grid;
        LOG(debug) << "Asymptotic number density: " << n_asymptotic;

        // Note: gamma(T) and dh/dt can vary by many orders of magnitude over
        // a small range of t, so we avoid interpolating them directly on the
        // (comparatively coarse) time grid produced by the Friedmann ODE
        // integration. Instead we interpolate the *smooth* quantities
        // (I_2, I_3, T_false, a), which are well resolved by the adaptive
        // ODE stepper, and reconstruct gamma and dh/dt from them:
        //  - gamma(t) = decay_rate.get_gamma(T_false(t)), using
        //    decay_rate's own dedicated spline in temperature, which is
        //    built directly from bounce-action data and is far better
        //    suited to resolving the sharp T-dependence of the nucleation
        //    rate than a spline of log(gamma) vs time would be.
        //  - dh/dt = -4*pi*vw^3 * h * I_2 is the exact analytic derivative
        //    (from d(I_3)/dt = 3*I_2), avoiding numerical differentiation
        //    of a spline of h(t). I_2 and I_3 are splined in log-space since
        //    they can span many orders of magnitude (a direct cubic spline
        //    of the raw values is poorly conditioned and can ring/diverge
        //    on interpolation or extrapolation).
        const double log_min = -700;
        alglib::real_1d_array log_I3_array, log_I2_array, T_false_array, log_time_array, scale_factor_array;
        log_I3_array.setlength(n_grid);
        log_I2_array.setlength(n_grid);
        T_false_array.setlength(n_grid);
        log_time_array.setlength(n_grid);
        scale_factor_array.setlength(n_grid);
        for (size_t i = 0; i < n_grid; ++i)
        {
            log_time_array[i] = system.log_time[i];
            log_I3_array[i] = (system.I_3[i] > 0) ? std::log(system.I_3[i]) : log_min;
            log_I2_array[i] = (system.I_2[i] > 0) ? std::log(system.I_2[i]) : log_min;
            T_false_array[i] = system.T_f[i];
            scale_factor_array[i] = system.a[i];
        }

        alglib::spline1dbuildcubic(log_time_array, log_I3_array, distribution_out.log_I3_spline);
        alglib::spline1dbuildcubic(log_time_array, log_I2_array, distribution_out.log_I2_spline);
        alglib::spline1dbuildcubic(log_time_array, T_false_array, distribution_out.T_false_spline);
        alglib::spline1dbuildcubic(log_time_array, scale_factor_array, distribution_out.scale_factor_spline);

        const double log_t_min = log_time_array[0];
        const double log_t_max = log_time_array[n_grid - 1];
        const double t_max_linear = std::exp(log_t_max);

        // build lifetime grid from lifetime_min_fraction * timescale to 10 * timescale, with 100 points spaced logarithmically
        const double lifetime_min = lifetime_min_fraction * timescale;
        const double lifetime_max = 100.0 * timescale;
        const size_t n_lifetime_grid = 500;
        std::vector<double> lifetime_grid(n_lifetime_grid);
        for (size_t i = 0; i < n_lifetime_grid; ++i)
        {
            lifetime_grid[i] = lifetime_min * std::pow(lifetime_max/lifetime_min, static_cast<double>(i)/static_cast<double>(n_lifetime_grid-1));
        }
        LOG(debug) << "Lifetime grid: min = " << lifetime_grid.front() << ", max = " << lifetime_grid.back() << ", n_points = " << n_lifetime_grid;

        distribution_out.lifetime_values = lifetime_grid;
        distribution_out.distribution_values.resize(n_lifetime_grid);
        distribution_out.chi_values.resize(n_lifetime_grid);

        for (size_t k = 0; k < n_lifetime_grid; ++k)
        {
            const double tau = lifetime_grid[k];

            // Upper limit on t': nucleation must happen early enough that t' + tau <= t_max_linear
            const double t_prime_max = t_max_linear - tau;
            if (t_prime_max <= std::exp(log_t_min))
            {
                distribution_out.distribution_values[k] = 0.0;
                LOG(debug) << "Lifetime grid point " << k << ": tau/timescale = " << tau/timescale << ", out of range — setting to 0";
                continue;
            }
            const double log_t_prime_max = std::log(t_prime_max);

            auto integrand = [&](double s) -> double
            {
                const double t_prime = std::exp(s);
                const double t_double_prime = t_prime + tau;
                const double log_t_double_prime = std::log(t_double_prime);

                // dh/dt evaluated analytically from I_2 and I_3, instead of
                // numerically differentiating a spline of h(t). This avoids
                // amplifying interpolation error where h changes sharply.
                // I_2, I_3 are recovered from log-space splines and clamped
                // before exponentiating so that interpolation/extrapolation
                // error near the edges of the grid cannot blow up to inf/NaN
                // (I_2, I_3 can span many tens of orders of magnitude).
                const double log_I3_val = std::clamp(alglib::spline1dcalc(distribution_out.log_I3_spline, log_t_double_prime), -700.0, 700.0);
                const double log_I2_val = std::clamp(alglib::spline1dcalc(distribution_out.log_I2_spline, log_t_double_prime), -700.0, 700.0);
                const double I3_val = std::exp(log_I3_val);
                const double I2_val = std::exp(log_I2_val);
                double dh_dt = std::min(0.0, get_d_false_vacuum_fraction_from_I3(I3_val, 3.0 * I2_val));

                // gamma evaluated via decay_rate's own temperature spline,
                // rather than re-interpolating gamma on the (coarser) time
                // grid, since decay_rate.get_gamma is specifically built to
                // resolve the sharp T-dependence of the nucleation rate.
                const double T_prime = alglib::spline1dcalc(distribution_out.T_false_spline, s);
                const double gamma = decay_rate.get_gamma(T_prime);

                double a_t_prime = alglib::spline1dcalc(distribution_out.scale_factor_spline, s);
                double a_t_double_prime = alglib::spline1dcalc(distribution_out.scale_factor_spline, log_t_double_prime);
                double expansion_factor = std::pow(a_t_prime / a_t_double_prime, 3.0);

                return t_prime * gamma * dh_dt / (n_asymptotic) * expansion_factor;
            };

            // A single call to an adaptive Gauss-Kronrod integrator over the
            // *entire* [log_t_min, log_t_prime_max] range is not robust here:
            // gamma(t') and dh/dt(t'+tau) can each be sharply peaked over a
            // width that is a tiny fraction of the full range. If the initial
            // (coarse) set of quadrature nodes happens to miss the peak
            // entirely, the two embedded rules agree (both ~0) and the
            // adaptive bisection never triggers further refinement, silently
            // returning ~0 instead of the true (large) contribution. Because
            // the exact node placement shifts slightly with tau (and with
            // tiny upstream floating-point differences), whether a peak is
            // "seen" can differ from one evaluation to the next, which is
            // what produced the run-to-run non-determinism.
            //
            // To make this robust we pre-subdivide the domain using the
            // physical grid points where the transition dynamics are known
            // to be resolved: the ODE's own (adaptively refined) log_time
            // grid, both directly (for gamma, a function of t') and shifted
            // by -tau (for dh/dt, a function of t'+tau). This guarantees no
            // single quadrature interval can span the entire sharp feature
            // undetected, regardless of tau.
            std::vector<double> boundaries;
            boundaries.reserve(2 * n_grid + 2);
            boundaries.push_back(log_t_min);
            for (size_t i = 0; i < n_grid; ++i)
            {
                const double b1 = log_time_array[i];
                if (b1 > log_t_min && b1 < log_t_prime_max) boundaries.push_back(b1);

                const double t_double_prime_grid = std::exp(log_time_array[i]);
                const double t_prime_shifted = t_double_prime_grid - tau;
                if (t_prime_shifted > 0.0)
                {
                    const double b2 = std::log(t_prime_shifted);
                    if (b2 > log_t_min && b2 < log_t_prime_max) boundaries.push_back(b2);
                }
            }
            boundaries.push_back(log_t_prime_max);
            std::sort(boundaries.begin(), boundaries.end());
            boundaries.erase(std::unique(boundaries.begin(), boundaries.end()), boundaries.end());

            double integral = 0.0;
            for (size_t b = 0; b + 1 < boundaries.size(); ++b)
            {
                const double lo = boundaries[b];
                const double hi = boundaries[b + 1];
                if (hi - lo < 1e-13) continue;
                // Each subinterval is already bounded by the ODE's own grid
                // points, so the underlying I_2/I_3/T_false/a splines are
                // effectively single smooth cubic pieces within it. The only
                // remaining source of a hard-to-resolve feature is that
                // decay_rate.get_gamma is a *piecewise-linear* spline in
                // temperature (~O(100) breakpoints), so composed with
                // T_false(s) it has small derivative kinks that don't align
                // with our subdivision boundaries. Chasing those kinks down
                // to a very tight tolerance (as opposed to just resolving the
                // physical peak) is what made this loop extremely slow
                // (every subinterval, for every one of the ~500 lifetime
                // values, would recurse close to max_depth). A shallow depth
                // with a moderate tolerance resolves the physical shape
                // (which is all we need, since we are already summing many
                // such subintervals) without paying for that recursion.
                integral += boost::math::quadrature::gauss_kronrod<double, 31>::integrate(integrand, lo, hi, 3, 1e-6);
            }
            distribution_out.distribution_values[k] = - integral ;
            distribution_out.lifetime_values[k] = tau;

            // LOG(debug) << "Lifetime grid point " << k << ": tau = " << tau / timescale << ", distribution value = " << distribution_out.distribution_values[k];
        }

        // calculate mean lifetime as ∫ τ P(τ) dτ / ∫ P(τ) dτ.
        // The grid is logarithmically spaced, so the quadrature weight is
        // dτ = τ d(ln τ), giving ∫f dτ ≈ Σ f(τ_k) τ_k Δ(ln τ).
        // The common Δ(ln τ) factor cancels in the ratio, leaving:
        //   <τ> = Σ τ_k² P(τ_k) / Σ τ_k P(τ_k)
        double mean_lifetime_numerator = 0.0;
        double mean_lifetime_denominator = 0.0;
        for (size_t k = 0; k < n_lifetime_grid; ++k)
        {
            const double tau = lifetime_grid[k];
            mean_lifetime_numerator += tau * tau * distribution_out.distribution_values[k];
            mean_lifetime_denominator += tau * distribution_out.distribution_values[k];
        }
        double mean_lifetime = mean_lifetime_numerator / mean_lifetime_denominator;
        distribution_out.mean_lifetime = mean_lifetime;
        LOG(debug) << "Mean lifetime = " << mean_lifetime;


        // normalise distribution and chi values by mean lifetime
        for (size_t k = 0; k < n_lifetime_grid; ++k)
        {
            distribution_out.distribution_values[k] *= mean_lifetime;
            const double tau = lifetime_grid[k];
            distribution_out.chi_values[k] = tau / mean_lifetime;
        }

        // renormalise distribution as a function of chi to ensure ∫ P(χ) dχ = 1.0
        double integral_chi = 0.0;
        for (size_t k = 0; k < n_lifetime_grid - 1; ++k)
        {
            const double chi_k = distribution_out.chi_values[k];
            const double chi_k1 = distribution_out.chi_values[k + 1];
            const double P_k = distribution_out.distribution_values[k];
            const double P_k1 = distribution_out.distribution_values[k + 1];
            integral_chi += 0.5 * (P_k + P_k1) * (chi_k1 - chi_k);
        }
        for (size_t k = 0; k < n_lifetime_grid; ++k)
        {
            distribution_out.distribution_values[k] /= integral_chi;
        }

        return distribution_out;
    }

    double
    FriedmannEvolution::monotonic_limit(const std::function<double(double)>& e_of_T, const std::function<double(double)>& p_of_T,
                                        const double& T_start, const double& T_end, const int& n_steps) const
    {
        const double monotonicity_tol = 10.0 * temperature_abs_tol;
        const double dT = (T_end - T_start) / n_steps;
        const double sign = (dT > 0.0) ? 1.0 : -1.0;   // e(T) and p(T) must change with this sign along the scan

        double e_prev = e_of_T(T_start);
        double p_prev = p_of_T(T_start);

        for (int i = 1; i <= n_steps; ++i)
        {
            // clamp, as rounding can put the last point just beyond T_end
            const double T = (i == n_steps) ? T_end : T_start + i * dT;
            const double e = e_of_T(T);
            const double p = p_of_T(T);

            if (sign * (e - e_prev) < -monotonicity_tol || sign * (p - p_prev) < -monotonicity_tol)
            {
                return T - dT;
            }
            e_prev = e;
            p_prev = p;
        }
        return T_end;
    }

    void
    FriedmannEvolution::refine_temperature_bounds()
    {
        const int N = 1000;

        // False phase: scan the decay-rate range down from t_max, raising t_min to where e(T) and p(T) stop decreasing
        auto e_false = [this](double T) { return eos.get_energy_plus(T); };
        auto p_false = [this](double T) { return eos.get_pressure_plus(T); };
        const double t_min_refined = monotonic_limit(e_false, p_false, t_max, t_min, N - 1);
        if (t_min_refined != t_min)
        {
            t_min = t_min_refined;
            LOG(debug) << "Refining temperature bounds: setting t_min to " << t_min << " to keep the false phase e(T) and p(T) monotonic";
        }

        // True phase: start from its full EoS range and trim both ends to the monotonic region around Tc.
        // T_true doesn't need to be fixed to the decay rate range, only where e_minus can be inverted.
        auto e_true = [this](double T) { return eos.get_energy_minus(T); };
        auto p_true = [this](double T) { return eos.get_pressure_minus(T); };
        const double t_lo = eos.get_t_min_true();
        const double t_hi = eos.get_t_max_true();
        const double T_c = std::clamp(t_max, t_lo, t_hi);
        const int N_lo = std::max(1, static_cast<int>(std::ceil((N - 1) * (T_c - t_lo) / (t_hi - t_lo))));
        const int N_hi = std::max(1, static_cast<int>(std::ceil((N - 1) * (t_hi - T_c) / (t_hi - t_lo))));
        t_min_true = (T_c > t_lo) ? monotonic_limit(e_true, p_true, T_c, t_lo, N_lo) : t_lo;
        t_max_true = (T_c < t_hi) ? monotonic_limit(e_true, p_true, T_c, t_hi, N_hi) : t_hi;
        LOG(debug) << "True phase temperature bracket [" << t_min_true << ", " << t_max_true
                   << "] (EoS range [" << t_lo << ", " << t_hi << "])";
    }

    const double
    FriedmannEvolution::get_hubble_rate(const double& true_vacuum_fraction, const double& e_false, const double& e_true) const
    {
        const double e_averaged = (1-true_vacuum_fraction)*e_false + true_vacuum_fraction*e_true;
        const double hubble_sq = 8. * M_PI * PhaseTracer::newton_G()/3. * e_averaged;
        return std::sqrt(hubble_sq);
    }

    const double
    FriedmannEvolution::get_false_vacuum_fraction_from_I3(const double& I3) const
    {
        double Veff = 4.0 * M_PI * vw*vw*vw / 3.0 * I3;
        return exp(-Veff);
    }

    const double
    FriedmannEvolution::get_d_false_vacuum_fraction_from_I3(const double& I3, const double& I3_dot) const
    {
        double pf = get_false_vacuum_fraction_from_I3(I3);
        return - 4.0 * M_PI * vw*vw*vw / 3.0 * pf * I3_dot;
    }

    double
    FriedmannEvolution::invert_energy(const std::function<double(double)>& e_of_T, const double& e, const double& T_lo,
                                      const double& T_hi, double tol, boost::uintmax_t max_iter, bool& clamped) const
    {
        // e(T) increases monotonically on [T_lo, T_hi] (see refine_temperature_bounds), so energies outside
        // [e(T_lo), e(T_hi)] clamp to the nearer end and anything inside has a bracketed root.
        clamped = false;
        if (e <= e_of_T(T_lo)) { clamped = e < e_of_T(T_lo); return T_lo; }
        if (e >= e_of_T(T_hi)) { clamped = e > e_of_T(T_hi); return T_hi; }

        auto root_pair = boost::math::tools::toms748_solve(
            [&](double T) { return e_of_T(T) - e; },
            T_lo, T_hi,
            [=](double l, double u){ return std::abs(u - l) < tol; },
            max_iter
        );
        return (root_pair.first + root_pair.second) / 2.0;
    }

    double
    FriedmannEvolution::match_T_true(const double& e_true, double tol, boost::uintmax_t max_iter)
    {
        bool clamped;
        const double T_true = invert_energy([this](double T) { return eos.get_energy_minus(T); },
                                            e_true, t_min_true, t_max_true, tol, max_iter, clamped);
        if (clamped && !true_temperature_clamped)
        {
            true_temperature_clamped = true;
            LOG(debug) << "True vacuum energy " << e_true << " lies outside the true phase bracket ["
                       << t_min_true << ", " << t_max_true << "]; clamping T_true to " << T_true
                       << " (logged once per solve).";
        }
        return T_true;
    }

    double
    FriedmannEvolution::match_T_false(const double& e_false, double tol, boost::uintmax_t max_iter)
    {
        bool clamped;
        return invert_energy([this](double T) { return eos.get_energy_plus(T); },
                             e_false, t_min, t_max, tol, max_iter, clamped);
    }

    void
    FriedmannEvolution::evolve_friedmann()
    {
        const double e_false_min = eos.get_energy_plus(t_min);
        true_temperature_clamped = false;

        namespace odeint = boost::numeric::odeint;
        using state_type = std::array<double, 10>;

        // Normalise dimensional quantities by a constant Href
        const double H_ref = get_hubble_rate(t_max);
        const double H_ref2 = H_ref * H_ref;
        const double H_ref3 = H_ref2 * H_ref;
        const double H_ref4 = H_ref3 * H_ref;

        auto rhs = [&](const state_type& state, state_type& dstate, double tau)
        {
            const double e_false = state[0];
            const double e_true  = state[1];
            const double a       = state[2];
            const double I_0     = state[3];
            const double I_1     = state[4];
            const double I_2     = state[5];
            const double I_3     = state[6];
            const double nucleation_rate = state[7];
            const double number_density = state[8];
            const double J = std::max(0.0, state[9]);

            const double T_true = match_T_true(e_true, root_tol);
            const double T_false = match_T_false(e_false, root_tol);

            const double p_false = eos.get_pressure_plus(T_false);
            const double p_true = eos.get_pressure_minus(T_true);
            const double latent_heat = e_false - e_true;

            const double false_vacuum_fraction = get_false_vacuum_fraction_from_I3(I_3);
            const double true_vacuum_fraction = 1 - false_vacuum_fraction;

            const double hubble = get_hubble_rate(true_vacuum_fraction, e_false, e_true);
            const double gamma = decay_rate.get_gamma(T_false);

            const double time = std::exp(tau);
            const double time_H = time * H_ref;         // dimensionless time
            const double hubble_ratio = hubble / H_ref;

            dstate[2] = time * a * hubble;

            dstate[3] = time_H * (gamma / H_ref4 - 3.0 * hubble_ratio * I_0); // d(I_0/H_ref^3)/d(ln t)
            dstate[4] = time_H * (      I_0      - 2.0 * hubble_ratio * I_1); // d(I_1/H_ref^2)/d(ln t)
            dstate[5] = time_H * (2.0 * I_1      - 1.0 * hubble_ratio * I_2); // d(I_2/H_ref)/d(ln t)
            dstate[6] = time_H * (3.0 * I_2);                                 // d(I_3)/d(ln t)

            const double deriv_true_vacuum_fraction = 4.0/3.0*M_PI*vw*vw*vw * false_vacuum_fraction * dstate[6];
            const double reheating = (true_vacuum_fraction < 1e-30) ? 0.0 : deriv_true_vacuum_fraction/true_vacuum_fraction * latent_heat;

            dstate[0] = time * (- 3.0 * hubble * (e_false + p_false));           // d(e_false)/d(ln t)
            dstate[1] = time * (- 3.0 * hubble * (e_true + p_true)) + reheating; // d(e_true)/d(ln t)

            dstate[7] = time * (4.0/3.0 * M_PI * gamma * false_vacuum_fraction / (hubble*hubble*hubble));
            dstate[8] = time_H * (- 3.0 * hubble_ratio * number_density + gamma * false_vacuum_fraction / H_ref4); // d(n/H_ref^3)/d(ln t)
            dstate[9] = (number_density < 1e-100) ? 0.0 : time_H * (number_density - 2.0 * hubble_ratio * J);      // d(J/H_ref^2)/d(ln t)
        };

        auto observer = [&](const state_type& state, double tau)
        {
            const double e_false = state[0];
            const double e_true  = state[1];
            const double a       = state[2];
            const double I_0     = state[3] * H_ref3;
            const double I_1     = state[4] * H_ref2;
            const double I_2     = state[5] * H_ref;
            const double I_3     = state[6];
            const double nucleation_rate = state[7];
            const double number_density = state[8] * H_ref3;
            const double J = std::max(0.0, state[9]) * H_ref2;
            const double mean_bubble_radius = (number_density > 1e-100) ? J / number_density : 0.0;

            const double T_false = match_T_false(e_false, root_tol);
            const double T_true  = match_T_true(e_true, root_tol);

            // Stop once the false phase leaves the decay-rate range
            const bool false_phase_at_bound = T_false <= t_min || e_false <= e_false_min;
            if (false_phase_at_bound)
            {
                throw TransitionCompleteException{};
            }

            const double p_false = eos.get_pressure_plus(T_false);
            const double p_true  = eos.get_pressure_minus(T_true);
            const double s_false = eos.get_entropy_plus(T_false);
            const double s_true  = eos.get_entropy_minus(T_true);

            const double false_vacuum_fraction = get_false_vacuum_fraction_from_I3(I_3);
            const double true_vacuum_fraction = 1 - false_vacuum_fraction;

            const double hubble = get_hubble_rate(true_vacuum_fraction, e_false, e_true);
            const double action = decay_rate.get_action(T_false) / T_false;
            const double gamma  = decay_rate.get_gamma(T_false);

            const double t = std::exp(tau);

            LOG(trace) << "Friedmann evolution: tau = " << tau << ", t = " << t << ", T_false = " << T_false << ", T_true = " << T_true
                       << ", log(I_3) = " << std::log(I_3)
                       << ", true vacuum fraction = " << true_vacuum_fraction
                       << ", scale factor a = " << a << "\n";

            system.log_time.push_back(tau);
            system.time.push_back(t);
            system.e_f.push_back(e_false);
            system.e_t.push_back(e_true);
            system.p_f.push_back(p_false);
            system.p_t.push_back(p_true);
            system.w_f.push_back(e_false + p_false);
            system.w_t.push_back(e_true  + p_true);
            system.s_f.push_back(s_false);
            system.s_t.push_back(s_true);
            system.T_f.push_back(T_false);
            system.T_t.push_back(T_true);
            system.hubble.push_back(hubble);
            system.a.push_back(a);
            system.action.push_back(action);
            system.gamma.push_back(gamma);
            system.I_0.push_back(I_0);
            system.I_1.push_back(I_1);
            system.I_2.push_back(I_2);
            system.I_3.push_back(I_3);
            system.nucleation_rate.push_back(nucleation_rate);
            system.number_density.push_back(number_density);
            system.mean_bubble_radius.push_back(mean_bubble_radius);
            
        };

        // set initial time to be just below critical temp
        LOG(debug) << "Friedmann evolution temperature bounds: t_min = " << t_min << ", t_max = " << t_max;
        double d_temp = initial_temperature_offset*(t_max - t_min);
        double T_initial = t_max - d_temp;

        const double e_initial = eos.get_energy_plus(t_max);
        state_type initial_state = {e_initial, e_initial, 1.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0};
        double initial_time = std::log(0 - d_temp*get_time_temperature_false(T_initial));

        // estimate final time to be at t_min, but add a buffer to ensure we capture the full transition
        double final_time = std::log(get_t(t_min)) + 1.0;

        double dt = (final_time - initial_time)/(1000.0-1.0);

        LOG(debug) << "Starting Friedmann evolution from T_initial = " << T_initial << " Unit at time " << exp(initial_time) << " Unit^-1, with estimated final time " << exp(final_time) << " Unit^-1";

        LOG(debug) << "ODE tolerances: abs = " << ode_abs_tol << ", rel = " << ode_rel_tol
                   << ", max step (ln t) = " << ode_max_step << ", root tol = " << root_tol;
        auto stepper = odeint::make_controlled(ode_abs_tol, ode_rel_tol, ode_max_step, odeint::runge_kutta_dopri5<state_type>());

        state_type x = initial_state;
        double t = initial_time;
        double dt_step = dt;

        const double min_dt = 1e-9 * std::abs(final_time - initial_time);
        const int max_stalled_attempts = 1000;
        int stalled_attempts = 0;

        try
        {
            observer(x, t);

            while (t < final_time)
            {
                if (t + dt_step > final_time) { dt_step = final_time - t; }

                auto result = stepper.try_step(rhs, x, t, dt_step);

                if (result == odeint::success) { observer(x, t); }

                if (std::abs(dt_step) < min_dt)
                {
                    ++stalled_attempts;
                    if (stalled_attempts > max_stalled_attempts)
                    {
                        throw IntegrationStalledException{};
                    }
                } else
                {
                    stalled_attempts = 0;
                }
            }
        }
        catch (const TransitionCompleteException&) 
        {
            LOG(debug) << "Transition complete: reached bounds on temperature.";
        } catch (const FalseVacuumTrappingException&) 
        {
            LOG(fatal) << "False Vacuum becomes trapped.";
            throw std::runtime_error("False Vacuum becomes trapped.");
        } catch (const IntegrationStalledException&)
        {
            LOG(warning) << "Friedmann evolution stalled: step size collapsed near tau = " << t
                         << " (T_false = " << match_T_false(x[0]) << ") without reaching the target temperature bound. "
                         << "Terminating integration early with the results accumulated so far.";
        } catch (const std::domain_error& e) {
            LOG(debug) << "Boost rootfinder error: integration stopped.";
        }
    }

    const void
    FriedmannEvolution::fit_friedmann_splines() const
    {
        if (system.time.empty())
        {
            LOG(warning) << "Friedmann system is empty. Cannot fit splines.";
            friedmann_splines_computed = false;
            return;
        }

        LOG(trace) << "Fitting splines to Friedmann system with " << system.time.size() << " data points.";

        // T_false must be strictly decreasing.
        std::vector<std::size_t> keep = {0};
        for (std::size_t i = 1; i < system.time.size(); ++i)
        {
            if (system.T_f[i] < system.T_f[keep.back()]) { keep.push_back(i); }
        }
        if (keep.size() < system.time.size())
        {
            LOG(debug) << "Dropped " << system.time.size() - keep.size()
                       << " Friedmann points with repeated or increasing T_false before fitting splines.";
        }
        if (keep.size() < 4)
        {
            throw std::runtime_error("Friedmann solution has too few distinct temperatures (" +
                                     std::to_string(keep.size()) + ") to fit splines.");
        }
        const std::size_t n = keep.size();

        alglib::real_1d_array T_false_array;
        alglib::real_1d_array T_true_array; 
        alglib::real_1d_array log_time_array;
        alglib::real_1d_array scale_factor_array;
        alglib::real_1d_array hubble_rate_array;
        alglib::real_1d_array log_action_array;
        alglib::real_1d_array log_I_3_array;
        alglib::real_1d_array log_nucleation_rate_array;
        alglib::real_1d_array log_bubble_number_density_array;
        alglib::real_1d_array log_mean_bubble_radius_array;

        T_false_array.setlength(n);
        T_true_array.setlength(n);
        log_time_array.setlength(n);
        scale_factor_array.setlength(n);
        hubble_rate_array.setlength(n);
        log_action_array.setlength(n);
        log_I_3_array.setlength(n);
        log_nucleation_rate_array.setlength(n);
        log_bubble_number_density_array.setlength(n);
        log_mean_bubble_radius_array.setlength(n);

        auto log_safe = [](double x, std::string caller = "") 
        {
            LOG(trace) << "Computing log_safe for " << caller << " with value: " << x;
            if (x <= 0.0 || std::isnan(x) || std::isinf(x)) { return -700.0; }
            return std::log(x);
        };

        LOG(trace) << "Populating arrays for spline fitting.";

        for (std::size_t k = 0; k < n; ++k)
        {
            const std::size_t i = keep[k];
            T_false_array[k] = system.T_f[i];
            T_true_array[k] = system.T_t[i];
            log_time_array[k] = system.log_time[i];
            scale_factor_array[k] = system.a[i];
            hubble_rate_array[k] = system.hubble[i];
            log_action_array[k] = (i==0) ? -700 : log_safe(system.action[i], "log_action");
            log_I_3_array[k] = (i==0) ? -700 : log_safe(system.I_3[i], "log_I_3");
            log_nucleation_rate_array[k] = (i==0) ? -700 : log_safe(system.nucleation_rate[i], "log_nucleation_rate");
            log_bubble_number_density_array[k] = (i==0) ? -700 : log_safe(system.number_density[i], "log_bubble_number_density");
            log_mean_bubble_radius_array[k] = (i==0) ? -700 : log_safe(system.mean_bubble_radius[i], "log_mean_bubble_radius");
        }

        LOG(trace) << "Fitting splines to Friedmann system data.";

        alglib::spline1dbuildcubic(T_false_array, T_true_array, reheating_spline); LOG(trace) << "Fitted reheating spline.";
        alglib::spline1dbuildcubic(T_false_array, log_time_array, log_time_spline); LOG(trace) << "Fitted log(time) spline.";
        alglib::spline1dbuildcubic(T_false_array, scale_factor_array, scale_factor_spline); LOG(trace) << "Fitted scale factor spline.";
        alglib::spline1dbuildcubic(T_false_array, hubble_rate_array, hubble_rate_spline); LOG(trace) << "Fitted Hubble rate spline.";
        alglib::spline1dbuildcubic(T_false_array, log_action_array, log_action_spline); LOG(trace) << "Fitted log(action) spline.";
        alglib::spline1dbuildmonotone(T_false_array, log_I_3_array, log_I_3_spline); LOG(trace) << "Fitted log(I_3) spline.";
        alglib::spline1dbuildmonotone(T_false_array, log_nucleation_rate_array, log_nucleation_rate_spline); LOG(trace) << "Fitted log(nucleation rate) spline.";
        alglib::spline1dbuildmonotone(T_false_array, log_bubble_number_density_array, log_bubble_number_density_spline); LOG(trace) << "Fitted log(bubble number density) spline.";
        alglib::spline1dbuildmonotone(T_false_array, log_mean_bubble_radius_array, log_mean_bubble_radius_spline); LOG(trace) << "Fitted log(mean bubble radius) spline.";

        friedmann_splines_computed = true;
    }

    const double 
    FriedmannEvolution::find_temperature(std::function<double(double)> target_function, double tol, boost::uintmax_t max_iter)
    {
        std::pair<double, double> bracket = {t_min, t_max};

        auto root_pair = boost::math::tools::toms748_solve(
            target_function,
            bracket.first,
            bracket.second,
            [=](double l, double u){ return std::abs(u - l) < tol; },
            max_iter
        );

        double root = (root_pair.first + root_pair.second) / 2.0;
        return root;
    }

    std::function<double(double)> 
    FriedmannEvolution::get_target_function(const MilestoneType type)
    {
        switch (type) 
        {
            case MilestoneType::ONSET:
                return [this](double T) {return get_false_vacuum_fraction(T) - onset_target;};
            case MilestoneType::PERCOLATION:
                return [this](double T) {return get_false_vacuum_fraction(T) - percolation_target;};
            case MilestoneType::COMPLETION:
                return [this](double T) {return get_false_vacuum_fraction(T) - completion_target;};
            case MilestoneType::NUCLEATION:
                // code assumes the target function is monotonically decreasing, so multiply by -1
                return [this](double T) {return -(get_nucleation_rate(T) - nucleation_target);};
            default:
                throw std::invalid_argument("Invalid MilestoneType provided.");
        }
    }
    
    double
    FriedmannEvolution::simpson_integrate(const std::function<double(double)>& integrand, const double& x_min, const double& x_max, const int& steps) const
    {
        double h = (x_max - x_min) / steps;
        double sum = integrand(x_min) + integrand(x_max);
        for (int i = 1; i < steps; i += 2)
        {
            sum += 4.0 * integrand(x_min + i * h);
        }
        for (int i = 2; i < steps - 1; i += 2)
        {
            sum += 2.0 * integrand(x_min + i * h);
        }
        return sum * h / 3.0;
    }

} // namespace PhaseTracer