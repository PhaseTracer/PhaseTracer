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

#ifndef POTENTIAL_TOY_INVERSE_PT_HPP_INCLUDED
#define POTENTIAL_TOY_INVERSE_PT_HPP_INCLUDED

/**
  One-field toy with the phase sequence S -> B -> S -> B, whose middle step can be inverse.
  One real scalar phi with a Z2 symmetry (phi -> -phi):

    V(phi, T) = 1/2 a_eff(T) phi^2 - lam/4 phi^4 + phi^6 / (6 Lambda(T)^2) - pi^2/90 g_*(T) T^4

    a_eff(T)  = a(T) s(T)^2
    a(T)      = m2 Lam^2 + [kpsi - kchi f(T)] T^2,   kpsi = kpsi0 / M^2,  kchi = kchi0 / M^2
    Lambda(T) = Lam s(T)
    s(T)      = 1 - dLam [1 - fL(T)]
    f(T)      = 1/2 [1 + tanh((T - M Lam) / delta)],          delta = delta0 M Lam
    fL(T)     = 1/2 [1 + tanh((T - xL M Lam) / (wL M Lam))]
    g_*(T)    = g0 + gchi f(T)

  M, m2, xL and wL are given in units of Lam (m2 in units of Lam^2). The phases depend only on
  r(T) = a(T) / (lam^2 Lam^2): S and B are degenerate at r = 3/16, so the critical temperatures are the roots
  of that equation. The default parameters (benchmark point) give T_c ~ (0.394, 0.2158, 0.1249) Lam.

  C++ translation of InversePTModel in example/InverseTransition/inverse_pt_model.py.
*/

#include <algorithm>
#include <cmath>
#include <functional>
#include <vector>

#include "potential.hpp"
#include "pow.hpp"
#include "property.hpp"

namespace EffectivePotential {

class ToyInversePT : public Potential {
public:
  // ---- potential
  double V(Eigen::VectorXd x, double T) const override {
    const double phi = x[0];
    return 0.5 * a_eff(T) * square(phi) - 0.25 * lam * pow_4(phi) + pow_int(phi, 6) / (6. * square(Lambda(T)))
           + V_bg(T);
  }

  size_t get_n_scalars() const override { return 1; }

  std::vector<Eigen::VectorXd> apply_symmetry(Eigen::VectorXd x) const override {
    return {-x};
  }

  Eigen::VectorXd dV_dx(Eigen::VectorXd x, double T) const override {
    const double phi = x[0];
    Eigen::VectorXd d(1);
    d(0) = a_eff(T) * phi - lam * cube(phi) + pow_int(phi, 5) / square(Lambda(T));
    return d;
  }

  Eigen::MatrixXd d2V_dx2(Eigen::VectorXd x, double T) const override {
    const double phi = x[0];
    Eigen::MatrixXd d(1, 1);
    d(0, 0) = a_eff(T) - 3. * lam * square(phi) + 5. * pow_4(phi) / square(Lambda(T));
    return d;
  }

  Eigen::VectorXd d2V_dxdt(Eigen::VectorXd x, double T) const override {
    const double phi = x[0];
    // d/dT [phi^5 / Lambda^2] = -2 phi^5 Lambda' / Lambda^3
    Eigen::VectorXd d(1);
    d(0) = da_eff_dT(T) * phi - 2. * pow_int(phi, 5) * dLambda_dT(T) / cube(Lambda(T));
    return d;
  }

  // ---- temperature-dependent ingredients
  /** Smooth decoupling step for the heavy species chi */
  double f(double T) const {
    return 0.5 * (1. + std::tanh((T - M * Lam) / delta_phys()));
  }

  /** Smooth step for the drop in the field scale */
  double fL(double T) const {
    return 0.5 * (1. + std::tanh((T - MLam_phys()) / wLam_phys()));
  }

  /** Field-scale rescaling: Lambda(T) = Lam s(T) */
  double s(double T) const {
    return 1. - dLam * (1. - fL(T));
  }

  /** Temperature-dependent field scale */
  double Lambda(double T) const {
    return Lam * s(T);
  }

  /** Shape coefficient, which decides the phase structure through r(T) */
  double a(double T) const {
    return m2 * square(Lam) + (kpsi() - kchi() * f(T)) * square(T);
  }

  /** Shape ratio r(T) = a(T) / (lam^2 Lam^2) */
  double r(double T) const {
    return a(T) / (square(lam) * square(Lam));
  }

  /** Coefficient of phi^2 / 2, rescaled with the field scale */
  double a_eff(double T) const {
    return a(T) * square(s(T));
  }

  /** Relativistic degrees of freedom in the field-independent background */
  double gstar(double T) const {
    return g0 + gchi * f(T);
  }

  /** Field-independent background free energy */
  double V_bg(double T) const {
    return -(M_PI * M_PI / 90.) * gstar(T) * pow_4(T);
  }

  /**
    Critical temperatures, i.e. roots of r(T) = 3/16, found by scanning [0.2, 5] M Lam with n points for sign
    changes and bisecting each bracket. Returned in descending order.
  */
  std::vector<double> get_critical_temperatures(int n = 8000) const {
    const double r_c = 3. / 16.;
    const auto g = [&](double T) { return r(T) - r_c; };
    const double T_min = 0.2 * M * Lam;
    const double T_max = 5. * M * Lam;

    std::vector<double> roots;
    const double dT = (T_max - T_min) / (n - 1);
    double T_lo = T_min;
    double g_lo = g(T_lo);
    for (int i = 1; i < n; ++i) {
      const double T_hi = T_min + i * dT;
      const double g_hi = g(T_hi);
      if (g_lo * g_hi < 0.) {
        double lo = T_lo, hi = T_hi, glo = g_lo;
        for (int it = 0; it < 200 && hi - lo > 1e-14 * hi; ++it) {
          const double mid = 0.5 * (lo + hi);
          const double gmid = g(mid);
          if (glo * gmid <= 0.) {
            hi = mid;
          } else {
            lo = mid;
            glo = gmid;
          }
        }
        roots.push_back(0.5 * (lo + hi));
      }
      T_lo = T_hi;
      g_lo = g_hi;
    }
    std::sort(roots.begin(), roots.end(), std::greater<double>());
    return roots;
  }

private:
  // ---- dimensionful coefficients derived from the inputs
  double kpsi() const { return kpsi0 / square(M); }
  double kchi() const { return kchi0 / square(M); }
  double delta_phys() const { return delta0 * M * Lam; }
  double MLam_phys() const { return xL * M * Lam; }
  double wLam_phys() const { return wL * M * Lam; }

  // ---- temperature derivatives
  double df_dT(double T) const {
    const double sech = 1. / std::cosh((T - M * Lam) / delta_phys());
    return 0.5 * square(sech) / delta_phys();
  }

  double dfL_dT(double T) const {
    const double sech = 1. / std::cosh((T - MLam_phys()) / wLam_phys());
    return 0.5 * square(sech) / wLam_phys();
  }

  double ds_dT(double T) const { return dLam * dfL_dT(T); }

  double dLambda_dT(double T) const { return Lam * ds_dT(T); }

  double da_dT(double T) const {
    return 2. * (kpsi() - kchi() * f(T)) * T - kchi() * df_dT(T) * square(T);
  }

  double da_eff_dT(double T) const {
    return da_dT(T) * square(s(T)) + 2. * a(T) * s(T) * ds_dT(T);
  }

  PROPERTY(double, Lam, 1.);     // field scale; all other dimensionful inputs are in units of it
  PROPERTY(double, lam, 1.);     // quartic (negative sign in V)
  PROPERTY(double, M, 0.2);      // chi decoupling temperature / Lam
  PROPERTY(double, m2, 0.11);    // T = 0 mass^2 at the origin / Lam^2
  PROPERTY(double, dLam, 0.85);  // fractional drop of Lambda(T)
  PROPERTY(double, xL, 1.);      // location of the drop / M
  PROPERTY(double, wL, 0.08);    // width of the drop / M
  PROPERTY(double, g0, 100.);    // background relativistic dof
  PROPERTY(double, gchi, 4.);    // chi dof
  PROPERTY(double, kpsi0, 0.2);  // positive thermal-mass coefficient in units of 1/M^2
  PROPERTY(double, kchi0, 0.18); // negative thermal-mass coefficient in units of 1/M^2
  PROPERTY(double, delta0, 0.15); // width of the chi decoupling step / M
};

} // namespace EffectivePotential

#endif // POTENTIAL_TOY_INVERSE_PT_HPP_INCLUDED
