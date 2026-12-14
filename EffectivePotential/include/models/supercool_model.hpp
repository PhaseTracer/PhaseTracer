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

#ifndef POTENTIAL_SUPERCOOL_MODEL_HPP_INCLUDED
#define POTENTIAL_SUPERCOOL_MODEL_HPP_INCLUDED

/**
  Toy model with with supercooling.
*/

#include "one_loop_potential.hpp"
#include "property.hpp"
#include "pow.hpp"
#include "logger.hpp"
#include <cmath>
#include <iostream>
#include <fstream>
#include <stdexcept>
#include <vector>
#include "boost/filesystem.hpp"

namespace EffectivePotential {
class SuperCoolModel : public OneLoopPotential {
protected:
  struct CWFieldDerivatives {
    double gradient = 0.;
    double curvature = 0.;
  };

  CWFieldDerivatives cw_derivatives_for_fit(double field) const {
    const double scale_sq = square(get_renormalization_scale());
    CWFieldDerivatives result;
    auto add_mass = [&](double mass, double first, double second, double dof, double scheme) {
      if (!std::isfinite(mass)) {
        throw std::runtime_error("Nonfinite squared mass in SuperCoolModel one-loop fit");
      }
      // The spectrum fit includes only positive squared masses above its cutoff.
      if (mass <= 1e-10) {
        return;
      }
      const double log_term = std::log(mass / scale_sq) - scheme + 0.5;
      result.gradient += dof * mass * first * log_term;
      result.curvature += dof * ((square(first) + mass * second) * log_term + square(first));
    };

    add_mass(get_scalar_masses_sq(Eigen::VectorXd::Constant(1, field), 0.)[0],
             6. * lambda * field + 2. * kappa, 6. * lambda, get_scalar_dofs()[0], 1.5);

    // A vector or fermion squared mass is its value at field = 1 times field².
    const Eigen::VectorXd unit_field = Eigen::VectorXd::Ones(1);
    auto add_quadratic_masses = [&](const std::vector<double> &coefficients,
                                    const std::vector<double> &dofs, double scheme, double sign) {
      for (std::size_t i = 0; i < coefficients.size(); ++i) {
        const double coefficient = coefficients[i];
        add_mass(coefficient * square(field), 2. * coefficient * field, 2. * coefficient, sign * dofs[i], scheme);
      }
    };
    add_quadratic_masses(get_vector_masses_sq(unit_field), get_vector_dofs(), 5. / 6., 1.);
    add_quadratic_masses(get_fermion_masses_sq(unit_field), get_fermion_dofs(), 1.5, -1.);

    const double normalization = 32. * M_PI * M_PI;
    result.gradient /= normalization;
    result.curvature /= normalization;
    return result;
  }

private:
  void init(double kappa_, double mu_sq_, double lambda_, double mu0_sq_) {
    mu_sq = mu_sq_;
    kappa = kappa_;
    lambda = lambda_;
    mu0_sq = mu0_sq_;
    vSq = pow(get_renormalization_scale(), 2);
  }

  void fit_parameters_at_one_loop(double kappa_) {
    const double v = get_renormalization_scale();
    const double mh_sq = square(mh);
    init(kappa_, 0., (mh_sq - kappa_ * v) / (2. * square(v)), 0.);
    mu0_sq = mu_sq = kappa * v + lambda * vSq;
    for (int i = 0; i < 50; ++i) {
      const double previous_mu_sq = mu_sq;
      const double previous_lambda = lambda;
      const auto loop = cw_derivatives_for_fit(v);
      lambda = (mh_sq - kappa * v + loop.gradient / v - loop.curvature) / (2. * vSq);
      mu0_sq = kappa * v + lambda * vSq;
      mu_sq = mu0_sq + loop.gradient / v;
      if (!std::isfinite(mu_sq) || !std::isfinite(lambda) ||
          std::abs(mu_sq) > 1e10 || std::abs(lambda) > 100.) {
        throw std::runtime_error("SuperCoolModel one-loop fit produced invalid coefficients");
      }
      if (std::abs(mu_sq - previous_mu_sq) < 1e-5 && std::abs(lambda - previous_lambda) < 1e-5) {
        return;
      }
    }
    throw std::runtime_error("SuperCoolModel one-loop fit did not converge");
  }

  void init(const std::vector<double> &point) {
    if (point.size() == 1) {
      fit_parameters_at_one_loop(point[0]);
    } else if (point.size() == 4) {
      init(point[0], point[1], point[2], point[3]);
    } else {
      throw std::invalid_argument("SuperCoolModel expects 1 spectrum input or 4 fitted parameters");
    }
  }

public:
  SuperCoolModel(double kappa_, double mu_sq, double lambda_, double mu0_sq_) {
    init(mu_sq, kappa_, lambda_, mu0_sq_);
  }

  explicit SuperCoolModel(const std::vector<double> &point) {
    init(point);
  }

  SuperCoolModel(std::string inputFileName) {
    std::ifstream inputFile(inputFileName);

    if (!inputFile) {
      std::cerr << "Cannot open the file: " << inputFileName << std::endl;
      std::cerr << "Absolute path: " << boost::filesystem::absolute(inputFileName) << std::endl;
      return;
    }

    std::string line;
    std::vector<double> data;

    std::cout.precision(std::numeric_limits<double>::max_digits10);

    int lineIndex = 0;

    int dataValues = 4;

    std::getline(inputFile, line);
    if (line.size() == 0) {
      std::cerr << "Parameter point line is empty!" << std::endl;
      return;
    }

    // Keep at most four parameter values if there is other data in the file.
    data = split(line, ' ', dataValues);

    inputFile.close();

    init(data);

    LOG(debug) << "Params: " << std::endl;
    LOG(debug) << mu_sq << " " << kappa << " " << lambda << " " << mu0_sq << std::endl;
  }

  // Based on https://stackoverflow.com/questions/236129/how-do-i-iterate-over-the-words-of-a-string
  template <typename DataType>
  void split(const std::string &inputString, char delimiter, DataType result, int keepCount) {
    std::istringstream inputStringStream(inputString);
    std::string substring;
    int i = 0;

    while (std::getline(inputStringStream, substring, delimiter) && i++ < keepCount) {
      *result++ = std::stod(substring);
    }
  }

  std::vector<double> split(const std::string &inputString, char delimiter, int keepCount) {
    std::vector<double> elements;

    split(inputString, delimiter, std::back_inserter(elements), keepCount);

    return elements;
  }

  std::vector<double> get_parameter_point() const {
    return {kappa, mu_sq, lambda, mu0_sq};
  }

  double get_raddof() const override { return 25.75; }
  double get_minimum_temperature() const override { return 0.0001; }

  double V0(Eigen::VectorXd phi) const override {
    return -0.5 * mu_sq * pow(phi[0], 2) + kappa * pow(phi[0], 3) / 3 + 0.25 * lambda * pow(phi[0], 4);
  }

  size_t get_n_scalars() const override {
    return 1;
  }

  // This can be used to forbid symmetric phases when there is a global symmetry, while allowing the origin even with numerical noise that can make the field at the origin slightly negative
  // bool forbidden(Eigen::VectorXd phi) const override { return phi[0] < -5.; }

  std::vector<double> get_scalar_masses_sq(Eigen::VectorXd phi, double xi) const override {
    const double higgsSq = 3. * lambda * pow(phi[0], 2) + 2. * kappa * phi[0] - mu0_sq;
    // LOG(debug) << "higgs mass: " << higgsSq << std::endl;
    return {higgsSq};
  }

  std::vector<double> get_scalar_debye_sq(Eigen::VectorXd phi, double xi, double T) const override {
    const double higgsSqZeroT = get_scalar_masses_sq(phi, xi)[0];
    const double T2 = T * T;
    const double T2forH = bUseBoltzmannSuppression
                              ? (T2 == 0. || std::abs(higgsSqZeroT / T2) >= MAX_BOLTZ_EXP
                                     ? 0.
                                     : T2 * std::exp(-std::abs(higgsSqZeroT / T2)))
                              : T2;
    const double higgsSq = higgsSqZeroT + T2forH * (lambda / 4. + g * g + (g * g + g1 * g1) / 16. + yt * yt / 4.);
    return {higgsSq};
  }
  std::vector<double> get_scalar_dofs() const override {
    return {1};
  }

  std::vector<double> get_fermion_masses_sq(Eigen::VectorXd phi) const override {
    const double hSq = phi[0] * phi[0] / vSq;

    // Mass values from PDG.
    const double topSq = 162.5 * 162.5 * hSq;
    const double upSq = 0.00216 * 0.00216 * hSq;
    const double downSq = 0.00467 * 0.00467 * hSq;
    const double strangeSq = 0.0934 * 0.0934 * hSq;
    const double charmSq = 1.27 * 1.27 * hSq;
    const double bottomSq = 4.18 * 4.18 * hSq;
    const double muonSq = 0.10566 * 0.10566 * hSq;
    const double tauonSq = 1.777 * 1.777 * hSq;

    return {topSq, upSq, downSq, strangeSq, charmSq, bottomSq, muonSq, tauonSq};
  }

  std::vector<double> get_fermion_dofs() const override {
    return {12., 12., 12., 12., 12., 12., 4., 4.};
  }

  std::vector<double> get_vector_masses_sq(Eigen::VectorXd phi) const override {
    const double MW2_T = pow(0.5 * g * phi[0], 2);
    const double MW2_L = MW2_T;
    const double MZ2_T = (pow(g, 2) + pow(g1, 2)) / 4. * pow(phi[0], 2);
    const double MZ2_L = MZ2_T;
    const double MPh2_L = 0.;

    // LOG(debug) << "bosons: " << MW2_T << " " << MW2_L << " " << MZ2_T << " " << MZ2_L << " " << MPh2_L << std::endl;

    return {MW2_T, MW2_L, MZ2_T, MZ2_L, MPh2_L};
  }

  std::vector<double> get_vector_debye_sq(Eigen::VectorXd phi, double T) const override {
    const std::vector<double> massesZeroT = get_vector_masses_sq(phi);

    const double h2 = phi[0] * phi[0];
    const double T2 = T * T;

    const double MW2_T = pow(0.5 * g * phi[0], 2);
    const double T2forW = bUseBoltzmannSuppression ? (T2 == 0. || massesZeroT[1] / T2 > MAX_BOLTZ_EXP ? 0. : T2 * exp(-massesZeroT[1] / T2)) : T2;
    const double MW2_L = MW2_T + 11. / 6. * g * g * T2forW;
    // const double T2forZ = T2 * (bUseBoltzmannSuppression && T2 > 0. ? exp(-massesZeroT[3]/T2) : 1.);
    const double T2forZ = bUseBoltzmannSuppression ? (T2 == 0. || massesZeroT[3] / T2 > MAX_BOLTZ_EXP ? 0. : T2 * exp(-massesZeroT[3] / T2)) : T2;
    const double a = (g * g + g1 * g1) * (3 * h2 + 22 * T2forZ);
    const double b = std::sqrt(9 * pow(g * g + g1 * g1, 2) * h2 * h2 + 44 * T2forZ * pow(g * g - g1 * g1, 2) * (3 * h2 + 11 * T2forZ));
    const double MZ2_T = (pow(g, 2) + pow(g1, 2)) / 4. * pow(phi[0], 2);
    const double MZ2_L = (a + b) / 24.;
    const double MPh2_L = (a - b) / 24. + (T == 0. ? 1e-10 : 0.);

    // LOG(debug) << "bosons (debye) (x=" << phi[0] << ", T=" << T << "): " << MW2_T << " " << MW2_L << " " <<
    //	MZ2_T << " " << MZ2_L << " " << MPh2_L << std::endl;

    return {MW2_T, MW2_L, MZ2_T, MZ2_L, MPh2_L};
  }

  std::vector<double> get_vector_dofs() const override {
    return {4., 2., 2., 1., 1.};
  }

private:
  /*double mu2() const
  {
          return  0.5 * (pow(mh, 2) + get_renormalization_scale() * kappa);
  }

  double lambda() const
  {
          return 0.5 / pow(get_renormalization_scale(), 2) * (pow(mh, 2) - get_renormalization_scale() * kappa);
  }*/

  PROPERTY(double, mh, 125.)
  PROPERTY(double, mu_sq, 0)
  PROPERTY(double, kappa, 0)
  PROPERTY(double, lambda, 0)
  PROPERTY(double, mu0_sq, 0)
  PROPERTY(double, vSq, 0)
  PROPERTY(double, yt, 0.9946)
  PROPERTY(double, g, 0.6535)
  PROPERTY(double, g1, 0.35)
  PROPERTY(bool, bUseBoltzmannSuppression, false)
  PROPERTY(double, MAX_BOLTZ_EXP, 12.);
};

} // namespace EffectivePotential

#endif
