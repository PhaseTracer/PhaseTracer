/**
  Shared fixtures for the unit tests.

  The pipeline fixtures build the 1D and 2D test models with the settings used throughout the tests (seed 1,
  path deformation with tight tolerances). A fixture holds references between its members, so construct it in
  place and never copy or move it.

  Catch re-runs a TEST_CASE once per SECTION, so a fixture constructed at the top of a TEST_CASE is rebuilt for
  every section.
*/

#ifndef PHASETRACER_UNIT_TESTS_FIXTURES_HPP_
#define PHASETRACER_UNIT_TESTS_FIXTURES_HPP_

#include <cmath>
#include <filesystem>
#include <fstream>
#include <functional>
#include <string>
#include <vector>

#include <Eigen/Core>

#include "models/1D_test_model.hpp"
#include "models/2D_test_model.hpp"
#include "phase_finder.hpp" // before action_calculator.hpp, which uses PhaseFinder without including it
#include "action_calculator.hpp"
#include "potential.hpp"
#include "scale.hpp"
#include "thermo_finder.hpp"
#include "transition_finder.hpp"

namespace fixtures {

/** Action settings used by all pipeline tests */
inline void configure_action_calculator(PhaseTracer::ActionCalculator &ac) {
  ac.set_action_calculator(PhaseTracer::ActionMethod::PathDeformation);
  ac.set_PD_xtol(1e-10);
  ac.set_PD_phitol(1e-10);
}

/** PhaseFinder with its phases found, seeded for reproducibility */
inline PhaseTracer::PhaseFinder found_phases(EffectivePotential::Potential &model) {
  PhaseTracer::PhaseFinder pf(model);
  pf.set_seed(1);
  pf.find_phases();
  return pf;
}

/**
  Model, phases, transitions and action calculator for a test model. The ActionCalculator copies the PhaseFinder,
  so it is constructed after the phases are found.
*/
template <typename Model>
struct Pipeline {
  Model model;
  PhaseTracer::PhaseFinder pf;
  PhaseTracer::TransitionFinder tf;
  PhaseTracer::ActionCalculator ac;

  Pipeline() : pf(found_phases(model)), tf(pf), ac(pf) {
    tf.find_transitions();
    configure_action_calculator(ac);
  }

  Pipeline(const Pipeline &) = delete;
  Pipeline &operator=(const Pipeline &) = delete;

  const PhaseTracer::Transition &transition() const { return tf.get_transitions().at(0); }

  /** ThermoFinder with the settings of the regression tests */
  PhaseTracer::ThermoFinder make_thermo() const {
    PhaseTracer::ThermoFinder tm(tf, ac);
    tm.set_eos_background_dof(100);
    return tm;
  }
};

using Pipeline1D = Pipeline<EffectivePotential::OneDimModel>;
using Pipeline2D = Pipeline<EffectivePotential::TwoDimModel>;

/** Radiation energy density per degree of freedom, pi^2 T^4 / 30 */
inline double radiation_energy(double g, double T) { return g * M_PI * M_PI / 30. * std::pow(T, 4); }

/** Radiation pressure, pi^2 T^4 / 90 per degree of freedom */
inline double radiation_pressure(double g, double T) { return g * M_PI * M_PI / 90. * std::pow(T, 4); }

/** Evenly spaced temperatures in [T_min, T_max], ascending as a Phase requires */
inline std::vector<double> temperature_grid(double T_min, double T_max, int n) {
  std::vector<double> T(n);
  for (int i = 0; i < n; ++i) {
    T[i] = T_min + (T_max - T_min) * i / (n - 1.);
  }
  return T;
}

/** A one-field phase with a constant field value and a given potential V(T) */
inline PhaseTracer::Phase make_phase(size_t key, const std::vector<double> &T, const std::function<double(double)> &V,
                                     double field = 0.) {
  PhaseTracer::Phase phase;
  phase.key = key;
  phase.T = T;
  for (const double t : T) {
    phase.X.push_back(Eigen::VectorXd::Constant(1, field));
    phase.dXdT.push_back(Eigen::VectorXd::Zero(1));
    phase.V.push_back(V(t));
  }
  phase.end_low = PhaseTracer::REACHED_T_STOP;
  phase.end_high = PhaseTracer::REACHED_T_STOP;
  return phase;
}

/**
  A transition between hand-made phases. The equation of state depends only on the phases' V(T), so this gives
  exact radiation and bag-model checks without a model. The false phase sits at field 0 and the true phase at
  field 1.
*/
inline PhaseTracer::Transition make_synthetic_transition(const std::vector<double> &T, const std::function<double(double)> &V_false,
                                                         const std::function<double(double)> &V_true, double TC) {
  PhaseTracer::Transition t(PhaseTracer::SUCCESS);
  t.TC = TC;
  t.false_phase = make_phase(0, T, V_false, 0.);
  t.true_phase = make_phase(1, T, V_true, 1.);
  t.false_vacuum = Eigen::VectorXd::Zero(1);
  t.true_vacuum = Eigen::VectorXd::Ones(1);
  t.gamma = 0.;
  t.changed = {true};
  t.delta_potential = 0.;
  t.key = 0;
  t.id = 0;
  return t;
}

/**
  The 1D test model in x plus a decoupled massive field y, V = V_1D(x, T) + M^2 y^2 / 2. The bounce lies along
  y = 0, so path deformation in 2D must reproduce the 1D shooting action.
*/
class DecoupledTwoField : public EffectivePotential::Potential {
public:
  explicit DecoupledTwoField(double M_ = 50.) : M(M_) {}

  double V(Eigen::VectorXd phi, double T) const override {
    return one_dim.V(phi.head(1), T) + 0.5 * M * M * phi[1] * phi[1];
  }
  size_t get_n_scalars() const override { return 2; }

  Eigen::VectorXd dV_dx(Eigen::VectorXd phi, double T) const override {
    Eigen::VectorXd d(2);
    d << one_dim.dV_dx(phi.head(1), T)[0], M * M * phi[1];
    return d;
  }

  Eigen::MatrixXd d2V_dx2(Eigen::VectorXd phi, double T) const override {
    Eigen::MatrixXd h = Eigen::MatrixXd::Zero(2, 2);
    h(0, 0) = one_dim.d2V_dx2(phi.head(1), T)(0, 0);
    h(1, 1) = M * M;
    return h;
  }

  Eigen::VectorXd d2V_dxdt(Eigen::VectorXd phi, double T) const override {
    Eigen::VectorXd d(2);
    d << one_dim.d2V_dxdt(phi.head(1), T)[0], 0.;
    return d;
  }

  const EffectivePotential::OneDimModel one_dim;

private:
  double M;
};

/**
  Analytic broken minimum of the 1D test model, the larger root of dV/dphi = 0:
  phi_b(T) = [-3 kappa + sqrt(9 kappa^2 - 32 lambda (c T^2 - m2))] / (8 lambda)
*/
inline double one_dim_broken_minimum(const EffectivePotential::OneDimModel &m, double T) {
  const double a = m.get_c() * T * T - m.get_m2();
  return (-3. * m.get_kappa() + std::sqrt(9. * m.get_kappa() * m.get_kappa() - 32. * m.get_lambda() * a)) / (8. * m.get_lambda());
}

/** Temperature at which the broken phase of the 1D model appears, where the discriminant above vanishes */
inline double one_dim_broken_phase_T_max(const EffectivePotential::OneDimModel &m) {
  return std::sqrt((9. * m.get_kappa() * m.get_kappa() / (32. * m.get_lambda()) + m.get_m2()) / m.get_c());
}

/** Temperature at which the symmetric phase of the 1D model ends, where its curvature vanishes */
inline double one_dim_symmetric_phase_T_min(const EffectivePotential::OneDimModel &m) {
  return std::sqrt(m.get_m2() / m.get_c());
}

/** A path in the system temporary directory for tests that write files */
inline std::string temp_path(const std::string &name) {
  return (std::filesystem::temp_directory_path() / ("phasetracer_unit_test_" + name)).string();
}

/** Number of lines in a file */
inline int count_lines(const std::string &path) {
  std::ifstream in(path);
  std::string line;
  int n = 0;
  while (std::getline(in, line)) {
    ++n;
  }
  return n;
}

/** Restores the global energy unit when it goes out of scope */
struct ScaleGuard {
  ~ScaleGuard() { PhaseTracer::scale = PhaseTracer::Scale::GEV; }
};

} // namespace fixtures

#endif // PHASETRACER_UNIT_TESTS_FIXTURES_HPP_
