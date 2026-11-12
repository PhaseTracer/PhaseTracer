#include <cmath>
#include <limits>
#include <stdexcept>
#include <vector>

#include "catch/catch.hpp"
#include "fixtures.hpp"
#include "logger.hpp"
#include "path_deformation.hpp"
#include "shooting.hpp"

namespace {

Eigen::VectorXd vec(std::initializer_list<double> values) {
  Eigen::VectorXd v(values.size());
  int i = 0;
  for (const double x : values) {
    v[i++] = x;
  }
  return v;
}

/** Vacua of the 1D test model at T, as (true, false) */
std::pair<Eigen::VectorXd, Eigen::VectorXd> one_dim_vacua(const EffectivePotential::OneDimModel &m, double T) {
  return {vec({fixtures::one_dim_broken_minimum(m, T)}), vec({0.})};
}

/** The CosmoTransitions thin-walled 1D shooting example, V = phi^4/4 - 0.49 phi^3 + 0.235 phi^2 */
class ThinWallQuartic : public PhaseTracer::PotentialForShooting {
public:
  double V(double phi) const override { return 0.25 * std::pow(phi, 4) - 0.49 * std::pow(phi, 3) + 0.235 * phi * phi; }
  double dV(double phi) const override { return std::pow(phi, 3) - 1.47 * phi * phi + 0.47 * phi; }
  double d2V(double phi) const override { return 3. * phi * phi - 2.94 * phi + 0.47; }
};

/** A quartic with no barrier between 0 and 1 */
class NoBarrier : public PhaseTracer::PotentialForShooting {
public:
  double V(double phi) const override { return -phi * phi; }
  double dV(double phi) const override { return -2. * phi; }
  double d2V(double phi) const override { return -2.; }
};

} // namespace

TEST_CASE("reanchored_path", "[ActionCalculator]") {

  LOGGER(fatal);

  EffectivePotential::TwoDimModel model;
  PhaseTracer::PhaseFinder pf(model);
  PhaseTracer::ActionCalculator ac(pf);

  const auto tv = vec({0., 0.});
  const auto fv = vec({10., 0.});

  SECTION("Endpoints are pinned to the vacua and the shift is linear along the path") {
    const std::vector<Eigen::VectorXd> guess = {vec({0.5, 0.}), vec({5., 1.}), vec({9.5, 0.})};
    const auto path = ac.reanchored_path(guess, tv, fv);
    REQUIRE(path.size() == 3);
    CHECK(path.front() == tv);
    CHECK(path.back() == fv);
    // Midpoint is shifted by the average of the endpoint shifts, (-0.5 + 0.5) / 2 = 0
    CHECK(path[1][0] == Approx(5.));
    CHECK(path[1][1] == Approx(1.));
  }

  SECTION("Unusable guesses give an empty path") {
    CHECK(ac.reanchored_path({vec({0., 0.})}, tv, fv).empty());
    CHECK(ac.reanchored_path({vec({0.}), vec({10.})}, tv, fv).empty());
    CHECK(ac.reanchored_path({vec({0., std::numeric_limits<double>::quiet_NaN()}), fv}, tv, fv).empty());
    CHECK(ac.reanchored_path({tv, fv}, tv, tv).empty());
    // An endpoint has drifted by more than half the separation of the vacua
    CHECK(ac.reanchored_path({vec({6., 0.}), fv}, tv, fv).empty());
    CHECK_FALSE(ac.reanchored_path({vec({4., 0.}), fv}, tv, fv).empty());
  }
}

TEST_CASE("Shooting in one dimension", "[ActionCalculator]") {

  LOGGER(fatal);

  SECTION("Reusing a Shooting object gives the same action") {
    ThinWallQuartic p;
    PhaseTracer::Shooting s(p, 2);
    const double first = s.calAction(s.findProfile(0., 1.));
    const double second = s.calAction(s.findProfile(0., 1.));
    CHECK(first > 0.);
    CHECK(second == Approx(first).epsilon(1e-12));
    CHECK(s.get_rmin() == 1e-4);
    CHECK(s.get_rmax() == 1e4);
  }

  SECTION("The profile runs from near the true vacuum to the false vacuum") {
    ThinWallQuartic p;
    PhaseTracer::Shooting s(p, 2);
    const auto profile = s.findProfile(0., 1.);
    REQUIRE(profile.R.size() > 2);
    CHECK(profile.R[0] >= 0.);
    for (int i = 1; i < profile.R.size(); ++i) {
      CHECK(profile.R[i] > profile.R[i - 1]);
    }
    CHECK(profile.Phi[profile.Phi.size() - 1] == Approx(0.).margin(1e-3));
    CHECK(profile.Phi[0] > 0.5);
  }

  SECTION("A potential without a barrier throws") {
    NoBarrier p;
    PhaseTracer::Shooting s(p, 2);
    CHECK_THROWS_AS(s.findProfile(0., 1.), std::runtime_error);
  }

  SECTION("CubicInterpFunction meets its boundary values") {
    const PhaseTracer::CubicInterpFunction f(1., 2., 3., 4., 0.5);
    CHECK(f(0.) == Approx(0.5));
    CHECK(f(1.) == Approx(2.5));
    const double h = 1e-6;
    CHECK((f(h) - f(0.)) / h == Approx(2.).epsilon(1e-4));
    CHECK((f(1.) - f(1. - h)) / h == Approx(4.).epsilon(1e-4));
  }

  SECTION("Cumulative trapezoidal integration") {
    CHECK(PhaseTracer::cumulative_trapezoidal_integration(std::vector<double>{}).empty());
    CHECK(PhaseTracer::cumulative_trapezoidal_integration(std::vector<double>{1.}).empty());
    const auto r = PhaseTracer::cumulative_trapezoidal_integration(std::vector<double>{0., 2., 4.});
    REQUIRE(r.size() == 2);
    CHECK(r[0] == 1.);
    CHECK(r[1] == 4.);
  }
}

TEST_CASE("Bounce action of the one-dimensional model", "[ActionCalculator][1DTestModel]") {

  LOGGER(fatal);

  fixtures::Pipeline1D p;
  const auto &m = p.model;
  const double TC = m.get_TC_from_expression();

  SECTION("Action is finite, positive and grows towards the critical temperature") {
    double previous = 0.;
    for (const double T : {35., 40., 45., 50., 55., 58.}) {
      const auto [tv, fv] = one_dim_vacua(m, T);
      const double S = p.ac.get_action(tv, fv, T);
      INFO("T = " << T);
      CHECK(std::isfinite(S));
      CHECK(S > previous);
      previous = S;
    }
  }

  SECTION("Thin-wall limit near the critical temperature") {
    // At TC the potential is lambda phi^2 (phi - v)^2 with v = 50, so the wall tension is sqrt(2 lambda) v^3 / 6,
    // and S3 -> 16 pi sigma^3 / (3 dV^2). The relative correction is linear in TC - T (measured ~0.43 (TC - T)).
    const double sigma = std::sqrt(2. * m.get_lambda()) * std::pow(50., 3) / 6.;
    double previous_error = std::numeric_limits<double>::infinity();
    for (const double delta : {0.2, 0.1, 0.05}) {
      const double T = TC - delta;
      const auto [tv, fv] = one_dim_vacua(m, T);
      const double S = p.ac.get_action(tv, fv, T);
      const double dV = m.V(fv, T) - m.V(tv, T);
      const double thin_wall = 16. * M_PI * std::pow(sigma, 3) / (3. * dV * dV);
      const double error = std::abs(S / thin_wall - 1.);
      INFO("TC - T = " << delta << ", S3 / thin wall = " << S / thin_wall);
      CHECK(error < 0.6 * delta);
      CHECK(error < previous_error);
      previous_error = error;
    }
  }

  SECTION("Action does not depend on the order of the vacua") {
    const double T = 50.;
    const auto [tv, fv] = one_dim_vacua(m, T);
    CHECK(p.ac.get_action(fv, tv, T) == p.ac.get_action(tv, fv, T));
  }

  SECTION("Action from phases equals the action from their vacua") {
    const auto &t = p.transition();
    const double T = 50.;
    const auto vacua = p.ac.get_vacua_at_T(t.true_phase, t.false_phase, T, 0);
    REQUIRE(vacua.size() == 2);
    // get_vacua_at_T returns (false, true)
    CHECK(vacua[0][0] == Approx(0.).margin(1e-3));
    CHECK(vacua[1][0] == Approx(fixtures::one_dim_broken_minimum(m, T)).epsilon(1e-3));
    CHECK(p.ac.get_action(t.true_phase, t.false_phase, T) == p.ac.get_action(vacua[1], vacua[0], T));
    CHECK(p.ac.get_action(t.true_phase, t.false_phase, T) == p.ac.get_action_full(t.true_phase, t.false_phase, T).action);
  }

  SECTION("The full result carries the bubble profile") {
    const auto [tv, fv] = one_dim_vacua(m, 50.);
    const auto result = p.ac.get_action_full(tv, fv, 50.);
    CHECK(result.bubble_profile.R.size() > 2);
    CHECK(result.bubble_profile.Phi.size() == result.bubble_profile.R.size());
  }

  SECTION("A symmetric partner that does not exist throws") {
    const auto &t = p.transition();
    CHECK_THROWS_AS(p.ac.get_vacua_at_T(t.true_phase, t.false_phase, 50., 1), std::out_of_range);
  }
}

TEST_CASE("Path deformation reproduces shooting for a decoupled field", "[ActionCalculator][1DTestModel]") {

  LOGGER(fatal);

  // V(x, y) = V_1D(x) + M^2 y^2 / 2: the bounce runs along y = 0, so the 2D path deformation action must equal the
  // 1D shooting action (measured to agree to ~3e-8)
  fixtures::DecoupledTwoField model_2d;
  PhaseTracer::PhaseFinder pf_2d(model_2d);
  PhaseTracer::ActionCalculator ac_2d(pf_2d);
  fixtures::configure_action_calculator(ac_2d);

  EffectivePotential::OneDimModel model_1d;
  PhaseTracer::PhaseFinder pf_1d(model_1d);
  PhaseTracer::ActionCalculator ac_1d(pf_1d);
  fixtures::configure_action_calculator(ac_1d);

  for (const double T : {45., 55.}) {
    INFO("T = " << T);
    const double phi_b = fixtures::one_dim_broken_minimum(model_1d, T);
    const auto result = ac_2d.get_action_full(vec({phi_b, 0.}), vec({0., 0.}), T);
    const double S_1d = ac_1d.get_action(vec({phi_b}), vec({0.}), T);
    CHECK(result.action == Approx(S_1d).epsilon(1e-6));
    REQUIRE_FALSE(result.tunneling_path.empty());
    for (const auto &x : result.tunneling_path) {
      CHECK(x[1] == Approx(0.).margin(1e-8));
    }
  }
}

TEST_CASE("Bounce action of the two-dimensional model", "[ActionCalculator][2DTestModel]") {

  LOGGER(fatal);

  fixtures::Pipeline2D p;
  const auto &t = p.transition();
  const double T = 100.;

  SECTION("Regression value") {
    CHECK(p.ac.get_action(t.true_phase, t.false_phase, T) == Approx(102435.5378).epsilon(1e-3));
  }

  SECTION("Action does not depend on the order of the vacua") {
    // Path deformation results depend on the call history at the ~1e-6 level (minimiser state carried between
    // calls), so the comparison uses a tolerance well inside the path deformation convergence criterion
    const auto vacua = p.ac.get_vacua_at_T(t.true_phase, t.false_phase, T, 0);
    CHECK(p.ac.get_action(vacua[0], vacua[1], T) == Approx(p.ac.get_action(vacua[1], vacua[0], T)).epsilon(1e-5));
  }

  SECTION("Both symmetric partners of the true vacuum are valid targets") {
    // The model is symmetric under phi -> -phi, so the true vacuum has two partners. With the false vacuum fixed
    // they are different transitions with different actions.
    const auto vacua = p.ac.get_vacua_at_T(t.true_phase, t.false_phase, T, 1);
    const auto vacua_0 = p.ac.get_vacua_at_T(t.true_phase, t.false_phase, T, 0);
    CHECK(vacua[1] == -vacua_0[1]);
    const double S1 = p.ac.get_action(t.true_phase, t.false_phase, T, 1);
    CHECK(std::isfinite(S1));
    CHECK(S1 > 0.);
    CHECK_THROWS_AS(p.ac.get_vacua_at_T(t.true_phase, t.false_phase, T, 2), std::out_of_range);
  }
}

TEST_CASE("ActionCalculator method selection", "[ActionCalculator][1DTestModel]") {

  LOGGER(fatal);

  EffectivePotential::OneDimModel model;
  PhaseTracer::PhaseFinder pf(model);
  PhaseTracer::ActionCalculator ac(pf);

  SECTION("Path deformation is the default") {
    CHECK(ac.get_action_calculator() == PhaseTracer::ActionMethod::PathDeformation);
  }

  SECTION("No method gives NaN") {
    ac.set_action_calculator(PhaseTracer::ActionMethod::None);
    const auto [tv, fv] = one_dim_vacua(model, 50.);
    CHECK(std::isnan(ac.get_action(tv, fv, 50.)));
  }

#ifndef BUILD_WITH_BP
  SECTION("BubbleProfiler is rejected when not built, and the method is unchanged") {
    CHECK_THROWS_AS(ac.set_action_calculator(PhaseTracer::ActionMethod::BubbleProfiler), std::runtime_error);
    CHECK(ac.get_action_calculator() == PhaseTracer::ActionMethod::PathDeformation);
    CHECK_THROWS_AS(ac.set_action_calculator(PhaseTracer::ActionMethod::All), std::runtime_error);
    CHECK(ac.get_action_calculator() == PhaseTracer::ActionMethod::PathDeformation);
  }
#endif
}
