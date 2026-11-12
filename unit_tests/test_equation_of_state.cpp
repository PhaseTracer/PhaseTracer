#include <algorithm>
#include <cmath>
#include <stdexcept>
#include <string>

#include "ap.h"
#include "catch/catch.hpp"
#include "fixtures.hpp"
#include "equation_of_state.hpp"
#include "logger.hpp"

namespace {

constexpr double g_background = 100.;
constexpr double T_low = 10.;
constexpr double T_high = 100.;

/** Temperatures in [T_low, T_high], including both ends and points between those of the synthetic phases */
std::vector<double> sample_temperatures() { return fixtures::temperature_grid(T_low, T_high, 37); }

/** A ThermoFinder for its pure getters (g_eff, alpha, ...), which do not use the ActionCalculator */
struct GetterHost {
  EffectivePotential::OneDimModel model;
  PhaseTracer::PhaseFinder pf{model};
  PhaseTracer::ActionCalculator ac{pf};
  PhaseTracer::ThermoFinder tm{ac};
};

} // namespace

TEST_CASE("Equation of state of pure radiation", "[EquationOfState]") {

  LOGGER(fatal);

  // Constant potential in both phases: only the background radiation contributes
  const auto t = fixtures::make_synthetic_transition(fixtures::temperature_grid(T_low, T_high, 91), [](double) { return 0.; },
                                                     [](double) { return 0.; }, T_high);
  PhaseTracer::EquationOfState eos(t);
  eos.set_background_dof(g_background);
  eos.set_energy_norm(0.);
  eos.calculate();
  REQUIRE(eos.is_calculated());

  SECTION("Pressure, energy, enthalpy and entropy") {
    for (const double T : sample_temperatures()) {
      INFO("T = " << T);
      const double p = fixtures::radiation_pressure(g_background, T);
      CHECK(eos.get_pressure_plus(T) == Approx(p).epsilon(1e-12));
      CHECK(eos.get_pressure_minus(T) == Approx(p).epsilon(1e-12));
      CHECK(eos.get_energy_plus(T) == Approx(3. * p).epsilon(1e-12));
      CHECK(eos.get_enthalpy_plus(T) == Approx(4. * p).epsilon(1e-12));
      CHECK(eos.get_entropy_plus(T) == Approx(4. * p / T).epsilon(1e-12));
    }
  }

  SECTION("Pair getters return (false, true)") {
    const double T = 50.;
    CHECK(eos.get_pressure(T).first == eos.get_pressure_plus(T));
    CHECK(eos.get_pressure(T).second == eos.get_pressure_minus(T));
    CHECK(eos.get_energy(T).first == eos.get_energy_plus(T));
    CHECK(eos.get_energy(T).second == eos.get_energy_minus(T));
    CHECK(eos.get_enthalpy(T).first == eos.get_enthalpy_plus(T));
    CHECK(eos.get_entropy(T).second == eos.get_entropy_minus(T));
    CHECK(eos.get_energy_derivs(T).first == eos.get_energy_derivs_plus(T));
    CHECK(eos.get_pressure_derivs(T).second == eos.get_pressure_derivs_minus(T));
    CHECK(eos.get_sound_speed(T).first == eos.get_sound_speed_plus(T));
    CHECK(eos.get_sound_speed(T).second == eos.get_sound_speed_minus(T));
  }

  SECTION("Sound speed is 1/sqrt(3)") {
    for (const double T : sample_temperatures()) {
      CHECK(eos.get_sound_speed_plus(T) == Approx(1. / std::sqrt(3.)).epsilon(1e-12));
      CHECK(eos.get_sound_speed_minus(T) == Approx(1. / std::sqrt(3.)).epsilon(1e-12));
    }
  }

  SECTION("Effective degrees of freedom and enthalpy ratio") {
    GetterHost host;
    for (const double T : sample_temperatures()) {
      CHECK(host.tm.get_g_eff(T, eos) == Approx(g_background).epsilon(1e-12));
      CHECK(host.tm.get_h_eff(T, eos) == Approx(g_background).epsilon(1e-12));
      CHECK(host.tm.get_we(T, eos) == Approx(4. / 3.).epsilon(1e-12));
    }
  }

  SECTION("Potential splines") {
    const auto V = eos.eval_false_potential(50.);
    CHECK(V[0] == 0.);
    CHECK(V[1] == 0.);
    CHECK(V[2] == 0.);
  }

  SECTION("The background contributes exactly g pi^2 T^4 / 90 to the pressure") {
    PhaseTracer::EquationOfState no_background(t);
    no_background.set_energy_norm(0.);
    no_background.calculate();
    for (const double T : sample_temperatures()) {
      CHECK(eos.get_pressure_plus(T) - no_background.get_pressure_plus(T) ==
            Approx(fixtures::radiation_pressure(g_background, T)).epsilon(1e-10));
    }
  }

  SECTION("The energy normalisation shifts p by +c and e by -c") {
    const double c = 1234.5;
    PhaseTracer::EquationOfState shifted(t);
    shifted.set_background_dof(g_background);
    shifted.set_energy_norm(c);
    shifted.calculate();
    for (const double T : {20., 50., 80.}) {
      CHECK(shifted.get_pressure_plus(T) - eos.get_pressure_plus(T) == Approx(c).epsilon(1e-8));
      CHECK(shifted.get_energy_minus(T) - eos.get_energy_minus(T) == Approx(-c).epsilon(1e-8));
      CHECK(shifted.get_enthalpy_plus(T) == Approx(eos.get_enthalpy_plus(T)).epsilon(1e-12));
    }
  }
}

TEST_CASE("Equation of state of the bag model", "[EquationOfState]") {

  LOGGER(fatal);

  const double epsilon = 1e6;
  const auto T = fixtures::temperature_grid(T_low, T_high, 91);

  SECTION("Vacuum energy with equal degrees of freedom") {
    const auto t = fixtures::make_synthetic_transition(T, [&](double) { return epsilon; }, [](double) { return 0.; }, T_high);
    PhaseTracer::EquationOfState eos(t);
    eos.set_background_dof(g_background);
    eos.calculate();
    GetterHost host;

    for (const double Tn : sample_temperatures()) {
      INFO("T = " << Tn);
      // theta = (e - 3p)/4 differs by the vacuum energy, whatever the normalisation
      const auto theta = eos.get_theta(Tn);
      CHECK(theta.first - theta.second == Approx(epsilon).epsilon(1e-10));
      // alpha = 4 dtheta / (3 w+) = 30 epsilon / (pi^2 g T^4)
      const double alpha = 30. * epsilon / (M_PI * M_PI * g_background * std::pow(Tn, 4));
      CHECK(host.tm.get_alpha(Tn, eos, false) == Approx(alpha).epsilon(1e-10));
    }
    // With cs^2 = 1/3 in the true phase the mu-nu prescription reduces to the bag one
    for (const double Tn : {20., 50., 80.}) {
      CHECK(host.tm.get_alpha(Tn, eos, true) == Approx(host.tm.get_alpha(Tn, eos, false)).epsilon(1e-3));
    }
  }

  SECTION("Default normalisation is the true-phase potential at its lowest temperature") {
    const auto t = fixtures::make_synthetic_transition(T, [&](double) { return epsilon; }, [](double) { return -500.; }, T_high);
    PhaseTracer::EquationOfState eos(t);
    eos.set_background_dof(g_background);
    eos.calculate();
    // Normalised so that p- = background pressure exactly
    for (const double Tn : sample_temperatures()) {
      CHECK(eos.get_pressure_minus(Tn) == Approx(fixtures::radiation_pressure(g_background, Tn)).epsilon(1e-10));
    }
  }

  SECTION("Extra degrees of freedom in the true phase") {
    // V_true = -dg pi^2 T^4 / 90 is the free energy of dg extra massless degrees of freedom
    const double dg = 20.;
    const auto t = fixtures::make_synthetic_transition(
        T, [&](double) { return epsilon; }, [&](double Tv) { return -fixtures::radiation_pressure(dg, Tv); }, T_high);
    PhaseTracer::EquationOfState eos(t);
    eos.set_background_dof(g_background);
    eos.set_energy_norm(0.);
    eos.calculate();
    GetterHost host;
    for (const double Tn : {20., 50., 80.}) {
      // T dV/dT comes from a cubic spline through the 91 points of the phase, so agreement is to spline accuracy
      // (measured ~4e-6 at T = 20)
      CHECK(host.tm.get_g_eff(Tn, eos) == Approx(g_background + dg).epsilon(1e-5));
      CHECK(host.tm.get_h_eff(Tn, eos) == Approx(g_background + dg).epsilon(1e-5));
    }
  }
}

TEST_CASE("Thermodynamic identities for the one-dimensional model", "[EquationOfState][1DTestModel]") {

  LOGGER(fatal);

  fixtures::Pipeline1D p;
  const auto &t = p.transition();
  PhaseTracer::EquationOfState eos(t);
  eos.set_background_dof(g_background);
  eos.calculate();

  // Temperatures where both phases exist, below TC
  const auto temperatures = fixtures::temperature_grid(std::max(t.false_phase.T.front(), t.true_phase.T.front()), t.TC, 29);

  SECTION("w = e + p = T s in both phases") {
    for (const double T : temperatures) {
      INFO("T = " << T);
      const double w_plus = eos.get_enthalpy_plus(T);
      CHECK(eos.get_energy_plus(T) + eos.get_pressure_plus(T) == Approx(w_plus).epsilon(1e-10));
      CHECK(T * eos.get_entropy_plus(T) == Approx(w_plus).epsilon(1e-10));
      const double w_minus = eos.get_enthalpy_minus(T);
      CHECK(eos.get_energy_minus(T) + eos.get_pressure_minus(T) == Approx(w_minus).epsilon(1e-10));
      CHECK(T * eos.get_entropy_minus(T) == Approx(w_minus).epsilon(1e-10));
    }
  }

  SECTION("s = dp/dT and de/dT = T ds/dT in the true phase") {
    for (const double T : temperatures) {
      INFO("T = " << T);
      const auto dp = eos.get_pressure_derivs_minus(T);
      const auto de = eos.get_energy_derivs_minus(T);
      CHECK(dp[1] == Approx(eos.get_entropy_minus(T)).epsilon(1e-12));
      CHECK(de[1] == Approx(T * dp[2]).epsilon(1e-10));
    }
  }

  SECTION("de/dT matches the analytic broken minimum") {
    // V(T) = V(phi_b(T), T), so dV/dT = 2 c T phi^2 and d2V/dT2 = 2 c phi^2 + 4 c T phi dphi/dT with
    // dphi/dT = -4 c T / (3 kappa + 8 lambda phi). The phase has only ~20 points, so agreement is to the accuracy of
    // a cubic spline through them (measured < 6e-5 below TC)
    const auto &m = p.model;
    const double a = g_background * M_PI * M_PI / 90.;
    for (const double T : temperatures) {
      INFO("T = " << T);
      const double phi = fixtures::one_dim_broken_minimum(m, T);
      const double dphi = -4. * m.get_c() * T / (3. * m.get_kappa() + 8. * m.get_lambda() * phi);
      const double ddV = 2. * m.get_c() * phi * phi + 4. * m.get_c() * T * phi * dphi;
      CHECK(eos.get_energy_derivs_minus(T)[1] == Approx(12. * a * T * T * T - T * ddV).epsilon(2e-4));
    }
  }

  SECTION("Bounds of the equation of state come from the transition") {
    CHECK(eos.get_t_max() == t.TC);
    CHECK(eos.get_t_min() == (t.has_window() ? t.T_window_low : t.false_phase.T.front()));
    CHECK(eos.get_t_min_false() == t.false_phase.T.front());
    CHECK(eos.get_t_max_true() == t.true_phase.T.back());
  }
}

TEST_CASE("EquationOfState input validation", "[EquationOfState]") {

  LOGGER(fatal);

  const auto T = fixtures::temperature_grid(T_low, T_high, 11);
  const auto t = fixtures::make_synthetic_transition(T, [](double) { return 1.; }, [](double) { return 0.; }, T_high);

  SECTION("Getters before calculate() throw") {
    PhaseTracer::EquationOfState eos(t);
    CHECK_THROWS_AS(eos.get_pressure_plus(50.), std::logic_error);
    CHECK_THROWS_AS(eos.get_energy(50.), std::logic_error);
    CHECK_THROWS_AS(eos.write(fixtures::temp_path("eos_uncalculated.csv")), std::logic_error);
  }

  SECTION("Temperatures outside a phase throw") {
    PhaseTracer::EquationOfState eos(t);
    eos.calculate();
    CHECK_THROWS_AS(eos.get_pressure_plus(T_high + 1.), std::out_of_range);
    CHECK_THROWS_AS(eos.get_pressure_minus(T_low - 1.), std::out_of_range);
    CHECK_THROWS_AS(eos.get_energy(T_low - 1.), std::out_of_range);
    CHECK_NOTHROW(eos.get_energy(T_low));
    CHECK_NOTHROW(eos.get_energy(T_high));
  }

  SECTION("Too few output temperatures throw") {
    for (const int n : {-1, 0, 1}) {
      PhaseTracer::EquationOfState eos(t);
      eos.set_n_temp(n);
      CHECK_THROWS_AS(eos.calculate(), std::invalid_argument);
      CHECK_FALSE(eos.is_calculated());
    }
  }

  SECTION("A phase with a single point cannot be splined") {
    auto bad = t;
    bad.true_phase = fixtures::make_phase(1, {50.}, [](double) { return 0.; }, 1.);
    PhaseTracer::EquationOfState eos(bad);
    CHECK_THROWS_AS(eos.calculate(), alglib::ap_error);
  }

  SECTION("write produces a header and about n_temp rows") {
    PhaseTracer::EquationOfState eos(t);
    eos.set_n_temp(20);
    eos.calculate();
    const auto path = fixtures::temp_path("eos.csv");
    eos.write(path);
    const int lines = fixtures::count_lines(path);
    CHECK(lines >= 20);
    CHECK(lines <= 21);
  }
}

TEST_CASE("Equation of state derivatives in pure radiation", "[EquationOfState]") {

  // Regression: the derivatives once came from monotone splines with zero slope at the phase ends and nodes spread
  // over the whole phase, so they were wrong at the ends and coarse for phases reaching high temperature

  LOGGER(fatal);

  // A phase from 30 to 1000 GeV, like the symmetric phase of a model traced to T_high = 1000
  const auto t = fixtures::make_synthetic_transition(fixtures::temperature_grid(30., 1000., 200), [](double) { return 0.; },
                                                     [](double) { return 0.; }, 1000.);
  PhaseTracer::EquationOfState eos(t);
  eos.set_background_dof(g_background);
  eos.set_energy_norm(0.);
  eos.calculate();

  for (const double T : {30., 31., 57.3, 515., 1000.}) {
    INFO("T = " << T);
    const double exact = 4. * fixtures::radiation_energy(g_background, T) / T;
    CHECK(eos.get_energy_derivs_plus(T)[1] == Approx(exact).epsilon(1e-12));
    CHECK(eos.get_pressure_derivs_plus(T)[1] == Approx(exact / 3.).epsilon(1e-12));
    CHECK(eos.get_sound_speed_plus(T) == Approx(1. / std::sqrt(3.)).epsilon(1e-12));
  }
}

TEST_CASE("Equation of state derivatives for a quadratic potential", "[EquationOfState]") {

  LOGGER(fatal);

  // V(T) = b T^2 in both phases. A parabolically terminated cubic spline reproduces a quadratic exactly, so every
  // quantity, including at the phase ends, follows in closed form with dV/dT = 2 b T and d2V/dT2 = 2 b.
  const double b = 50.;
  const auto t = fixtures::make_synthetic_transition(fixtures::temperature_grid(T_low, T_high, 19), [&](double T) { return b * T * T; },
                                                     [&](double T) { return b * T * T; }, T_high);
  PhaseTracer::EquationOfState eos(t);
  eos.set_background_dof(g_background);
  eos.set_energy_norm(0.);
  eos.calculate();
  const double a = g_background * M_PI * M_PI / 90.;

  for (const double T : sample_temperatures()) {
    INFO("T = " << T);
    const double dp = 4. * a * T * T * T - 2. * b * T;
    const double de = 12. * a * T * T * T - 2. * b * T;
    for (const auto &d : {eos.get_pressure_derivs_plus(T), eos.get_pressure_derivs_minus(T)}) {
      CHECK(d[0] == Approx(a * std::pow(T, 4) - b * T * T).epsilon(1e-10));
      CHECK(d[1] == Approx(dp).epsilon(1e-10));
      CHECK(d[2] == Approx(12. * a * T * T - 2. * b).epsilon(1e-10));
    }
    for (const auto &d : {eos.get_energy_derivs_plus(T), eos.get_energy_derivs_minus(T)}) {
      CHECK(d[0] == Approx(3. * a * std::pow(T, 4) - b * T * T).epsilon(1e-10));
      CHECK(d[1] == Approx(de).epsilon(1e-10));
      CHECK(d[2] == Approx(36. * a * T * T - 2. * b).epsilon(1e-8));
    }
    CHECK(eos.get_sound_speed_plus(T) == Approx(std::sqrt(dp / de)).epsilon(1e-10));
    CHECK(eos.get_sound_speed_minus(T) == Approx(std::sqrt(dp / de)).epsilon(1e-10));
    CHECK(eos.get_sound_speed_plus(T) < 1. / std::sqrt(3.));
  }
}
