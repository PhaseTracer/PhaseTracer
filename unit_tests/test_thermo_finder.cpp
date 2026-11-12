#include <algorithm>
#include <cmath>
#include <memory>
#include <set>
#include <stdexcept>
#include <tuple>

#include "catch/catch.hpp"
#include "models/1D_test_model.hpp"
#include "models/2D_test_model.hpp"
#include "models/Z2_scalar_singlet_model.hpp"
#include "phase_finder.hpp"
#include "transition_finder.hpp"
#include "action_calculator.hpp"
#include "thermo_finder.hpp"
#include "detector.hpp"
#include "gravwave_calculator.hpp"
#include "scale.hpp"
#include "logger.hpp"
#include "fixtures.hpp"

#include <sstream>
#include <string>

TEST_CASE("Compute thermal parameters for a one-dimensional model", "[ThermoFinder][1DTestModel]") {

  LOGGER(fatal);

  // Construct our model
  EffectivePotential::OneDimModel model;

  // Make PhaseFinder object and find the transitions
  PhaseTracer::PhaseFinder pf(model);
  pf.set_seed(1);
  pf.find_phases();

  PhaseTracer::TransitionFinder tf(pf);
  tf.find_transitions();

  PhaseTracer::ActionCalculator ac(pf);
  ac.set_action_calculator(PhaseTracer::ActionMethod::PathDeformation);
  ac.set_PD_xtol(1e-10);
  ac.set_PD_phitol(1e-10);

  PhaseTracer::ThermoFinder tm(tf, ac);
  tm.set_eos_background_dof(100);
  tm.find_thermal_parameters();

  auto &tps = tm.get_thermal_parameters();
  REQUIRE(tps.size() == 1);
  auto onset = tps[0].onset;
  auto perc = tps[0].percolation;
  auto nuc = tps[0].nucleation;
  auto comp = tps[0].completion;

  const double rel_tol = 1.e-3;

  SECTION("Check onset milestone") {
    REQUIRE(onset.status == PhaseTracer::MilestoneStatus::YES);
    REQUIRE(onset.temperature == Approx(57.338604).epsilon(rel_tol));
    REQUIRE(onset.reheating_temperature == Approx(57.416855).epsilon(rel_tol));
  }

  SECTION("Check nucleation milestone") {
    REQUIRE(nuc.status == PhaseTracer::MilestoneStatus::YES);
    REQUIRE(nuc.temperature == Approx(57.436996).epsilon(rel_tol));
    REQUIRE(nuc.reheating_temperature == Approx(57.514476).epsilon(rel_tol));
  }

  SECTION("Check percolation milestone") {
    REQUIRE(perc.status == PhaseTracer::MilestoneStatus::YES);
    REQUIRE(perc.temperature == Approx(57.235047).epsilon(rel_tol));
    REQUIRE(perc.reheating_temperature == Approx(57.314107).epsilon(rel_tol));
  }

  SECTION("Check completion milestone") {
    REQUIRE(comp.status == PhaseTracer::MilestoneStatus::YES);
    REQUIRE(comp.temperature == Approx(57.200784).epsilon(rel_tol));
    REQUIRE(comp.reheating_temperature == Approx(57.280084).epsilon(rel_tol));
  }

  SECTION("Check percolation thermal parameters") {
    REQUIRE(perc.vw == Approx(0.606891).epsilon(rel_tol));
    REQUIRE(perc.cs_plus == Approx(0.577350).epsilon(rel_tol));
    REQUIRE(perc.cs_minus == Approx(0.575120).epsilon(rel_tol));

    REQUIRE(perc.alpha == Approx(0.001519).epsilon(rel_tol));
    REQUIRE(perc.alpha_munu == Approx(0.001520).epsilon(rel_tol));
    REQUIRE(perc.alpha_bar == Approx(0.003436).epsilon(rel_tol));

    REQUIRE(perc.g_eff == Approx(99.918539).epsilon(rel_tol));
    REQUIRE(perc.h_eff == Approx(99.599224).epsilon(rel_tol));

    REQUIRE(perc.betaH == Approx(5756.9795).epsilon(rel_tol));
    REQUIRE(perc.betaH_eff == Approx(6558.4629).epsilon(rel_tol));
    REQUIRE(perc.beta1H == Approx(5756.9795).epsilon(rel_tol));
    REQUIRE(perc.beta2H == Approx(688.07173).epsilon(1e-1)); // subject to errors in spline interpolation and derivs

    REQUIRE(perc.Rs == Approx(0.000410).epsilon(rel_tol));

    REQUIRE(perc.H == Approx(4.464967e-15).epsilon(rel_tol));
  }
}

TEST_CASE("Compute thermal parameters for a two-dimensional model", "[ThermoFinder][2DTestModel]") {

  LOGGER(fatal);

  EffectivePotential::TwoDimModel model;

  PhaseTracer::PhaseFinder pf(model);
  pf.set_seed(1);
  pf.find_phases();

  PhaseTracer::TransitionFinder tf(pf);
  tf.find_transitions();

  PhaseTracer::ActionCalculator ac(pf);
  ac.set_action_calculator(PhaseTracer::ActionMethod::PathDeformation);
  ac.set_PD_xtol(1e-10);
  ac.set_PD_phitol(1e-10);

  PhaseTracer::ThermoFinder tm(tf, ac);
  tm.set_eos_background_dof(100);
  tm.find_thermal_parameters();

  auto &tps = tm.get_thermal_parameters();
  REQUIRE(tps.size() == 1);
  auto onset = tps[0].onset;
  auto perc = tps[0].percolation;
  auto nuc = tps[0].nucleation;
  auto comp = tps[0].completion;

  const double rel_tol = 1.e-3;

  SECTION("Check onset milestone") {
    REQUIRE(onset.status == PhaseTracer::MilestoneStatus::YES);
    REQUIRE(onset.temperature == Approx(84.066968).epsilon(rel_tol));
    REQUIRE(onset.reheating_temperature == Approx(87.739169).epsilon(rel_tol));
  }

  SECTION("Check nucleation milestone") {
    REQUIRE(nuc.status == PhaseTracer::MilestoneStatus::YES);
    REQUIRE(nuc.temperature == Approx(84.468807).epsilon(rel_tol));
    REQUIRE(nuc.reheating_temperature == Approx(88.110146).epsilon(rel_tol));
  }

  SECTION("Check percolation milestone") {
    REQUIRE(perc.status == PhaseTracer::MilestoneStatus::YES);
    REQUIRE(perc.temperature == Approx(83.483441).epsilon(rel_tol));
    REQUIRE(perc.reheating_temperature == Approx(87.200821).epsilon(rel_tol));
  }

  SECTION("Check completion milestone") {
    REQUIRE(comp.status == PhaseTracer::MilestoneStatus::YES);
    REQUIRE(comp.temperature == Approx(83.26584).epsilon(rel_tol));
    REQUIRE(comp.reheating_temperature == Approx(86.992375).epsilon(rel_tol));
  }

  SECTION("Check percolation thermal parameters") {
    REQUIRE(perc.vw == Approx(0.731796).epsilon(rel_tol));
    REQUIRE(perc.cs_plus == Approx(0.574082).epsilon(rel_tol));
    REQUIRE(perc.cs_minus == Approx(0.560600).epsilon(rel_tol));


    REQUIRE(perc.alpha == Approx(0.082968).epsilon(rel_tol));
    REQUIRE(perc.alpha_munu == Approx(0.085228).epsilon(rel_tol));
    REQUIRE(perc.alpha_bar == Approx(0.094197).epsilon(rel_tol));

    REQUIRE(perc.g_eff == Approx(119.698765).epsilon(rel_tol));
    REQUIRE(perc.h_eff == Approx(118.069731).epsilon(rel_tol));

    REQUIRE(perc.betaH == Approx(1698.8106).epsilon(rel_tol));
    REQUIRE(perc.betaH_eff == Approx(1723.4384).epsilon(rel_tol));
    REQUIRE(perc.beta1H == Approx(1679.6329).epsilon(rel_tol));
    REQUIRE(perc.beta2H == Approx(100.77984).epsilon(1e-1)); // subset to errors in spline interpolation and derivs

    REQUIRE(perc.Rs == Approx(0.001880).epsilon(rel_tol));

    REQUIRE(perc.H == Approx(1.131335e-14).epsilon(rel_tol));
  }
}

TEST_CASE("Thermal parameters are internally consistent", "[ThermoFinder][1DTestModel]") {

  LOGGER(fatal);

  fixtures::Pipeline1D p;
  auto tm = p.make_thermo();
  const auto &tps = tm.get_thermal_parameters();

  // Precondition for the indexing in every section below
  REQUIRE(tps.size() == 1);
  const auto &set = tps[0];
  auto &dr = set.get_decay_rate();
  auto &eos = set.get_equation_of_state();
  auto &fe = set.get_friedmann_evolution();

  SECTION("Every reached milestone has finite thermal parameters") {
    for (const auto *m : {&set.onset, &set.nucleation, &set.percolation, &set.completion}) {
      INFO("milestone type " << static_cast<int>(m->type));
      REQUIRE(m->status == PhaseTracer::MilestoneStatus::YES);
      CHECK(m->temperature < set.TC);
      CHECK(m->reheating_temperature > m->temperature);
      CHECK(std::isfinite(m->alpha));
      CHECK(std::isfinite(m->alpha_bar));
      CHECK(std::isfinite(m->betaH));
      CHECK(std::isfinite(m->betaH_eff));
      CHECK(std::isfinite(m->H));
      // g_eff and h_eff are evaluated at the reheating temperature, close to the background value of 100
      CHECK(m->g_eff == Approx(100.).epsilon(1e-2));
      CHECK(m->h_eff == Approx(100.).epsilon(1e-2));
    }
  }

  SECTION("Milestones are ordered in temperature") {
    CHECK(set.onset.temperature > set.percolation.temperature);
    CHECK(set.percolation.temperature > set.completion.temperature);
    CHECK(set.TC == p.transition().TC);
  }

  SECTION("Thermal parameters match the getters they are built from") {
    const auto &perc = set.percolation;
    const double T = perc.temperature;
    CHECK(perc.betaH == Approx(T * dr.get_action_deriv(T)).epsilon(1e-12));
    CHECK(perc.betaH == Approx(tm.get_betaH(T, dr)).epsilon(1e-12));
    CHECK(perc.alpha == Approx(tm.get_alpha(T, eos, false)).epsilon(1e-12));
    CHECK(perc.alpha_munu == Approx(tm.get_alpha(T, eos, true)).epsilon(1e-12));
    CHECK(perc.H == Approx(fe.get_hubble_rate(T)).epsilon(1e-12));
    CHECK(perc.cs_plus == Approx(eos.get_sound_speed_plus(T)).epsilon(1e-12));
    CHECK(perc.Rs == Approx(perc.H / std::cbrt(perc.n)).epsilon(1e-12));
    CHECK(perc.betaH_eff == Approx(tm.get_betaH_eff(perc.vw, perc.cs_plus, perc.Rs)).epsilon(1e-8));
  }

  SECTION("betaH_eff in closed form") {
    // betaH_eff = (8 pi / 0.28957)^(1/3) max(vw, cs) / RsH
    const double C = std::cbrt(8. * M_PI / 0.28957);
    CHECK(tm.get_betaH_eff(0.7, 0.5, 0.01) == Approx(C * 0.7 / 0.01));
    CHECK(tm.get_betaH_eff(0.3, 0.5, 0.01) == Approx(C * 0.5 / 0.01));
  }

  SECTION("The percolation wall speed is self-consistent and does not change the vw setting") {
    const auto &perc = set.percolation;
    CHECK(tm.get_vw() == Approx(1. / std::sqrt(3.)));
    CHECK(perc.vw == Approx(tm.get_wall_velocity(perc.temperature, fe, eos)).epsilon(1e-12));
  }

  SECTION("Recomputing a parameter set gives identical results") {
    const auto again = tm.get_thermal_parameter_set(p.transition());
    CHECK(again.percolation.temperature == set.percolation.temperature);
    CHECK(again.percolation.vw == set.percolation.vw);
    CHECK(again.percolation.betaH_eff == set.percolation.betaH_eff);
    CHECK(again.onset.betaH_eff == set.onset.betaH_eff);
    CHECK(tm.get_vw() == Approx(1. / std::sqrt(3.)));
  }

  SECTION("Nucleation history carries the percolation betas") {
    CHECK(set.nucleation_history.betaH_1 == Approx(set.percolation.beta1H).epsilon(1e-12));
    CHECK(set.nucleation_history.betaH_2 == Approx(set.percolation.beta2H).epsilon(1e-12));
  }
}

TEST_CASE("ThermoFinder settings and control flow", "[ThermoFinder][1DTestModel]") {

  LOGGER(fatal);

  fixtures::Pipeline1D p;
  auto tm = p.make_thermo();

  SECTION("Without percolation revision the Friedmann percolation temperature is kept") {
    tm.set_update_percolation_temperature(false);
    const auto &set = tm.get_thermal_parameters().at(0);
    CHECK(set.percolation.temperature == set.get_friedmann_evolution().percolation_milestone.temperature);
  }

  SECTION("find_thermal_parameters runs once") {
    REQUIRE(tm.get_thermal_parameters().size() == 1);
    tm.set_default_validation_method(PhaseTracer::ValidateMethod::TEMP);
    tm.set_temperature_threshold(1e6);
    tm.find_thermal_parameters();
    CHECK(tm.get_thermal_parameters().size() == 1);
  }

  SECTION("Temperature filter") {
    // TC - (bottom of the false phase) is ~26 GeV for this model
    tm.set_default_validation_method(PhaseTracer::ValidateMethod::TEMP);
    tm.set_temperature_threshold(100.);
    CHECK(tm.get_thermal_parameters().empty());

    auto kept = p.make_thermo();
    kept.set_default_validation_method(PhaseTracer::ValidateMethod::TEMP);
    kept.set_temperature_threshold(1.);
    CHECK(kept.get_thermal_parameters().size() == 1);
  }

  SECTION("Field-separation filter") {
    // The vacua are ~50 apart at TC
    tm.set_default_validation_method(PhaseTracer::ValidateMethod::VEV);
    tm.set_vev_threshold(100.);
    CHECK(tm.get_thermal_parameters().empty());

    auto kept = p.make_thermo();
    kept.set_default_validation_method(PhaseTracer::ValidateMethod::VEV);
    kept.set_vev_threshold(10.);
    CHECK(kept.get_thermal_parameters().size() == 1);
  }

  SECTION("A custom filter replaces the default one") {
    tm.set_default_validation_method(PhaseTracer::ValidateMethod::VEV);
    tm.set_vev_threshold(1e6);
    tm.set_transition_filter([](const std::vector<PhaseTracer::Transition> &ts) { return ts; });
    CHECK(tm.get_thermal_parameters().size() == 1);

    auto none = p.make_thermo();
    none.set_transition_filter([](const std::vector<PhaseTracer::Transition> &) { return std::vector<PhaseTracer::Transition>{}; });
    CHECK(none.get_thermal_parameters().empty());
    std::ostringstream o;
    o << none;
    CHECK(o.str() == "found no thermal parameters\n");
  }

  SECTION("Failures are recorded rather than thrown") {
    tm.set_action_spline_evaluations(1);
    CHECK_NOTHROW(tm.find_thermal_parameters());
    CHECK(tm.get_thermal_parameters().empty());
    REQUIRE(tm.get_failure_messages().size() == 1);
    CHECK(tm.get_failure_messages()[0].find("Spline evaluations must be at least 2") != std::string::npos);
  }

  SECTION("A ThermoFinder without a TransitionFinder cannot find parameters") {
    PhaseTracer::ThermoFinder lone(p.ac);
    CHECK_THROWS_AS(lone.find_thermal_parameters(), std::logic_error);
  }

  SECTION("Thermal profiles") {
    tm.set_compute_profiles(true);
    tm.set_n_temp_profiles(50);
    const auto &profiles = tm.get_thermal_parameters().at(0).profiles;
    const size_t n = profiles.temperature.size();
    REQUIRE(n > 10);
    CHECK(profiles.dtdT.size() == n);
    CHECK(profiles.time.size() == n);
    CHECK(profiles.hubble_rate.size() == n);
    CHECK(profiles.bounce_action.size() == n);
    CHECK(profiles.false_vacuum_decay_rate.size() == n);
    CHECK(profiles.extended_volume.size() == n);
    CHECK(profiles.false_vacuum_fraction.size() == n);
    CHECK(profiles.d_false_vacuum_fraction.size() == n);
    CHECK(profiles.nucleation_rate.size() == n);
    CHECK(profiles.mean_bubble_separation.size() == n);
    CHECK(profiles.mean_bubble_radius.size() == n);
    for (size_t i = 0; i < n; ++i) {
      CHECK(profiles.false_vacuum_fraction[i] >= 0.);
      CHECK(profiles.false_vacuum_fraction[i] <= 1.);
      CHECK(profiles.d_false_vacuum_fraction[i] >= 0.);
    }
    const auto path = fixtures::temp_path("profiles.csv");
    profiles.write(path);
    CHECK(fixtures::count_lines(path) == static_cast<int>(n) + 1);
  }
}

TEST_CASE("ThermoFinder printing", "[ThermoFinder][1DTestModel]") {

  LOGGER(fatal);

  fixtures::Pipeline1D p;
  auto tm = p.make_thermo();

  SECTION("Before and after finding parameters") {
    std::ostringstream before;
    before << tm;
    CHECK(before.str() == "no thermal parameters calculated yet\n\n");

    tm.find_thermal_parameters();
    std::ostringstream after;
    after << tm;
    CHECK(after.str().rfind("found 1 thermal parameter set\n\n", 0) == 0);
    // The default style is LEGACY
    CHECK(after.str().find("TP = ") != std::string::npos);
    CHECK(after.str().find("RsH = ") != std::string::npos);
  }

  SECTION("Milestone print settings") {
    tm.set_default_print_style(PhaseTracer::PrintSettings::STANDARD);
    tm.set_onset_print_setting(PhaseTracer::PrintSettings::MINIMAL);
    tm.set_percolation_print_setting(PhaseTracer::PrintSettings::VERBOSE);
    tm.set_completion_print_setting(PhaseTracer::PrintSettings::STANDARD);
    const auto &set = tm.get_thermal_parameters().at(0);

    auto text = [](const PhaseTracer::TransitionMilestone &m) {
      std::ostringstream o;
      o << m;
      return o.str();
    };
    const auto onset = text(set.onset);
    const auto perc = text(set.percolation);
    const auto comp = text(set.completion);

    CHECK(onset.find("status = YES") != std::string::npos);
    CHECK(onset.find("reheating temperature") != std::string::npos);
    CHECK(onset.find("alpha") == std::string::npos);

    CHECK(comp.find("betaH_eff") != std::string::npos);
    CHECK(comp.find("beta1H") == std::string::npos);

    CHECK(perc.find("nucleation_type = exponential") != std::string::npos);
    CHECK(perc.find("beta1H") != std::string::npos);
    CHECK(perc.find("Rbar") != std::string::npos);
  }

  SECTION("Milestones that were not reached") {
    PhaseTracer::TransitionMilestone m(PhaseTracer::MilestoneType::ONSET);
    m.status = PhaseTracer::MilestoneStatus::NO;
    std::ostringstream o;
    o << m;
    CHECK(o.str().find("status = NO") != std::string::npos);
    CHECK(o.str().find("reheating temperature") == std::string::npos);
  }
}

TEST_CASE("Thermal parameter sets for the two-dimensional model", "[ThermoFinder][2DTestModel]") {

  LOGGER(fatal);

  fixtures::Pipeline2D p;
  // The symmetric partner transition is skipped
  REQUIRE(p.tf.get_transitions().size() == 2);
  auto tm = p.make_thermo();
  CHECK(tm.get_thermal_parameters().size() == 1);
  CHECK(tm.get_failure_messages().empty());
}
