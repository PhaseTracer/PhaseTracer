#include <cmath>
#include <stdexcept>

#include "catch/catch.hpp"
#include "fixtures.hpp"
#include "equation_of_state.hpp"
#include "false_vacuum_decay_rate.hpp"
#include "friedmann_evolution.hpp"
#include "logger.hpp"
#include "scale.hpp"

namespace {

constexpr double g_background = 100.;

/** Decay rate, equation of state and Friedmann evolution for the 1D model, solved */
struct Solved1D {
  fixtures::Pipeline1D p;
  PhaseTracer::FalseVacuumDecayRate dr{p.transition(), p.ac};
  PhaseTracer::EquationOfState eos{p.transition()};
  PhaseTracer::FriedmannEvolution fe{dr, eos};

  Solved1D() {
    eos.set_background_dof(g_background);
    fe.solve();
    fe.compute_milestones();
  }
};

} // namespace

TEST_CASE("FriedmannEvolution before solving, in pure radiation", "[FriedmannEvolution]") {

  LOGGER(fatal);

  // Constant potentials: the false phase is pure radiation with g_background degrees of freedom
  const auto t = fixtures::make_synthetic_transition(fixtures::temperature_grid(10., 100., 91), [](double) { return 0.; },
                                                     [](double) { return 0.; }, 100.);
  EffectivePotential::OneDimModel model;
  PhaseTracer::PhaseFinder pf(model);
  PhaseTracer::ActionCalculator ac(pf);
  PhaseTracer::FalseVacuumDecayRate dr(t, ac); // never calculated
  PhaseTracer::EquationOfState eos(t);
  eos.set_background_dof(g_background);
  eos.set_energy_norm(0.);
  eos.calculate();
  PhaseTracer::FriedmannEvolution fe(dr, eos);

  SECTION("Hubble rate of a radiation-dominated universe") {
    // H = sqrt(8 pi^3 g / 90) T^2 / M_pl with the non-reduced Planck mass
    for (const double T : fixtures::temperature_grid(10., 100., eos.get_n_temp())) {
      const double H = std::sqrt(8. * std::pow(M_PI, 3) * g_background / 90.) * T * T / PhaseTracer::M_planck();
      CHECK(fe.get_hubble_rate(T) == Approx(H).epsilon(1e-12));
    }
  }

  SECTION("dt/dT = -1 / (T H) for cs^2 = 1/3") {
    for (const double T : {10., 20., 50., 80., 100.}) {
      CHECK(fe.get_time_temperature_false(T) == Approx(-1. / (T * fe.get_hubble_rate(T))).epsilon(1e-12));
    }
  }

  SECTION("Bag-model scale factor ratio") {
    fe.set_use_bag_dtdT(true);
    CHECK(fe.get_scale_factor_ratio(80., 20.) == Approx(0.25));
    fe.set_use_bag_dtdT(false);
    CHECK_THROWS_AS(fe.get_scale_factor_ratio(80., 20.), std::logic_error);
  }

  SECTION("Quantities that need the solution throw before solve()") {
    CHECK_FALSE(fe.is_solved());
    CHECK_THROWS_AS(fe.get_scale_factor(50.), std::logic_error);
    CHECK_THROWS_AS(fe.get_false_vacuum_fraction(50.), std::logic_error);
    CHECK_THROWS_AS(fe.get_false_vacuum_fraction_deriv(50.), std::logic_error);
    CHECK_THROWS_AS(fe.get_nucleation_rate(50.), std::logic_error);
    CHECK_THROWS_AS(fe.get_bubble_density(50.), std::logic_error);
    CHECK_THROWS_AS(fe.get_mean_bubble_radius(50.), std::logic_error);
    CHECK_THROWS_AS(fe.get_T_true(50.), std::logic_error);
    CHECK_THROWS_AS(fe.get_action_expansion(50.), std::logic_error);
    CHECK_THROWS_AS(fe.get_t(50.), std::logic_error);
    CHECK_THROWS_AS(fe.get_transition_milestone(PhaseTracer::MilestoneType::PERCOLATION), std::logic_error);
    CHECK(fe.get_t_min() == 0.);
    CHECK(fe.get_t_max() == 0.);
  }
}

TEST_CASE("FriedmannEvolution for the one-dimensional model", "[FriedmannEvolution][1DTestModel]") {

  LOGGER(fatal);

  Solved1D s;
  auto &fe = s.fe;
  const auto &sys = fe.system;
  const double TC = s.p.transition().TC;

  REQUIRE(fe.is_solved());
  REQUIRE_FALSE(fe.early_exit);
  REQUIRE(sys.T_f.size() > 10);

  SECTION("Friedmann equation holds at every step") {
    const double vw = fe.get_vw();
    for (size_t i = 0; i < sys.T_f.size(); ++i) {
      const double P_f = std::exp(-4. * M_PI * std::pow(vw, 3) / 3. * sys.I_3[i]);
      const double e = P_f * sys.e_f[i] + (1. - P_f) * sys.e_t[i];
      CHECK(sys.hubble[i] * sys.hubble[i] == Approx(8. * M_PI * PhaseTracer::newton_G() / 3. * e).epsilon(1e-10));
    }
  }

  SECTION("The solution is ordered in time") {
    CHECK(sys.a.front() == 1.);
    for (size_t i = 1; i < sys.T_f.size(); ++i) {
      INFO("step " << i);
      CHECK(sys.time[i] > sys.time[i - 1]);
      CHECK(sys.T_f[i] < sys.T_f[i - 1]);
      CHECK(sys.a[i] > sys.a[i - 1]);
      CHECK(sys.I_3[i] >= sys.I_3[i - 1]);
      CHECK(sys.e_f[i] < sys.e_f[i - 1]);
    }
    // The evolution starts from the false phase energy at TC
    CHECK(sys.T_f.front() <= TC);
    CHECK(fe.get_t_max() <= TC);
    CHECK(fe.get_t_min() < fe.get_t_max());
  }

  SECTION("Milestones hit their false vacuum fraction targets") {
    const auto &onset = fe.onset_milestone;
    const auto &perc = fe.percolation_milestone;
    const auto &comp = fe.completion_milestone;
    REQUIRE(onset.status == PhaseTracer::MilestoneStatus::YES);
    REQUIRE(perc.status == PhaseTracer::MilestoneStatus::YES);
    REQUIRE(comp.status == PhaseTracer::MilestoneStatus::YES);

    CHECK(fe.get_false_vacuum_fraction(onset.temperature) == Approx(fe.get_onset_target()).margin(1e-7));
    CHECK(fe.get_false_vacuum_fraction(perc.temperature) == Approx(fe.get_percolation_target()).margin(1e-5));
    CHECK(fe.get_false_vacuum_fraction(comp.temperature) == Approx(fe.get_completion_target()).margin(1e-7));

    CHECK(onset.temperature < TC);
    CHECK(onset.temperature > perc.temperature);
    CHECK(perc.temperature > comp.temperature);
  }

  SECTION("Nucleation milestone is where one bubble has nucleated per Hubble volume") {
    const auto &nuc = fe.nucleation_milestone;
    REQUIRE(nuc.status == PhaseTracer::MilestoneStatus::YES);
    CHECK(fe.get_nucleation_rate(nuc.temperature) == Approx(fe.get_nucleation_target()).epsilon(1e-4));
  }

  SECTION("Reheating raises the true phase temperature") {
    const double T = fe.percolation_milestone.temperature;
    CHECK(fe.get_T_true(T) > T);
    CHECK(fe.get_T_true(T) < TC);
  }

  SECTION("Time grows as the universe cools") {
    CHECK(fe.get_t(50.) > fe.get_t(55.));
    CHECK(fe.get_t(55.) > 0.);
  }

  SECTION("dP_f/dT matches a finite difference of P_f") {
    const double T = fe.percolation_milestone.temperature;
    const double h = 1e-4;
    const double fd = (fe.get_false_vacuum_fraction(T + h) - fe.get_false_vacuum_fraction(T - h)) / (2. * h);
    CHECK(fe.get_false_vacuum_fraction_deriv(T) == Approx(fd).epsilon(1e-3));
    CHECK(fe.get_false_vacuum_fraction_deriv(T) > 0.);
  }

  SECTION("Hubble rate before significant nucleation is set by the false phase") {
    const double T = fe.onset_milestone.temperature;
    CHECK(fe.get_hubble_rate(T) == Approx(std::sqrt(8. * M_PI * PhaseTracer::newton_G() / 3. * s.eos.get_energy_plus(T))).epsilon(1e-4));
  }

  SECTION("Solving again gives the same milestones") {
    const double T_perc = fe.percolation_milestone.temperature;
    fe.solve();
    fe.compute_milestones();
    CHECK(fe.is_solved());
    CHECK_FALSE(fe.early_exit);
    CHECK(fe.percolation_milestone.temperature == Approx(T_perc).epsilon(1e-12));
  }

  SECTION("write produces a header and one row per step") {
    const auto path = fixtures::temp_path("friedmann.csv");
    sys.write(path, fe.get_vw());
    CHECK(fixtures::count_lines(path) == static_cast<int>(sys.T_f.size()) + 1);
  }
}

TEST_CASE("FriedmannEvolution when the transition never starts", "[FriedmannEvolution][1DTestModel]") {

  LOGGER(fatal);

  fixtures::Pipeline1D p;
  PhaseTracer::FalseVacuumDecayRate dr(p.transition(), p.ac);
  // A negligible prefactor: the decay rate sits at its floor, Gamma ~ exp(-700)
  dr.set_prefactor_function([](double, double, const PhaseTracer::ActionResult &) { return 1e-300; });
  dr.calculate();
  PhaseTracer::EquationOfState eos(p.transition());
  eos.set_background_dof(g_background);
  PhaseTracer::FriedmannEvolution fe(dr, eos);
  fe.solve();

  SECTION("Early exit, with every milestone reported as not reached") {
    CHECK(fe.early_exit);
    CHECK_FALSE(fe.is_solved());
    for (const auto type : {PhaseTracer::MilestoneType::ONSET, PhaseTracer::MilestoneType::PERCOLATION,
                            PhaseTracer::MilestoneType::NUCLEATION, PhaseTracer::MilestoneType::COMPLETION}) {
      CHECK(fe.get_transition_milestone(type).status == PhaseTracer::MilestoneStatus::NO);
    }
  }

  SECTION("Solving again with a working decay rate clears the early exit") {
    dr.set_prefactor_function(PhaseTracer::FalseVacuumDecayRate::default_decay_rate_prefactor());
    dr.calculate();
    fe.solve();
    CHECK_FALSE(fe.early_exit);
    CHECK(fe.is_solved());
  }
}

TEST_CASE("FriedmannEvolution time-temperature relation in radiation domination", "[FriedmannEvolution][1DTestModel]") {

  // Regression: de/dT once came from monotone EquationOfState splines, which put dT/dt ~0.6% off near this
  // transition and far off near t_min

  LOGGER(fatal);

  Solved1D s;
  auto &fe = s.fe;
  const auto &sys = fe.system;

  SECTION("dT/dt = -T H in the false phase, which is radiation plus a constant vacuum energy") {
    for (size_t i = 1; i + 1 < sys.T_f.size(); i += sys.T_f.size() / 20) {
      INFO("T_f = " << sys.T_f[i]);
      const double dTdt = (sys.T_f[i + 1] - sys.T_f[i - 1]) / (sys.time[i + 1] - sys.time[i - 1]);
      CHECK(-dTdt / (sys.T_f[i] * sys.hubble[i]) == Approx(1.).epsilon(1e-3));
    }
  }

  SECTION("beta_1 / H = T d(S/T)/dT when the universe is close to radiation dominated") {
    // dt/dT = -1 / (3 T H cs^2) with cs^2 = 1/3 for this weak transition (alpha ~ 1e-3)
    const double T = fe.percolation_milestone.temperature;
    const double beta_1 = fe.get_action_expansion(T).first;
    CHECK(beta_1 / fe.get_hubble_rate(T) == Approx(T * s.dr.get_action_deriv(T)).epsilon(1e-3));
  }
}
