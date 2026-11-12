#include "catch/catch.hpp"
#include "models/1D_test_model.hpp"
#include "models/2D_test_model.hpp"
#include "models/Z2_scalar_singlet_model.hpp"
#include "models/ToyInversePT.hpp"
#include "phase_finder.hpp"
#include "transition_finder.hpp"
#include "action_calculator.hpp"
#include "logger.hpp"
#include "fixtures.hpp"

#include <algorithm>
#include <sstream>
#include <string>

TEST_CASE("Compute transitions for a one-dimensional model", "[TransitionFinder][1DTestModel]") {

  LOGGER(fatal);

  // Construct our model
  EffectivePotential::OneDimModel model;

  // Since we have analytic results, let's turn up our precision and check we can
  // get very close
  const double rel_tol = 1.e-8;
  const double abs_tol = 1.e-5;

  // Make PhaseFinder object and find the transitions
  PhaseTracer::PhaseFinder pf(model);
  pf.set_seed(1);
  pf.set_find_min_x_tol_rel(1.e-8);
  pf.set_find_min_x_tol_abs(1.e-8);
  pf.find_phases();
  PhaseTracer::TransitionFinder tf(pf);
  tf.set_assume_only_one_transition(true);
  tf.set_TC_tol_rel(1e-16);
  tf.find_transitions();

  auto transitions = tf.get_transitions();

  // Precondition for the indexing in every section below
  REQUIRE(transitions.size() == 1);

  SECTION("Check the critical temperatures") {
    CHECK(transitions[0].TC == Approx(model.get_TC_from_expression()).epsilon(rel_tol));
  }

  SECTION("Check the true vacuum") {
    CHECK(transitions[0].true_vacuum[0] == Approx(model.get_true_vacuum_from_expression()).epsilon(rel_tol));
  }

  SECTION("Check the false vacuum") {
    CHECK(transitions[0].false_vacuum[0] == Approx(model.get_false_vacuum_from_expression()).margin(abs_tol));
  }
}

TEST_CASE("Compute transitions for a two-dimensional model", "[TransitionFinder][2DTestModel]") {

  LOGGER(fatal);

  // Construct our model
  EffectivePotential::TwoDimModel model;

  // Make PhaseFinder object and find the transitions
  PhaseTracer::PhaseFinder pf(model);
  pf.set_seed(1);
  pf.find_phases();
  PhaseTracer::TransitionFinder tf(pf);
  tf.set_assume_only_one_transition(true);
  tf.find_transitions();
  auto transitions = tf.get_transitions();

  const double rel_tol = 1.e-3;
  const double abs_tol = 1.;

  // Precondition for the indexing in every section below
  REQUIRE(transitions.size() == 2);

  SECTION("Check the critical temperatures") {
    CHECK(transitions[0].TC == Approx(109.4084075679).epsilon(rel_tol));
    CHECK(transitions[1].TC == transitions[0].TC);
  }

  SECTION("Check the true vacuum") {
    CHECK(std::abs(transitions[0].true_vacuum[0]) == Approx(263.4882058492).epsilon(rel_tol));
    CHECK(std::abs(transitions[0].true_vacuum[1]) == Approx(314.6546897515).epsilon(rel_tol));
    CHECK(transitions[0].true_vacuum[0] * transitions[0].true_vacuum[1] > 0);
  }

  SECTION("Check the false vacuum") {
    CHECK(std::abs(transitions[0].false_vacuum[0]) == Approx(220.0218876547).epsilon(rel_tol));
    CHECK(std::abs(transitions[0].false_vacuum[1]) == Approx(150.0149642738).epsilon(rel_tol));
    CHECK(transitions[0].false_vacuum[0] * transitions[0].false_vacuum[1] < 0);
  }
}

TEST_CASE("Check transitions for Z2 scalar singlet model", "[TransitionFinder][Z2ScalarSingletModel][slow]") {

  LOGGER(fatal);

  // Construct our model
  EffectivePotential::Z2ScalarSingletModel model;

  // Since we have analytic results, let's turn up our precision and check we can
  // get very close
  const double rel_tol = 1.e-8;
  const double abs_tol = 1.e-5;

  const double bins_lambda_hs = 30;
  const double bins_ms = 30;

  SECTION("Loop over many model parameters and check each one") {
    for (double ii = 0; ii < bins_lambda_hs; ii++) {
      for (double jj = 0; jj < bins_ms; jj++) {

        // Set model parameters
        const double lambda_hs = 2. / bins_lambda_hs * ii;
        const double m_s = 250. / bins_ms * jj;
        model.set_m_s(m_s);
        model.set_lambda_hs(lambda_hs);

        if (!model.check()) {
          continue;
        }

        // Make PhaseFinder object and find the phases
        PhaseTracer::PhaseFinder pf(model);
        pf.set_seed(1);
        pf.set_find_min_x_tol_rel(1.e-8);
        pf.set_find_min_x_tol_abs(1.e-8);
        pf.find_phases();
        PhaseTracer::TransitionFinder tf(pf);
        tf.set_TC_tol_rel(1e-16);
        tf.find_transitions();
        auto transitions = tf.get_transitions();

        // Perform checks
        REQUIRE(transitions.size() == 1);
        CHECK(transitions[0].TC == Approx(model.get_TC_from_expression()).epsilon(rel_tol));
        CHECK(std::abs(transitions[0].true_vacuum[0]) == Approx(std::abs(model.get_vh_from_expression())).epsilon(rel_tol));
        CHECK(transitions[0].true_vacuum[1] == Approx(0.).margin(abs_tol));
        CHECK(std::abs(transitions[0].false_vacuum[1]) == Approx(std::abs(model.get_vs_from_expression())).epsilon(rel_tol));
        CHECK(transitions[0].false_vacuum[0] == Approx(0.).margin(abs_tol));
      }
    }
  }
}

namespace {
/** PhaseFinder for ToyInversePT (settings as in example/InverseTransition/run_toy_inverse_pt.cpp) */
void configure_toy_inverse_pt_phase_finder(PhaseTracer::PhaseFinder &pf, const EffectivePotential::ToyInversePT &model) {
  const double Lam = model.get_Lam();
  const double M = model.get_M();
  const double field_scale = (1. - model.get_dLam()) * Lam;
  pf.set_seed(1);
  pf.set_t_low(0.);
  pf.set_t_high(5. * M * Lam);
  pf.set_check_vacuum_at_high(false);
  pf.set_check_hessian_singular(false);
  pf.set_lower_bounds({-2. * Lam});
  pf.set_upper_bounds({2. * Lam});
  pf.set_x_abs_identical(1.e-2 * field_scale);
  pf.set_x_abs_jump(5.e-2 * field_scale);
  pf.set_find_min_trace_abs_step(1.e-2 * field_scale);
  pf.set_find_min_locate_abs_step(1.e-2 * field_scale);
  pf.set_find_min_x_tol_rel(1.e-8);
  pf.set_find_min_x_tol_abs(1.e-8);
  pf.set_dt_max_abs(0.1 * model.get_wL() * M * Lam);
}
} // namespace

TEST_CASE("Find all three critical temperatures of the toy inverse phase transition model", "[TransitionFinder][ToyInversePT]") {

  LOGGER(fatal);

  EffectivePotential::ToyInversePT model;
  const auto TC_expected = model.get_critical_temperatures(); // descending: ~0.394, 0.216, 0.125
  REQUIRE(TC_expected.size() == 3);

  const double TC_rel_tol = 1.e-4;
  const double vev_abs_tol = 1.e-3;

  PhaseTracer::PhaseFinder pf(model);
  configure_toy_inverse_pt_phase_finder(pf, model);
  pf.find_phases();

  PhaseTracer::TransitionFinder tf(pf);
  tf.set_TC_tol_rel(1.e-10);
  tf.set_assume_only_one_transition(false);

  SECTION("Critical temperatures, orientation, windows and inverse flag") {
    tf.find_transitions();
    const auto transitions = tf.get_transitions(); // sorted by ascending TC

    REQUIRE(transitions.size() == 3);

    for (size_t i = 0; i < 3; ++i) {
      const auto &t = transitions[i];
      const double TC = TC_expected[2 - i];
      INFO("transition " << i << " expected TC = " << TC);

      CHECK(t.TC == Approx(TC).epsilon(TC_rel_tol));

      // Metastability window is [next lower TC (or bottom of the overlap at T = 0), TC]
      REQUIRE(t.has_window());
      CHECK(t.T_window_high == Approx(t.TC));
      if (i == 0) {
        CHECK(t.T_window_low == Approx(0.).margin(1.e-12));
      } else {
        CHECK(t.T_window_low == Approx(transitions[i - 1].TC));
      }
    }

    // Middle transition B -> S at TC ~ 0.216: true phase is the symmetric phase, and it is the only inverse one,
    // i.e. the only one whose true phase is not the deeper phase at T = 0
    const auto &middle = transitions[1];
    CHECK(middle.true_vacuum[0] == Approx(0.).margin(vev_abs_tol));
    CHECK(std::abs(middle.false_vacuum[0]) > 0.05);
    CHECK(middle.inverse);

    for (const size_t i : {size_t(0), size_t(2)}) {
      INFO("transition " << i);
      CHECK(transitions[i].false_vacuum[0] == Approx(0.).margin(vev_abs_tol));
      CHECK(std::abs(transitions[i].true_vacuum[0]) > 0.05); // broken-phase field >~ (1 - dLam) Lam
      CHECK_FALSE(transitions[i].inverse);
    }
  }
}

TEST_CASE("Transition properties for the one-dimensional model", "[TransitionFinder][1DTestModel]") {

  LOGGER(fatal);

  EffectivePotential::OneDimModel model;
  const auto pf = fixtures::found_phases(model);
  auto pf_copy = pf;
  PhaseTracer::TransitionFinder tf(pf_copy);
  tf.set_TC_tol_rel(1e-8);
  tf.find_transitions();
  const auto &transitions = tf.get_transitions();

  // Precondition for the indexing in every section below
  REQUIRE(transitions.size() == 1);
  const auto &t = transitions[0];

  SECTION("Single and multiple critical temperature searches agree") {
    auto pf_single = pf;
    PhaseTracer::TransitionFinder tf_single(pf_single);
    tf_single.set_TC_tol_rel(1e-8);
    tf_single.set_assume_only_one_transition(true);
    tf_single.find_transitions();
    REQUIRE(tf_single.get_transitions().size() == 1);
    CHECK(tf_single.get_transitions()[0].TC == Approx(t.TC).epsilon(1e-8));
  }

  SECTION("Phases, vacua and derived quantities") {
    CHECK(t.message == PhaseTracer::SUCCESS);
    CHECK(t.TC == Approx(model.get_TC_from_expression()).epsilon(1e-6));
    CHECK(t.true_phase.T.front() == 0.);
    CHECK(t.false_phase.T.back() == Approx(1000.));
    // Limited by the default minimiser tolerance, find_min_x_tol_rel = 1e-4
    CHECK(t.true_vacuum[0] == Approx(model.get_true_vacuum_from_expression()).epsilon(1e-4));
    CHECK(t.false_vacuum[0] == Approx(0.).margin(1e-4));
    // gamma uses every field when n_ew_scalars = -1
    CHECK(t.gamma == Approx((t.true_vacuum - t.false_vacuum).norm() / t.TC).epsilon(1e-12));
    REQUIRE(t.changed.size() == 1);
    CHECK(t.changed[0]);
    CHECK(t.key == 0);
    CHECK_FALSE(t.subcritical);
    CHECK_FALSE(t.inverse);
  }

  SECTION("Potentials are degenerate at the critical temperature") {
    // dV/dT between the phases is 2 c TC v^2 ~ 3e4 per GeV, so TC_tol_rel = 1e-8 bounds |dV| by ~2e-2
    CHECK(std::abs(t.delta_potential) < 0.05);
    CHECK(std::abs(pf.delta_potential_at_T(t.true_phase, t.false_phase, t.TC)) < 0.05);
  }

  SECTION("Metastability window runs from the bottom of the overlap to TC") {
    REQUIRE(t.has_window());
    CHECK(t.T_window_high == Approx(t.TC));
    CHECK(t.T_window_low == Approx(std::max(t.true_phase.T.front(), t.false_phase.T.front())));
  }

  SECTION("n_ew_scalars = 0 gives gamma = 0") {
    auto pf_ew = pf;
    PhaseTracer::TransitionFinder tf_ew(pf_ew);
    tf_ew.set_n_ew_scalars(0);
    tf_ew.find_transitions();
    REQUIRE(tf_ew.get_transitions().size() == 1);
    CHECK(tf_ew.get_transitions()[0].gamma == 0.);
  }

  SECTION("A second call to find_transitions does nothing") {
    tf.set_n_ew_scalars(0);
    tf.find_transitions();
    REQUIRE(tf.get_transitions().size() == 1);
    CHECK(tf.get_transitions()[0].gamma == t.gamma);
    CHECK(tf.get_transitions()[0].gamma > 0.);
  }

  SECTION("get_vacua_at_T returns the false then the true vacuum") {
    const auto vacua = tf.get_vacua_at_T(t.true_phase, t.false_phase, 50., 0);
    REQUIRE(vacua.size() == 2);
    CHECK(vacua[0][0] == Approx(0.).margin(1e-3));
    CHECK(vacua[1][0] == Approx(fixtures::one_dim_broken_minimum(model, 50.)).epsilon(1e-3));
    CHECK_THROWS_AS(tf.get_vacua_at_T(t.true_phase, t.false_phase, 50., 1), std::out_of_range);
  }

  SECTION("get_phases returns the phases of the PhaseFinder") {
    CHECK(tf.get_phases().size() == pf.get_phases().size());
  }
}

TEST_CASE("Symmetric partner transitions in the two-dimensional model", "[TransitionFinder][2DTestModel]") {

  LOGGER(fatal);

  EffectivePotential::TwoDimModel model;
  auto pf = fixtures::found_phases(model);
  PhaseTracer::TransitionFinder tf(pf);
  tf.find_transitions();
  const auto &transitions = tf.get_transitions();

  // Precondition for the indexing in every section below
  REQUIRE(transitions.size() == 2);

  SECTION("Partners share the critical temperature and false vacuum") {
    CHECK(transitions[0].TC == transitions[1].TC);
    CHECK(transitions[0].false_vacuum == transitions[1].false_vacuum);
    CHECK(transitions[1].true_vacuum == -transitions[0].true_vacuum);
    std::vector<size_t> keys = {transitions[0].key, transitions[1].key};
    std::sort(keys.begin(), keys.end());
    CHECK(keys == std::vector<size_t>{0, 1});
    CHECK(transitions[0].id != transitions[1].id);
  }

  SECTION("gamma is computed for each partner") {
    for (const auto &t : transitions) {
      CHECK(t.gamma == Approx((t.true_vacuum - t.false_vacuum).norm() / t.TC).epsilon(1e-12));
    }
  }

  SECTION("Printing names the symmetric partner") {
    std::ostringstream o;
    for (const auto &t : transitions) {
      o << t;
    }
    CHECK(o.str().find("to symmetric partner 1 of phase") != std::string::npos);
  }
}

TEST_CASE("TransitionFinder ordering, printing and construction", "[TransitionFinder][1DTestModel]") {

  LOGGER(fatal);

  EffectivePotential::OneDimModel model;
  auto pf = fixtures::found_phases(model);

  SECTION("Printing before and after finding transitions") {
    PhaseTracer::TransitionFinder tf(pf);
    std::ostringstream before;
    before << tf;
    CHECK(before.str() == "no transitions calculated yet\n\n");

    tf.find_transitions();
    std::ostringstream after;
    after << tf;
    CHECK(after.str().rfind("found 1 transition\n\ndid not check for subcritical transitions\n\n", 0) == 0);
    CHECK(after.str().find("=== transition from phase") != std::string::npos);
    CHECK(after.str().find("metastability window = [") != std::string::npos);
  }

  SECTION("Phases that never coexist have no transition") {
    pf.set_phases({fixtures::make_phase(0, fixtures::temperature_grid(10., 20., 5), [](double) { return 0.; }),
                   fixtures::make_phase(1, fixtures::temperature_grid(30., 40., 5), [](double) { return 0.; }, 50.)});
    PhaseTracer::TransitionFinder tf(pf);
    tf.find_transitions();
    CHECK(tf.get_transitions().empty());
    std::ostringstream o;
    o << tf;
    CHECK(o.str() == "found no transitions, but did not check for subcritical transitions\n\n");
  }

  SECTION("A failed transition prints its message") {
    std::ostringstream o;
    o << PhaseTracer::Transition(PhaseTracer::ERROR);
    CHECK(o.str() == "=== failure. message =  2 ===\n");
  }

  SECTION("Constructing with an ActionCalculator is no longer supported") {
    PhaseTracer::ActionCalculator ac(pf);
    CHECK_THROWS_AS(PhaseTracer::TransitionFinder(pf, ac), std::runtime_error);
  }
}

TEST_CASE("Transitions are sorted by critical temperature", "[TransitionFinder][ToyInversePT]") {

  LOGGER(fatal);

  EffectivePotential::ToyInversePT model;
  PhaseTracer::PhaseFinder pf(model);
  configure_toy_inverse_pt_phase_finder(pf, model);
  pf.find_phases();
  PhaseTracer::TransitionFinder tf(pf);
  tf.find_transitions();
  const auto &transitions = tf.get_transitions();
  REQUIRE(transitions.size() > 1);
  for (size_t i = 1; i < transitions.size(); ++i) {
    CHECK(transitions[i].TC >= transitions[i - 1].TC);
  }
}
