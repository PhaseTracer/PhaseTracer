#include "catch/catch.hpp"
#include "models/1D_test_model.hpp"
#include "models/2D_test_model.hpp"
#include "models/Z2_scalar_singlet_model.hpp"
#include "models/ToyInversePT.hpp"
#include "phase_finder.hpp"
#include "transition_finder.hpp"
#include "action_calculator.hpp"
#include "logger.hpp"

TEST_CASE("Compute transitions for a one-dimensional model", "[1DTestModel]") {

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
  tf.set_TC_tol_rel(1e-16);
  tf.find_transitions();

  auto transitions = tf.get_transitions();

  SECTION("Check number of transitions")

  REQUIRE(transitions.size() == 1);

  SECTION("Check the critical temperatures")

  CHECK(transitions[0].TC == Approx(model.get_TC_from_expression()).epsilon(rel_tol));

  SECTION("Check the true vacuum")

  CHECK(transitions[0].true_vacuum[0] == Approx(model.get_true_vacuum_from_expression()).epsilon(rel_tol));

  SECTION("Check the false vacuum")

  CHECK(transitions[0].false_vacuum[0] == Approx(model.get_false_vacuum_from_expression()).margin(abs_tol));
}

TEST_CASE("Compute nucleation for a one-dimensional model", "[1DTestModel]") {

  LOGGER(fatal);

  // Construct our model
  EffectivePotential::OneDimModel model;

  const double rel_tol = 1.e-3;
  const double abs_tol = 1.e-3;

  // Make PhaseFinder object and find the transitions
  PhaseTracer::PhaseFinder pf(model);
  pf.set_seed(1);
  pf.set_find_min_x_tol_rel(1.e-8);
  pf.set_find_min_x_tol_abs(1.e-8);
  pf.find_phases();

  PhaseTracer::ActionCalculator ac(pf);
  PhaseTracer::TransitionFinder tf(pf, ac);
  tf.set_TC_tol_rel(1e-16);
  tf.find_transitions();

  auto transitions = tf.get_transitions();

  SECTION("Check number of transitions")

  REQUIRE(transitions.size() == 1);

  SECTION("Check the nucleation temperature")

  CHECK(transitions[0].TN == Approx(57.3603638993).epsilon(rel_tol));

  SECTION("Check the true vacuum at nucleation")

  CHECK(std::abs(transitions[0].true_vacuum_TN[0]) == Approx(0.).margin(abs_tol));

  SECTION("Check the false vacuum at nucleation")

  CHECK(std::abs(transitions[0].false_vacuum_TN[0]) == Approx(53.6599601689).epsilon(rel_tol));
}

TEST_CASE("Compute nucleation for a two-dimensional model", "[2DTestModel]") {

  LOGGER(fatal);

  // Construct our model
  EffectivePotential::TwoDimModel model;

  // Make PhaseFinder object and find the transitions
  PhaseTracer::PhaseFinder pf(model);
  pf.set_seed(1);
  pf.find_phases();

  PhaseTracer::ActionCalculator ac(pf);
  PhaseTracer::TransitionFinder tf(pf, ac);
  tf.find_transitions();
  auto transitions = tf.get_transitions();

  const double rel_tol = 1.e-3;

  SECTION("Check number of transitions")

  REQUIRE(transitions.size() == 1);

  SECTION("Check the nucleation temperature")

  CHECK(transitions[0].TN == Approx(84.1901920318).epsilon(rel_tol));

  SECTION("Check the true vacuum at nucleation")

  CHECK(std::abs(transitions[0].true_vacuum_TN[0]) == Approx(231.122003632).epsilon(rel_tol));
  CHECK(std::abs(transitions[0].true_vacuum_TN[1]) == Approx(136.7545906901).epsilon(rel_tol));

  SECTION("Check the false vacuum at nucleation")

  CHECK(std::abs(transitions[0].false_vacuum_TN[0]) == Approx(286.4206084948).epsilon(rel_tol));
  CHECK(std::abs(transitions[0].false_vacuum_TN[1]) == Approx(382.254323455).epsilon(rel_tol));
}

TEST_CASE("Compute transitions for a two-dimensional model", "[2DTestModel]") {

  LOGGER(fatal);

  // Construct our model
  EffectivePotential::TwoDimModel model;

  // Make PhaseFinder object and find the transitions
  PhaseTracer::PhaseFinder pf(model);
  pf.set_seed(1);
  pf.find_phases();
  PhaseTracer::TransitionFinder tf(pf);
  tf.find_transitions();
  auto transitions = tf.get_transitions();

  const double rel_tol = 1.e-3;
  const double abs_tol = 1.;

  SECTION("Check number of transitions")

  REQUIRE(transitions.size() == 2);

  SECTION("Check the critical temperatures")

  CHECK(transitions[0].TC == Approx(109.4084075679).epsilon(rel_tol));
  CHECK(transitions[1].TC == transitions[0].TC);

  SECTION("Check the true vacuum")

  CHECK(std::abs(transitions[0].true_vacuum[0]) == Approx(263.4882058492).epsilon(rel_tol));
  CHECK(std::abs(transitions[0].true_vacuum[1]) == Approx(314.6546897515).epsilon(rel_tol));
  CHECK(transitions[0].true_vacuum[0] * transitions[0].true_vacuum[1] > 0);

  SECTION("Check the false vacuum")

  CHECK(std::abs(transitions[0].false_vacuum[0]) == Approx(220.0218876547).epsilon(rel_tol));
  CHECK(std::abs(transitions[0].false_vacuum[1]) == Approx(150.0149642738).epsilon(rel_tol));
  CHECK(transitions[0].false_vacuum[0] * transitions[0].false_vacuum[1] < 0);
}

TEST_CASE("Check transitions for Z2 scalar singlet model", "[Z2ScalarSingletModel]") {

  LOGGER(fatal);

  // Construct our model
  EffectivePotential::Z2ScalarSingletModel model;

  // Since we have analytic results, let's turn up our precision and check we can
  // get very close
  const double rel_tol = 1.e-8;
  const double abs_tol = 1.e-5;

  const double bins_lambda_hs = 30;
  const double bins_ms = 30;

  SECTION("Loop over many model parameters and check each one")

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

// namespace {
// /** PhaseFinder for ToyInversePT (settings as in example/InverseTransition/run_toy_inverse_pt.cpp) */
// void configure_toy_inverse_pt_phase_finder(PhaseTracer::PhaseFinder &pf, const EffectivePotential::ToyInversePT &model) {
//   const double Lam = model.get_Lam();
//   const double M = model.get_M();
//   const double field_scale = (1. - model.get_dLam()) * Lam;
//   pf.set_seed(1);
//   pf.set_t_low(0.);
//   pf.set_t_high(5. * M * Lam);
//   pf.set_check_vacuum_at_high(false);
//   pf.set_check_hessian_singular(false);
//   pf.set_lower_bounds({-2. * Lam});
//   pf.set_upper_bounds({2. * Lam});
//   pf.set_x_abs_identical(1.e-2 * field_scale);
//   pf.set_x_abs_jump(5.e-2 * field_scale);
//   pf.set_find_min_trace_abs_step(1.e-2 * field_scale);
//   pf.set_find_min_locate_abs_step(1.e-2 * field_scale);
//   pf.set_find_min_x_tol_rel(1.e-8);
//   pf.set_find_min_x_tol_abs(1.e-8);
//   pf.set_dt_max_abs(0.1 * model.get_wL() * M * Lam);
// }
// } // namespace

// TEST_CASE("Find all three critical temperatures of the toy inverse phase transition model", "[ToyInversePT]") {

//   LOGGER(fatal);

//   EffectivePotential::ToyInversePT model;
//   const auto TC_expected = model.get_critical_temperatures(); // descending: ~0.394, 0.216, 0.125
//   REQUIRE(TC_expected.size() == 3);

//   const double TC_rel_tol = 1.e-4;
//   const double vev_abs_tol = 1.e-3;

//   PhaseTracer::PhaseFinder pf(model);
//   configure_toy_inverse_pt_phase_finder(pf, model);
//   pf.find_phases();

//   PhaseTracer::TransitionFinder tf(pf);
//   tf.set_TC_tol_rel(1.e-10);
//   tf.set_assume_only_one_transition(false);

//   SECTION("Critical temperatures, orientation, windows and inverse flag") {
//     tf.find_transitions();
//     const auto transitions = tf.get_transitions(); // sorted by ascending TC

//     REQUIRE(transitions.size() == 3);

//     for (size_t i = 0; i < 3; ++i) {
//       const auto &t = transitions[i];
//       const double TC = TC_expected[2 - i];
//       INFO("transition " << i << " expected TC = " << TC);

//       CHECK(t.TC == Approx(TC).epsilon(TC_rel_tol));

//       // Metastability window is [next lower TC (or bottom of the overlap at T = 0), TC]
//       REQUIRE(t.has_window());
//       CHECK(t.T_window_high == Approx(t.TC));
//       if (i == 0) {
//         CHECK(t.T_window_low == Approx(0.).margin(1.e-12));
//       } else {
//         CHECK(t.T_window_low == Approx(transitions[i - 1].TC));
//       }
//     }

//     // Middle transition B -> S at TC ~ 0.216: true phase is the symmetric phase, and it is the only inverse one,
//     // i.e. the only one whose true phase is not the deeper phase at T = 0
//     const auto &middle = transitions[1];
//     CHECK(middle.true_vacuum[0] == Approx(0.).margin(vev_abs_tol));
//     CHECK(std::abs(middle.false_vacuum[0]) > 0.05);
//     CHECK(middle.inverse);

//     for (const size_t i : {size_t(0), size_t(2)}) {
//       INFO("transition " << i);
//       CHECK(transitions[i].false_vacuum[0] == Approx(0.).margin(vev_abs_tol));
//       CHECK(std::abs(transitions[i].true_vacuum[0]) > 0.05); // broken-phase field >~ (1 - dLam) Lam
//       CHECK_FALSE(transitions[i].inverse);
//     }
//   }
// }
