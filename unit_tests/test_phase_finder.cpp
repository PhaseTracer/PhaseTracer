#include <cmath>
#include <sstream>
#include <stdexcept>
#include <string>
#include <tuple>
#include <vector>

#include "catch/catch.hpp"
#include "fixtures.hpp"
#include "models/1D_test_model.hpp"
#include "models/2D_test_model.hpp"
#include "models/Z2_scalar_singlet_model.hpp"
#include "phase_finder.hpp"
#include "logger.hpp"

namespace {

/** Exposes the protected helpers of PhaseFinder */
struct TestPhaseFinder : PhaseTracer::PhaseFinder {
  using PhaseTracer::PhaseFinder::PhaseFinder;
  using PhaseTracer::PhaseFinder::dx_min_dt;
  using PhaseTracer::PhaseFinder::get_deepest_minima;
  using PhaseTracer::PhaseFinder::get_minima_descriptor;
  using PhaseTracer::PhaseFinder::hessian_positive_definite;
  using PhaseTracer::PhaseFinder::hessian_singular;
  using PhaseTracer::PhaseFinder::jump;
  using PhaseTracer::PhaseFinder::lowest_hessian_mode;
  using PhaseTracer::PhaseFinder::origin_unique_minima;
  using PhaseTracer::PhaseFinder::out_of_bounds;
  using PhaseTracer::PhaseFinder::redundant;
};

Eigen::VectorXd vec(std::initializer_list<double> values) {
  Eigen::VectorXd v(values.size());
  int i = 0;
  for (const double x : values) {
    v[i++] = x;
  }
  return v;
}

/** Index of the phase that exists at T = 0 (the broken phase of the 1D model) */
size_t broken_phase_index(const std::vector<PhaseTracer::Phase> &phases) {
  for (size_t i = 0; i < phases.size(); ++i) {
    if (phases[i].T.front() == 0.) {
      return i;
    }
  }
  throw std::logic_error("no phase reaches T = 0");
}

} // namespace

TEST_CASE("Compute phases for a two-dimensional model", "[PhaseFinder][2DTestModel]") {

  LOGGER(fatal);

  // Construct our model
  EffectivePotential::TwoDimModel model;

  // Make PhaseFinder object and find the phases
  PhaseTracer::PhaseFinder pf(model);
  pf.set_seed(1);
  pf.find_phases();
  auto phases = pf.get_phases();

  const double rel_tol = 1.e-3;
  const double abs_tol = 1.;

  // Precondition for the indexing in every section below
  REQUIRE(phases.size() == 3);

  SECTION("Check the temperatures at which phases begin and end") {
    CHECK(phases[0].T.front() == Approx(223.5400009155).epsilon(rel_tol));
    CHECK(phases[0].T.back() == Approx(1000.).epsilon(rel_tol));

    CHECK(phases[1].T.front() == Approx(77.6090621948).epsilon(rel_tol));
    CHECK(phases[1].T.back() == Approx(223.0857467651).epsilon(rel_tol));

    CHECK(phases[2].T.front() == Approx(0.).margin(abs_tol));
    CHECK(phases[2].T.back() == Approx(117.2025680542).epsilon(rel_tol));
  }
}

TEST_CASE("Check phases for Z2 scalar singlet model", "[PhaseFinder][Z2ScalarSingletModel]") {

  LOGGER(fatal);

  // Construct our model
  EffectivePotential::Z2ScalarSingletModel model;
  model.set_m_s(90);
  model.set_lambda_hs(0.4);

  // Make PhaseFinder object and find the phases
  PhaseTracer::PhaseFinder pf(model);
  pf.set_seed(1);
  pf.find_phases();
  auto phases = pf.get_phases();

  const double rel_tol = 1.e-3;
  const double abs_tol = 1.;

  // Precondition for the indexing in every section below
  REQUIRE(phases.size() == 3);

  SECTION("Check the temperatures at which phases begin and end") {
    CHECK(phases[0].T.front() == Approx(210.0191879272).epsilon(rel_tol));
    CHECK(phases[0].T.back() == Approx(1000.).epsilon(rel_tol));

    CHECK(phases[1].T.front() == Approx(0.).margin(abs_tol));
    CHECK(phases[1].T.back() == Approx(208.4613037109).epsilon(rel_tol));

    CHECK(phases[2].T.front() == Approx(0.).margin(abs_tol));
    CHECK(phases[2].T.back() == Approx(120.9191894531).epsilon(rel_tol));
  }
}

TEST_CASE("Phases of the one-dimensional model match the analytic minima", "[PhaseFinder][1DTestModel]") {

  LOGGER(fatal);

  EffectivePotential::OneDimModel model;
  const auto pf = fixtures::found_phases(model);
  const auto &phases = pf.get_phases();

  // Precondition for the indexing in every section below
  REQUIRE(phases.size() == 2);
  const auto &broken = phases[broken_phase_index(phases)];
  const auto &symmetric = phases[1 - broken_phase_index(phases)];

  SECTION("Broken phase appears where the analytic minimum does") {
    CHECK(broken.T.front() == 0.);
    CHECK(broken.T.back() == Approx(fixtures::one_dim_broken_phase_T_max(model)).epsilon(1e-3));
    CHECK(broken.end_low == PhaseTracer::REACHED_T_STOP);
  }

  SECTION("Symmetric phase sits at the origin and cannot extend below where its curvature vanishes") {
    CHECK(symmetric.T.back() == Approx(1000.));
    CHECK(symmetric.T.front() >= fixtures::one_dim_symmetric_phase_T_min(model));
    CHECK(symmetric.T.front() < fixtures::one_dim_symmetric_phase_T_min(model) + 5.);
    for (const auto &x : symmetric.X) {
      CHECK(x[0] == Approx(0.).margin(1e-2));
    }
  }

  SECTION("Broken phase follows the analytic minimum") {
    // Stay away from the top of the phase, where the minimum varies like a square root
    for (size_t i = 0; i < broken.T.size(); ++i) {
      if (broken.T[i] > 60.) {
        continue;
      }
      INFO("T = " << broken.T[i]);
      CHECK(broken.X[i][0] == Approx(fixtures::one_dim_broken_minimum(model, broken.T[i])).epsilon(1e-3));
      CHECK(broken.V[i] == Approx(model.V(broken.X[i], broken.T[i])).epsilon(1e-12));
    }
  }

  SECTION("Temperatures are ascending") {
    for (const auto &phase : phases) {
      for (size_t i = 1; i < phase.T.size(); ++i) {
        CHECK(phase.T[i] > phase.T[i - 1]);
      }
      CHECK(phase.X.size() == phase.T.size());
      CHECK(phase.dXdT.size() == phase.T.size());
      CHECK(phase.V.size() == phase.T.size());
    }
  }

  SECTION("phase_at_T returns the traced point at a grid temperature") {
    const size_t n = broken.T.size() / 2;
    const auto p = pf.phase_at_T(broken, broken.T[n]);
    CHECK(p.x[0] == Approx(broken.X[n][0]).epsilon(1e-6));
    CHECK(p.t == broken.T[n]);
  }

  SECTION("phase_at_T between grid temperatures follows the analytic minimum") {
    const double T = 0.5 * (broken.T[2] + broken.T[3]);
    const auto p = pf.phase_at_T(broken, T);
    CHECK(p.x[0] == Approx(fixtures::one_dim_broken_minimum(model, T)).epsilon(1e-3));
    CHECK(p.potential == Approx(model.V(p.x, T)).epsilon(1e-12));
  }

  SECTION("phase_at_T outside a phase clamps the field but evaluates V at T") {
    const double T = broken.T.back() + 10.;
    const auto p = pf.phase_at_T(broken, T);
    CHECK(p.x[0] == broken.X.back()[0]);
    CHECK(p.t == T);
    CHECK(p.potential == model.V(broken.X.back(), T));

    const auto q = pf.phase_at_T(symmetric, 0.);
    CHECK(q.x[0] == symmetric.X.front()[0]);
    CHECK(q.potential == model.V(symmetric.X.front(), 0.));
  }

  SECTION("delta_potential_at_T changes sign at the critical temperature") {
    const double TC = model.get_TC_from_expression();
    CHECK(pf.delta_potential_at_T(broken, symmetric, TC - 1.) < 0.);
    CHECK(pf.delta_potential_at_T(broken, symmetric, TC + 1.) > 0.);
  }
}

TEST_CASE("PhaseFinder phase lookups", "[PhaseFinder][1DTestModel]") {

  LOGGER(fatal);

  EffectivePotential::OneDimModel model;
  auto pf = fixtures::found_phases(model);
  const double TC = model.get_TC_from_expression();

  SECTION("get_phases_at_T returns the phases that exist at T") {
    CHECK(pf.get_phases_at_T(10.).size() == 1);
    CHECK(pf.get_phases_at_T(50.).size() == 2);
    CHECK(pf.get_phases_at_T(500.).size() == 1);
    CHECK(pf.get_phases_at_T(2000.).empty());
  }

  SECTION("get_deepest_phase_at_T switches phase at the critical temperature") {
    const auto below = pf.get_deepest_phase_at_T(TC - 2.);
    const auto above = pf.get_deepest_phase_at_T(TC + 2.);
    CHECK(below.T.front() == 0.);
    CHECK(above.T.back() == Approx(1000.));
  }

  SECTION("get_deepest_phase_at_T throws where there is no phase") {
    CHECK_THROWS_AS(pf.get_deepest_phase_at_T(2000.), std::runtime_error);
  }

  SECTION("Injected phases replace the traced ones") {
    const auto T = fixtures::temperature_grid(10., 20., 5);
    pf.set_phases({fixtures::make_phase(7, T, [](double) { return 0.; })});
    REQUIRE(pf.get_phases().size() == 1);
    CHECK(pf.get_phases()[0].key == 7);
    CHECK(pf.get_phases_at_T(15.).size() == 1);
    CHECK(pf.get_phases_at_T(25.).empty());
  }

  SECTION("Phase::contains_t is inclusive") {
    const auto phase = fixtures::make_phase(0, fixtures::temperature_grid(10., 20., 3), [](double) { return 0.; });
    CHECK(phase.contains_t(10.));
    CHECK(phase.contains_t(20.));
    CHECK(phase.contains_t(15.));
    CHECK_FALSE(phase.contains_t(9.999));
    CHECK_FALSE(phase.contains_t(20.001));
  }
}

TEST_CASE("PhaseFinder minimisation", "[PhaseFinder][1DTestModel]") {

  LOGGER(fatal);

  EffectivePotential::OneDimModel model;
  TestPhaseFinder pf(model);
  pf.set_seed(1);

  SECTION("find_minima_at_t finds the analytic broken minimum at T = 0") {
    const auto minima = pf.find_minima_at_t(0.);
    const auto deepest = pf.get_deepest_minima(minima, 0.);
    CHECK(deepest.x[0] == Approx(fixtures::one_dim_broken_minimum(model, 0.)).epsilon(1e-3));
    CHECK(deepest.t == 0.);
    CHECK(deepest.potential == Approx(model.V(deepest.x, 0.)).epsilon(1e-12));
    // Duplicates are removed
    for (size_t i = 0; i < minima.size(); ++i) {
      for (size_t j = i + 1; j < minima.size(); ++j) {
        CHECK_FALSE(pf.identical_within_tol(minima[i].x, minima[j].x));
      }
    }
  }

  SECTION("At high temperature the origin is the unique minimum") {
    const auto minima = pf.find_minima_at_t(1000.);
    CHECK(pf.origin_unique_minima(minima));
    CHECK(pf.get_minima_descriptor(minima, 1000.) == PhaseTracer::ORIGIN);
  }

  SECTION("dx_min_dt matches the analytic derivative of the minimum") {
    const double T = 40.;
    const double phi = fixtures::one_dim_broken_minimum(model, T);
    const double analytic = -4. * model.get_c() * T * phi /
                            (2. * (model.get_c() * T * T - model.get_m2()) + 6. * model.get_kappa() * phi + 12. * model.get_lambda() * phi * phi);
    CHECK(pf.dx_min_dt(vec({phi}), T)[0] == Approx(analytic).epsilon(1e-10));
    // and agrees with a finite difference of the analytic minimum
    const double h = 1e-4;
    const double fd = (fixtures::one_dim_broken_minimum(model, T + h) - fixtures::one_dim_broken_minimum(model, T - h)) / (2. * h);
    CHECK(pf.dx_min_dt(vec({phi}), T)[0] == Approx(fd).epsilon(1e-6));
  }
}

TEST_CASE("PhaseFinder helpers on hand-made inputs", "[PhaseFinder]") {

  LOGGER(fatal);

  EffectivePotential::OneDimModel model_1d;
  EffectivePotential::TwoDimModel model_2d;
  TestPhaseFinder pf_1d(model_1d);
  TestPhaseFinder pf_2d(model_2d);

  SECTION("symmetric_partners applies the model symmetries") {
    CHECK(pf_1d.symmetric_partners(vec({3.})).size() == 1);
    const auto partners = pf_2d.symmetric_partners(vec({1., 2.}));
    REQUIRE(partners.size() == 2);
    CHECK(partners[0] == vec({1., 2.}));
    CHECK(partners[1] == vec({-1., -2.}));
  }

  SECTION("identical_within_tol uses symmetric partners and the tolerances") {
    CHECK(pf_2d.identical_within_tol(vec({100., 200.}), vec({-100., -200.})));
    CHECK_FALSE(pf_2d.identical_within_tol(vec({100., 200.}), vec({100., -200.})));
    // Default tolerance is 1 + 1e-3 |x|
    CHECK(pf_1d.identical_within_tol(vec({0.}), vec({0.9})));
    CHECK_FALSE(pf_1d.identical_within_tol(vec({0.}), vec({1.1})));
    CHECK(pf_1d.identical_within_tol(vec({1000.}), vec({1001.9})));
    pf_1d.set_x_abs_identical(0.1);
    CHECK_FALSE(pf_1d.identical_within_tol(vec({0.}), vec({0.9})));
  }

  SECTION("jump uses the absolute and relative thresholds") {
    // Default threshold is 0.5 + 1e-2 max(|a|, |b|)
    CHECK_FALSE(pf_1d.jump(vec({0.}), vec({0.4})));
    CHECK(pf_1d.jump(vec({0.}), vec({0.6})));
    CHECK_FALSE(pf_1d.jump(vec({100.}), vec({101.4})));
    CHECK(pf_1d.jump(vec({100.}), vec({101.6})));
  }

  SECTION("Minima descriptors") {
    const PhaseTracer::Point origin{vec({0.}), 0., 0.};
    const PhaseTracer::Point broken{vec({246.}), -10., 0.};
    const PhaseTracer::Point other{vec({100.}), -5., 0.};

    CHECK(pf_1d.get_minima_descriptor(origin) == PhaseTracer::ORIGIN);
    // Without electroweak scalars every non-origin minimum is consistent
    CHECK(pf_1d.get_minima_descriptor(other) == PhaseTracer::CONSISTENT_VACUUM);
    pf_1d.set_n_ew_scalars(1);
    CHECK(pf_1d.get_minima_descriptor(broken) == PhaseTracer::CONSISTENT_VACUUM);
    CHECK(pf_1d.get_minima_descriptor(other) == PhaseTracer::OTHER);

    const auto deepest = pf_1d.get_deepest_minima({origin, other, broken}, 0.);
    CHECK(deepest.x == broken.x);
    CHECK(pf_1d.get_minima_descriptor({origin, other, broken}, 0.) == PhaseTracer::CONSISTENT_VACUUM);
    CHECK(pf_1d.origin_unique_minima({origin, origin}));
    CHECK_FALSE(pf_1d.origin_unique_minima({origin, other}));
  }

  SECTION("Hessian helpers") {
    const auto x = vec({0., 0.});
    Eigen::MatrixXd positive(2, 2);
    positive << 2., 0., 0., 3.;
    Eigen::MatrixXd indefinite(2, 2);
    indefinite << 2., 0., 0., -3.;
    CHECK(pf_2d.hessian_positive_definite(positive, x, 0.));
    CHECK_FALSE(pf_2d.hessian_positive_definite(indefinite, x, 0.));

    const auto mode = pf_2d.lowest_hessian_mode(indefinite);
    CHECK(mode.first == Approx(-3.));
    CHECK(std::abs(mode.second[1]) == Approx(1.));
    CHECK(mode.second[0] == Approx(0.).margin(1e-12));

    // Singular relative to the zero-temperature Hessian at the same point, |d2V/dphi2| = 200 at phi = 50
    Eigen::MatrixXd tiny(1, 1);
    tiny << 1e-6;
    Eigen::MatrixXd large(1, 1);
    large << 100.;
    CHECK(pf_1d.hessian_singular(tiny, vec({50.}), 10.));
    CHECK_FALSE(pf_1d.hessian_singular(large, vec({50.}), 10.));
  }

  SECTION("out_of_bounds checks every field") {
    CHECK_FALSE(pf_2d.out_of_bounds(vec({0., 0.})));
    CHECK(pf_2d.out_of_bounds(vec({0., 5000.})));
    CHECK(pf_2d.out_of_bounds(vec({0., -5000.})));
    CHECK(pf_2d.out_of_bounds(vec({5000., 0.})));
    // Bounds are exclusive
    CHECK(pf_2d.out_of_bounds(vec({0., 1600.})));
    pf_2d.set_lower_bounds({-1.});
    CHECK_THROWS_AS(pf_2d.out_of_bounds(vec({0., 0.})), std::invalid_argument);
  }

  SECTION("generate_test_points") {
    pf_2d.set_n_test_points(20);
    pf_2d.set_guess_points({vec({1., 2.}), vec({3., 4.})});
    pf_2d.set_seed(1);
    const auto points = pf_2d.generate_test_points();
    REQUIRE(points.size() == 20);
    CHECK(points[0] == vec({1., 2.}));
    CHECK(points[1] == vec({3., 4.}));
    for (const auto &p : points) {
      CHECK_FALSE(pf_2d.out_of_bounds(p));
    }
    pf_2d.set_seed(1);
    CHECK(pf_2d.generate_test_points() == points);

    // More guesses than test points: all guesses are kept
    pf_2d.set_n_test_points(1);
    CHECK(pf_2d.generate_test_points().size() == 2);
  }

  SECTION("redundant compares the shared endpoints") {
    const auto T = fixtures::temperature_grid(10., 20., 5);
    const auto a = fixtures::make_phase(0, T, [](double) { return 0.; }, 30.);
    const auto b = fixtures::make_phase(1, T, [](double) { return 0.; }, 30.);
    const auto c = fixtures::make_phase(2, T, [](double) { return 0.; }, 60.);
    const auto disjoint = fixtures::make_phase(3, fixtures::temperature_grid(30., 40., 5), [](double) { return 0.; }, 30.);
    CHECK(pf_1d.redundant(a, b) == std::make_tuple(true, true));
    CHECK(pf_1d.redundant(a, c) == std::make_tuple(false, false));
    CHECK(pf_1d.redundant(a, disjoint) == std::make_tuple(false, false));
  }

  SECTION("PhaseMerge ordering and printing") {
    const PhaseTracer::PhaseMerge low{0, 1, 10.};
    const PhaseTracer::PhaseMerge high{0, 1, 20.};
    CHECK(low < high);
    CHECK(high > low);
    PhaseTracer::PhaseMerge rejected{2, 3, 5.};
    rejected.rejected = true;
    std::ostringstream o;
    o << rejected;
    CHECK(o.str() == "[REJECTED] Merge phases 2 -> 3 at T = 5");
  }
}

TEST_CASE("PhaseFinder input validation", "[PhaseFinder][1DTestModel]") {

  LOGGER(fatal);

  EffectivePotential::OneDimModel model;
  PhaseTracer::PhaseFinder pf(model);
  pf.set_seed(1);

  SECTION("Guesses with the wrong number of fields") {
    pf.set_guess_points({Eigen::VectorXd::Zero(3)});
    CHECK_THROWS_AS(pf.find_phases(), std::invalid_argument);
  }

  SECTION("Only the origin at t_low") {
    pf.set_t_low(70.);
    CHECK_THROWS_WITH(pf.find_phases(), "No minimum lower than the origin at t_low");
  }

  SECTION("Deepest minimum at t_low is not the electroweak VEV") {
    pf.set_n_ew_scalars(1);
    CHECK_THROWS_WITH(pf.find_phases(), "The deepest minimum at t_low is not the electroweak VEV");
  }

  SECTION("A minimum other than the origin at t_high") {
    pf.set_t_high(50.);
    CHECK_THROWS_WITH(pf.find_phases(), "Found minimum other than the origin at T = t_high");
  }

  SECTION("Tracing exceeds the maximum number of iterations") {
    pf.set_trace_max_iter(1);
    CHECK_THROWS_AS(pf.find_phases(), std::runtime_error);
  }
}

TEST_CASE("PhaseFinder printing", "[PhaseFinder][1DTestModel]") {

  LOGGER(fatal);

  SECTION("phase_end_descriptor names") {
    auto name = [](PhaseTracer::phase_end_descriptor d) {
      std::ostringstream o;
      o << d;
      return o.str();
    };
    CHECK(name(PhaseTracer::REACHED_T_STOP) == "Reached tstop");
    CHECK(name(PhaseTracer::FORBIDDEN_OR_BOUNDS) == "Reached forbidden or out of bounds region");
    CHECK(name(PhaseTracer::HESSIAN_SINGULAR) == "Hessian was singular");
    CHECK(name(PhaseTracer::HESSIAN_NOT_POSITIVE_DEFINITE) == "Hessian was not positive definite");
    CHECK(name(PhaseTracer::JUMP_INDICATED_END) == "Jump in fields indicated end of phase");
    CHECK_THROWS_AS(name(static_cast<PhaseTracer::phase_end_descriptor>(99)), std::runtime_error);
  }

  SECTION("PhaseFinder summary") {
    EffectivePotential::OneDimModel model;
    const auto pf = fixtures::found_phases(model);
    std::ostringstream o;
    o << pf;
    CHECK(o.str().rfind("found 2 phases\n", 0) == 0);
    CHECK(o.str().find("=== phase key = 0 ===") != std::string::npos);
    CHECK(o.str().find("=== phase key = 1 ===") != std::string::npos);
  }

  SECTION("Vectors print without trailing separators") {
    std::ostringstream empty, values;
    PhaseTracer::operator<<(empty, std::vector<double>{});
    PhaseTracer::operator<<(values, std::vector<bool>{true, false});
    CHECK(empty.str() == "[]");
    CHECK(values.str() == "[true, false]");
  }
}
