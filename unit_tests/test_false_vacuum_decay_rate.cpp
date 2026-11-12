#include <cmath>
#include <stdexcept>
#include <vector>

#include "catch/catch.hpp"
#include "fixtures.hpp"
#include "false_vacuum_decay_rate.hpp"
#include "logger.hpp"

namespace {

/** Spline nodes of a decay rate, where its splines reproduce the computed data */
std::vector<double> nodes(const PhaseTracer::FalseVacuumDecayRate &dr) {
  return fixtures::temperature_grid(dr.get_t_min(), dr.get_t_max(), dr.get_spline_evaluations());
}

/** Below this, log(Gamma) is clamped to -700 */
constexpr double log_gamma_floor = -700.;

} // namespace

TEST_CASE("FalseVacuumDecayRate for the one-dimensional model", "[FalseVacuumDecayRate][1DTestModel]") {

  LOGGER(fatal);

  fixtures::Pipeline1D p;
  const auto &t = p.transition();
  PhaseTracer::FalseVacuumDecayRate dr(t, p.ac);

  SECTION("Temperature range comes from the transition") {
    CHECK(dr.get_t_max() == t.TC);
    CHECK(dr.get_t_min() == (t.has_window() ? t.T_window_low : t.false_phase.T.front()));
    CHECK_FALSE(dr.is_calculated());
  }

  dr.calculate();
  REQUIRE(dr.is_calculated());

  SECTION("Action at the nodes equals the bounce action") {
    // The node at TC has an infinite action and is dropped
    const auto T = nodes(dr);
    for (size_t i = 0; i + 1 < T.size(); i += 7) {
      INFO("T = " << T[i]);
      CHECK(dr.get_action(T[i]) == Approx(p.ac.get_action(t.true_phase, t.false_phase, T[i])).epsilon(1e-10));
    }
  }

  SECTION("Gamma = A exp(-S/T) with the default prefactor A = T^4 (S / 2 pi T)^(3/2)") {
    int checked = 0;
    for (const double T : nodes(dr)) {
      if (T >= dr.get_t_max()) {
        continue;
      }
      const double S_on_T = dr.get_action(T) / T;
      const double A = std::pow(T, 4) * std::pow(S_on_T / (2. * M_PI), 1.5);
      CHECK(dr.get_prefactor(T) == Approx(A).epsilon(1e-10));
      if (std::log(A) - S_on_T > log_gamma_floor) {
        CHECK(dr.get_gamma(T) == Approx(A * std::exp(-S_on_T)).epsilon(1e-8));
        ++checked;
      } else {
        CHECK(std::log(dr.get_gamma(T)) == Approx(log_gamma_floor));
      }
    }
    CHECK(checked > 5);
  }

  SECTION("Derivatives of S/T are consistent with the action spline") {
    const double h = 1e-4;
    for (const double T : {36., 42., 50., 56.}) {
      INFO("T = " << T);
      const double fd = (dr.get_action(T + h) / (T + h) - dr.get_action(T - h) / (T - h)) / (2. * h);
      CHECK(dr.get_action_deriv(T) == Approx(fd).epsilon(1e-6));
      const double fd2 = (dr.get_action_deriv(T + h) - dr.get_action_deriv(T - h)) / (2. * h);
      CHECK(dr.get_action_double_deriv(T) == Approx(fd2).epsilon(1e-4));
      // S/T falls as the universe cools
      CHECK(dr.get_action_deriv(T) > 0.);
    }
  }

  SECTION("Interpolated action agrees with a direct calculation between nodes") {
    const auto T = nodes(dr);
    const double T_mid = 0.5 * (T[10] + T[11]);
    CHECK(dr.get_action(T_mid) == Approx(p.ac.get_action(t.true_phase, t.false_phase, T_mid)).epsilon(1e-4));
  }

  SECTION("Bubble profile is available in range only") {
    const auto profile = dr.get_bubble_profile(45.);
    CHECK(profile.R.size() > 2);
    CHECK_THROWS_AS(dr.get_bubble_profile(dr.get_t_max() + 1.), std::out_of_range);
    CHECK_THROWS_AS(dr.get_bubble_profile(dr.get_t_min() - 1.), std::out_of_range);
  }

  SECTION("write produces a header and the requested rows") {
    const auto path = fixtures::temp_path("decay_rate.csv");
    dr.write(path, 25);
    CHECK(fixtures::count_lines(path) >= 25);
  }
}

TEST_CASE("FalseVacuumDecayRate with custom prefactors", "[FalseVacuumDecayRate][1DTestModel]") {

  LOGGER(fatal);

  fixtures::Pipeline1D p;
  const auto &t = p.transition();

  PhaseTracer::FalseVacuumDecayRate reference(t, p.ac);
  reference.calculate();

  SECTION("Scaling the prefactor scales Gamma and leaves the action unchanged") {
    const double c = 1.1;
    const auto base = PhaseTracer::FalseVacuumDecayRate::default_decay_rate_prefactor();
    PhaseTracer::FalseVacuumDecayRate scaled(t, p.ac);
    scaled.set_prefactor_function([&](double T, double S_on_T, const PhaseTracer::ActionResult &b) { return c * base(T, S_on_T, b); });
    scaled.calculate();
    // The Akima spline of log(Gamma) is unchanged by a constant shift, so this holds between nodes too
    for (const double T : {35., 38.5, 41., 44.2}) {
      INFO("T = " << T);
      REQUIRE(std::log(reference.get_gamma(T)) > log_gamma_floor + 10.);
      CHECK(scaled.get_gamma(T) == Approx(c * reference.get_gamma(T)).epsilon(1e-10));
      CHECK(scaled.get_prefactor(T) == Approx(c * reference.get_prefactor(T)).epsilon(1e-10));
      CHECK(scaled.get_action(T) == Approx(reference.get_action(T)).epsilon(1e-12));
    }
  }

  SECTION("A prefactor C exp(S/T) gives a constant decay rate") {
    // Points where exp(S/T) overflows are rejected, so Gamma = C on the remaining range
    const double C = 1e3;
    PhaseTracer::FalseVacuumDecayRate constant(t, p.ac);
    constant.set_prefactor_function([&](double, double S_on_T, const PhaseTracer::ActionResult &) { return C * std::exp(S_on_T); });
    constant.calculate();
    for (const double T : {34., 37., 40.5, 44.}) {
      CHECK(constant.get_gamma(T) == Approx(C).epsilon(1e-10));
    }
  }

  SECTION("Prefactor function round trip") {
    PhaseTracer::FalseVacuumDecayRate dr(t, p.ac);
    const PhaseTracer::ActionResult bounce;
    CHECK(dr.decay_rate_prefactor(50., 20., bounce) ==
          Approx(std::pow(50., 4) * std::pow(20. / (2. * M_PI), 1.5)));
    dr.set_prefactor_function([](double, double, const PhaseTracer::ActionResult &) { return 7.; });
    CHECK(dr.decay_rate_prefactor(50., 20., bounce) == 7.);
    CHECK(dr.get_prefactor_function()(1., 2., bounce) == 7.);
  }

  SECTION("A non-positive prefactor everywhere leaves too few points") {
    PhaseTracer::FalseVacuumDecayRate dr(t, p.ac);
    dr.set_prefactor_function([](double, double, const PhaseTracer::ActionResult &) { return -1.; });
    CHECK_THROWS_AS(dr.calculate(), std::runtime_error);
    CHECK_FALSE(dr.is_calculated());
  }
}

TEST_CASE("FalseVacuumDecayRate smoothing and Laurent tail", "[FalseVacuumDecayRate][1DTestModel]") {

  LOGGER(fatal);

  fixtures::Pipeline1D p;
  const auto &t = p.transition();

  PhaseTracer::FalseVacuumDecayRate reference(t, p.ac);
  reference.calculate();

  SECTION("The Laurent tail agrees with the spline away from TC") {
    PhaseTracer::FalseVacuumDecayRate tail(t, p.ac);
    tail.set_laurent_tail(true);
    tail.calculate();
    for (const double T : {36., 42., 50.}) {
      CHECK(tail.get_action(T) == Approx(reference.get_action(T)).epsilon(1e-4));
    }
    // and stays finite and growing up to TC
    const double T_near = tail.get_t_max() - 1e-3;
    CHECK(std::isfinite(tail.get_action(T_near)));
    CHECK(tail.get_action(T_near) > tail.get_action(tail.get_t_max() - 0.5));
  }

  SECTION("Light smoothing preserves a smooth action") {
    PhaseTracer::FalseVacuumDecayRate smoothed(t, p.ac);
    smoothed.set_smoothing_window(5);
    smoothed.set_smoothing_order(3);
    smoothed.calculate();
    for (const double T : {38., 45., 52.}) {
      CHECK(smoothed.get_action(T) == Approx(reference.get_action(T)).epsilon(1e-2));
    }
  }

  SECTION("Invalid smoothing settings throw") {
    PhaseTracer::FalseVacuumDecayRate even(t, p.ac);
    even.set_smoothing_window(4);
    CHECK_THROWS_AS(even.calculate(), std::invalid_argument);

    PhaseTracer::FalseVacuumDecayRate high_order(t, p.ac);
    high_order.set_smoothing_window(5);
    high_order.set_smoothing_order(5);
    CHECK_THROWS_AS(high_order.calculate(), std::invalid_argument);
  }
}

TEST_CASE("FalseVacuumDecayRate input validation", "[FalseVacuumDecayRate][1DTestModel]") {

  LOGGER(fatal);

  fixtures::Pipeline1D p;
  PhaseTracer::FalseVacuumDecayRate dr(p.transition(), p.ac);

  SECTION("Getters before calculate() throw") {
    CHECK_THROWS_AS(dr.get_action(45.), std::logic_error);
    CHECK_THROWS_AS(dr.get_action_deriv(45.), std::logic_error);
    CHECK_THROWS_AS(dr.get_action_double_deriv(45.), std::logic_error);
    CHECK_THROWS_AS(dr.get_gamma(45.), std::logic_error);
    CHECK_THROWS_AS(dr.get_prefactor(45.), std::logic_error);
    CHECK_THROWS_AS(dr.write(fixtures::temp_path("decay_rate_uncalculated.csv")), std::logic_error);
  }

  SECTION("Fewer than two spline evaluations throw") {
    dr.set_spline_evaluations(1);
    CHECK_THROWS_AS(dr.calculate(), std::runtime_error);
    CHECK_FALSE(dr.is_calculated());
  }
}
