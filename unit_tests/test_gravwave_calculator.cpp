#include <algorithm>
#include <iterator>
#include <cmath>
#include <memory>
#include <set>
#include <stdexcept>
#include <tuple>

#include "catch/catch.hpp"
#include "models/1D_test_model.hpp"
#include "models/2D_test_model.hpp"
#include "models/Z2_scalar_singlet_model.hpp"
#include "models/xSM_MSbar.hpp"
#include "phase_finder.hpp"
#include "transition_finder.hpp"
#include "action_calculator.hpp"
#include "thermo_finder.hpp"
#include "detector.hpp"
#include "gravwave_calculator.hpp"
#include "hydrodynamics.hpp"
#include "scale.hpp"
#include "logger.hpp"
#include "fixtures.hpp"

TEST_CASE("Compute gravitational wave spectrum for a one-dimensional model", "[GravWaveCalculator][1DTestModel]") {

  LOGGER(fatal);

  fixtures::Pipeline1D p;
  auto tm = p.make_thermo();

  PhaseTracer::GravWaveCalculator gc(tm);
  gc.set_min_frequency(1e-5);
  gc.set_max_frequency(1e0);
  gc.calc_spectrums();
  const auto &spec = gc.get_spectrums();

  const double rel_tol = 1.e-3;

  // Precondition for the indexing in every section below
  REQUIRE(spec.size() == 1);

  SECTION("The spectrum is built from the percolation milestone") {
    const auto &perc = tm.get_thermal_parameters()[0].percolation;
    CHECK(spec[0].Tref == perc.temperature);
    CHECK(spec[0].Treh == perc.reheating_temperature);
    CHECK(spec[0].vw == perc.vw);
    CHECK(spec[0].beta_H == perc.betaH_eff);
    CHECK(spec[0].cs == perc.cs_plus);
  }

  SECTION("Check value of spectra") {
    REQUIRE(spec[0].peak_frequency == Approx(0.18134978).epsilon(rel_tol));
    REQUIRE(spec[0].peak_amplitude == Approx(5.2233389e-20).epsilon(rel_tol));
    REQUIRE(spec[0].snr_for("LISA").snr == Approx(7.0594565e-8).epsilon(rel_tol));
    REQUIRE(spec[0].snr_for("BBO").snr == Approx(0.013930698).epsilon(rel_tol));
    REQUIRE(spec[0].snr_for("DECIGO").snr == Approx(0.001881534).epsilon(rel_tol));
  }
}

TEST_CASE("Compute gravitational wave spectrum for a two-dimensional model", "[GravWaveCalculator][2DTestModel]") {

  LOGGER(fatal);

  EffectivePotential::TwoDimModel model;

  PhaseTracer::PhaseFinder pf(model);
  pf.set_seed(1);
  pf.find_phases();

  PhaseTracer::TransitionFinder tf(pf);
  tf.find_transitions();
  auto transitions = tf.get_transitions();

  PhaseTracer::ActionCalculator ac(pf);
  ac.set_action_calculator(PhaseTracer::ActionMethod::PathDeformation);
  ac.set_PD_xtol(1e-10);
  ac.set_PD_phitol(1e-10);

  PhaseTracer::ThermoFinder tm(tf, ac);
  tm.set_eos_background_dof(100);
  tm.find_thermal_parameters();

  PhaseTracer::GravWaveCalculator gc(tm);
  gc.set_min_frequency(1e-5);
  gc.set_max_frequency(1e0);
  gc.calc_spectrums();
  auto spec = gc.get_spectrums();

  const double rel_tol = 1.e-3;

  // Precondition for the indexing in every section below
  REQUIRE(spec.size() == 1);

  SECTION("Check value of spectra") {
    REQUIRE(spec[0].peak_frequency == Approx(0.0140053).epsilon(rel_tol));
    REQUIRE(spec[0].peak_amplitude == Approx(8.20532e-15).epsilon(rel_tol));
    REQUIRE(spec[0].snr_for("LISA").snr == Approx(0.250651).epsilon(rel_tol));
    REQUIRE(spec[0].snr_for("Taiji").snr == Approx(0.707571).epsilon(rel_tol));
    REQUIRE(spec[0].snr_for("BBO").snr == Approx(8.84691).epsilon(rel_tol));
    REQUIRE(spec[0].snr_for("DECIGO").snr == Approx(3.21557).epsilon(rel_tol));
  }

  SECTION("Check LISA and NANOGrav_15 SNR bands") {
    REQUIRE(spec[0].snr_for("LISA").f_min == Approx(1e-05).epsilon(rel_tol));
    REQUIRE(spec[0].snr_for("LISA").f_max == Approx(1).epsilon(rel_tol));
    REQUIRE(spec[0].snr_for("LISA").band_covered == true);

    REQUIRE(spec[0].snr_for("NANOGrav_15").f_min == Approx(2.11254e-09).epsilon(rel_tol));
    REQUIRE(spec[0].snr_for("NANOGrav_15").f_max == Approx(7.71605e-07).epsilon(rel_tol));
    REQUIRE(spec[0].snr_for("NANOGrav_15").band_covered == true);
  }

  SECTION("Check detection") {
    // BBO SNR (8.85) is below its threshold of 10
    REQUIRE(spec[0].snr_for("BBO").detected == false);
  }
}

TEST_CASE("GW fit formulas do not depend on the energy unit", "[GravWaveCalculator]") {

  LOGGER(fatal);

  fixtures::ScaleGuard guard;

  EffectivePotential::OneDimModel model;
  PhaseTracer::PhaseFinder pf(model);
  PhaseTracer::ActionCalculator ac(pf);
  PhaseTracer::TransitionFinder tf(pf);
  PhaseTracer::ThermoFinder tm(tf, ac);
  PhaseTracer::GravWaveCalculator gw(tm);

  const double alpha = 0.1;
  const double beta_H = 100.;
  const double vw = 0.7;
  const double cs = 1. / std::sqrt(3.);
  const double g_eff = 100.;
  const double h_eff = 100.;

  for (const bool legacy : {true, false}) {
    gw.set_use_legacy_gw_methods(legacy);
    // 0.05 GeV is below the 10 GeV bubble-collision threshold and 50 GeV is above it
    for (const double T_GeV : {0.05, 50.}) {
      for (const double f : {1e-5, 1e-3, 1e-1}) {
        PhaseTracer::scale = PhaseTracer::Scale::GEV;
        const double omega_GeV = gw.fit_omega(f, alpha, beta_H, T_GeV, T_GeV, vw, cs, g_eff, h_eff);
        PhaseTracer::scale = PhaseTracer::Scale::MEV;
        const double T_MeV = 1e3 * T_GeV;
        const double omega_MeV = gw.fit_omega(f, alpha, beta_H, T_MeV, T_MeV, vw, cs, g_eff, h_eff);
        CHECK(omega_GeV > 0.);
        CHECK(omega_MeV == Approx(omega_GeV).epsilon(1e-12));
      }
    }
  }
}

TEST_CASE("SNR is computed for every detector the calculator owns", "[Detector]") {

  LOGGER(fatal);

  EffectivePotential::OneDimModel model;
  PhaseTracer::PhaseFinder pf(model);
  PhaseTracer::ActionCalculator ac(pf);
  PhaseTracer::TransitionFinder tf(pf);
  PhaseTracer::ThermoFinder tm(tf, ac);
  PhaseTracer::GravWaveCalculator gw(tm);

  const auto &dets = gw.get_detectors();
  const double year = 365.25 * 86400;

  /* A broad bump in ln f, peaked at 1 mHz but still sizeable in the PTA band */
  auto omega = [](double f) {
    const double x = std::log(f / 1e-3) / 8.;
    return 1e-10 * std::exp(-0.5 * x * x);
  };
  auto tabulate = [&omega](double f_lo, double f_hi, int n, std::vector<double> &fs, std::vector<double> &os) {
    fs.resize(n);
    os.resize(n);
    for (int ii = 0; ii < n; ii++) {
      fs[ii] = f_lo * std::pow(f_hi / f_lo, static_cast<double>(ii) / (n - 1));
      os[ii] = omega(fs[ii]);
    }
  };

  SECTION("Detector list") {
    REQUIRE(dets.size() == 11);
    CHECK(dets[0]->name() == "LISA");
    CHECK(dets[1]->name() == "Taiji");
    std::set<std::string> names;
    for (const auto &d : dets) {
      names.insert(d->name());
      CHECK_NOTHROW(PhaseTracer::check_detector(*d));
    }
    CHECK(names.size() == dets.size());
  }

  SECTION("Space-based detector constants") {
    const PhaseTracer::B_DECIGO b_decigo;
    CHECK(b_decigo.threshold() == 8.);
    CHECK(b_decigo.ndet() == 1.);
    CHECK(b_decigo.T_obs() == 4.);
    CHECK(b_decigo.f_min() == 1e-2);
    CHECK(b_decigo.f_max() == 1e2);
    const PhaseTracer::BBO bbo;
    CHECK(bbo.ndet() == 2.);
    CHECK(bbo.f_min() == 1e-3);
    const PhaseTracer::DECIGO decigo;
    CHECK(decigo.ndet() == 2.);
    // The six-argument RCL constructor sets f* = c / (2 pi L)
    const PhaseTracer::RCL taiji(3e9, 8e-12, 3e-15, 10, 3, "Taiji");
    const PhaseTracer::RCL taiji_fstar(3e9, 2.99792458e8 / (2. * M_PI * 3e9), 8e-12, 3e-15, 10, 3, "Taiji");
    for (const double f : {1e-4, 1e-3, 1e-2}) {
      CHECK(taiji.omega_noise(f) == Approx(taiji_fstar.omega_noise(f)).epsilon(1e-12));
    }
    CHECK(taiji.f_min() == 1e-5);
    CHECK(taiji.f_max() == 1.);
    CHECK(taiji.T_obs() == 3.);
  }

  SECTION("PTA band") {
    const PhaseTracer::PTA pta(34, 18, 10, 1e-6, 10, "EPTA");
    CHECK(pta.f_min() == Approx(1. / (18 * year)));
    CHECK(pta.f_max() == Approx(1. / (10 * 86400.)));
    CHECK(pta.threshold() == 10.);
    /* Omega_n grows as f^5 */
    CHECK(pta.omega_noise(2e-8) / pta.omega_noise(1e-8) == Approx(32.));
  }

  SECTION("SNR integral matches a direct calculation") {
    std::vector<double> fs, os;
    tabulate(1e-10, 1e3, 4001, fs, os);
    const auto results = gw.get_SNR_tabulated(fs, os);
    REQUIRE(results.size() == dets.size());

    for (size_t jj = 0; jj < dets.size(); jj++) {
      const auto &d = *dets[jj];
      const auto &r = results[jj];
      /* Trapezoid in ln f on a much finer grid over the part of the band the grid covers. Steep
         integrands (a PTA's falls like f^-9) are dominated by the lowest in-band grid point */
      const double f_lo = *std::find_if(fs.begin(), fs.end(), [&d](double f) { return f >= d.f_min() * (1 - 1e-9); });
      const double f_hi = *std::find_if(fs.rbegin(), fs.rend(), [&d](double f) { return f <= d.f_max() * (1 + 1e-9); });
      const int n = 200001;
      const double du = std::log(f_hi / f_lo) / (n - 1);
      double integral = 0.;
      for (int ii = 0; ii < n; ii++) {
        const double f = f_lo * std::exp(ii * du);
        const double g = f * std::pow(omega(f) / d.omega_noise(f), 2);
        integral += (ii == 0 || ii == n - 1 ? 0.5 : 1.) * g * du;
      }
      CHECK(r.detector == d.name());
      CHECK(r.snr > 0.);
      CHECK(r.snr == Approx(std::sqrt(d.ndet() * integral * d.T_obs() * year)).epsilon(1e-4));
      CHECK(r.threshold == d.threshold());
      CHECK(r.T_obs == d.T_obs());
      CHECK(r.f_min == d.f_min());
      CHECK(r.f_max == d.f_max());
      CHECK(r.band_covered);
      CHECK(r.detected == (r.snr >= r.threshold));
      CHECK(r.noise.empty());
    }
  }

  SECTION("Band coverage") {
    std::vector<double> fs, os;
    tabulate(1e-4, 1e-2, 201, fs, os);
    for (const auto &r : gw.get_SNR_tabulated(fs, os)) {
      CHECK_FALSE(r.band_covered);
      if (r.f_max < fs.front() || r.f_min >= fs.back()) {
        CHECK(r.snr == 0.);  // fewer than two grid points lie in the band, e.g. a PTA or B_DECIGO
      } else {
        CHECK(r.snr > 0.);
      }
    }

    /* Entirely above every band: no in-band points */
    tabulate(1e3, 1e4, 11, fs, os);
    for (const auto &r : gw.get_SNR_tabulated(fs, os)) {
      CHECK(r.snr == 0.);
      CHECK_FALSE(r.detected);
    }
  }

  SECTION("check_detector rejects unphysical detectors") {
    struct Configurable : PhaseTracer::Detector {
      std::string name_ = "test";
      double threshold_ = 10., t_obs_ = 1., f_min_ = 1e-3, f_max_ = 1e-1, noise_ = 1e-10;
      std::string name() const override { return name_; }
      double omega_noise(double) const override { return noise_; }
      double threshold() const override { return threshold_; }
      double T_obs() const override { return t_obs_; }
      double f_min() const override { return f_min_; }
      double f_max() const override { return f_max_; }
    };
    CHECK_NOTHROW(PhaseTracer::check_detector(Configurable()));
    Configurable no_name;
    no_name.name_ = "";
    CHECK_THROWS_AS(PhaseTracer::check_detector(no_name), std::invalid_argument);
    Configurable bad_threshold;
    bad_threshold.threshold_ = 0.;
    CHECK_THROWS_AS(PhaseTracer::check_detector(bad_threshold), std::invalid_argument);
    Configurable bad_time;
    bad_time.t_obs_ = 0.;
    CHECK_THROWS_AS(PhaseTracer::check_detector(bad_time), std::invalid_argument);
    Configurable bad_band;
    bad_band.f_min_ = 1.;
    bad_band.f_max_ = 1e-5;
    CHECK_THROWS_AS(PhaseTracer::check_detector(bad_band), std::invalid_argument);
    Configurable bad_noise;
    bad_noise.noise_ = 0.;
    CHECK_THROWS_AS(PhaseTracer::check_detector(bad_noise), std::invalid_argument);
    // A negative observation time gives a negative band
    CHECK_THROWS_AS(PhaseTracer::check_detector(PhaseTracer::PTA(34, -18, 10, 1e-6, 10, "bad")), std::invalid_argument);
  }

  SECTION("Spectra carry one result and noise curve per detector") {
    gw.set_vw(0.7);
    PhaseTracer::TransitionMilestone m{};
    m.status = PhaseTracer::MilestoneStatus::YES;
    m.temperature = 50.;
    m.reheating_temperature = 52.;
    m.alpha = 0.2;
    m.betaH_eff = 50.;
    m.cs_plus = 1. / std::sqrt(3.);
    m.vw = 0.7;
    m.g_eff = 106.75;
    m.h_eff = 106.75;

    const auto sp = gw.calc_spectrum(m);
    REQUIRE(sp.snr.size() == dets.size());
    for (size_t jj = 0; jj < dets.size(); jj++) {
      REQUIRE(sp.snr[jj].noise.size() == sp.frequency.size());
      CHECK(sp.snr[jj].noise[7] == dets[jj]->omega_noise(sp.frequency[7]));
    }
    CHECK(&sp.snr_for("Taiji") == &sp.snr[1]);
    CHECK_THROWS_AS(sp.snr_for("no such detector"), std::out_of_range);

    /* The spectrum's SNR uses the fit formulae over each detector's full band, so it matches get_SNR
       and is non-zero even in bands the frequency grid misses (e.g. the PTAs) */
    const auto s = gw.get_SNR(m);
    REQUIRE(s.size() == dets.size());
    for (size_t jj = 0; jj < dets.size(); jj++) {
      CHECK(sp.snr[jj].snr == Approx(s[jj].snr).epsilon(1e-12));
      CHECK(sp.snr[jj].snr > 0.);
      CHECK(sp.snr[jj].band_covered);
    }
    CHECK(s[0].snr == Approx(136.21548820870757).epsilon(1e-9));
    CHECK(s[1].snr == Approx(145.33402812584717).epsilon(1e-9));

    /* Summing two copies doubles Omega, and so doubles the SNR */
    const auto summed = gw.sum_spectrums({sp, sp});
    REQUIRE(summed.snr.size() == dets.size());
    for (size_t jj = 0; jj < dets.size(); jj++) {
      CHECK(summed.snr[jj].snr == Approx(2. * sp.snr[jj].snr).epsilon(1e-12));
    }
  }
}

namespace {

/** A GravWaveCalculator whose fit formulae can be called without running the pipeline */
struct FitHost {
  EffectivePotential::OneDimModel model;
  PhaseTracer::PhaseFinder pf{model};
  PhaseTracer::ActionCalculator ac{pf};
  PhaseTracer::TransitionFinder tf{pf};
  PhaseTracer::ThermoFinder tm{tf, ac};
  PhaseTracer::GravWaveCalculator gw{tm};
};

/** A hand-made percolation milestone well above the 10 GeV bubble-collision threshold */
PhaseTracer::TransitionMilestone test_milestone() {
  PhaseTracer::TransitionMilestone m(PhaseTracer::MilestoneType::PERCOLATION);
  m.status = PhaseTracer::MilestoneStatus::YES;
  m.temperature = 50.;
  m.reheating_temperature = 52.;
  m.alpha = 0.2;
  m.betaH_eff = 50.;
  m.cs_plus = 1. / std::sqrt(3.);
  m.vw = 0.7;
  m.g_eff = 106.75;
  m.h_eff = 106.75;
  return m;
}

constexpr double cs = 0.5773502691896258; // 1 / sqrt(3)

} // namespace

TEST_CASE("GW fit formula identities", "[GravWaveCalculator]") {

  LOGGER(fatal);

  FitHost h;
  auto &gw = h.gw;
  const double alpha = 0.2, beta = 50., g = 106.75;

  SECTION("fit_omega is the sum of its sources, with bubble collisions below 10 GeV only") {
    for (const double f : {1e-4, 1e-2, 1.}) {
      const double above = gw.fit_omega(f, alpha, beta, 50., 52., 0.7, cs, g, g);
      CHECK(above == Approx(gw.GW_sound_wave(f, alpha, beta, 50., 52., 0.7, cs, g, g) +
                            gw.GW_turbulence(f, alpha, beta, 50., 52., 0.7, cs, g, g))
                         .epsilon(1e-12));
      const double below = gw.fit_omega(f, alpha, beta, 5., 5.2, 0.7, cs, g, g);
      CHECK(below == Approx(gw.GW_sound_wave(f, alpha, beta, 5., 5.2, 0.7, cs, g, g) +
                            gw.GW_turbulence(f, alpha, beta, 5., 5.2, 0.7, cs, g, g) +
                            gw.GW_bubble_collision(f, alpha, beta, 5., 5.2, 0.7, cs, g, g))
                         .epsilon(1e-12));
    }
  }

  SECTION("The spectrum tabulates fit_omega on a descending logarithmic grid") {
    const auto m = test_milestone();
    gw.set_min_frequency(1e-5);
    gw.set_max_frequency(1.);
    gw.set_num_frequency(50);
    const auto sp = gw.calc_spectrum(m);
    REQUIRE(sp.frequency.size() == 50);
    CHECK(sp.frequency.front() == Approx(1.));
    CHECK(sp.frequency.back() == Approx(1e-5));
    for (size_t i = 0; i < sp.frequency.size(); ++i) {
      if (i > 0) {
        CHECK(sp.frequency[i] < sp.frequency[i - 1]);
      }
      CHECK(sp.total_amplitude[i] == Approx(gw.fit_omega(sp.frequency[i], m)).epsilon(1e-10));
      CHECK(sp.total_amplitude[i] == Approx(sp.sound_wave[i] + sp.turbulence[i] + sp.bubble_collision[i]).epsilon(1e-12));
    }
    double peak = 0.;
    for (const double o : sp.total_amplitude) {
      peak = std::max(peak, o);
    }
    CHECK(sp.peak_amplitude == peak);
  }

  SECTION("Spectra scale with the reheating temperature") {
    // Every peak frequency is proportional to the redshifted Hubble rate, which is linear in T_reh
    const double c = 3.;
    for (const double f : {1e-4, 1e-2, 1.}) {
      CHECK(gw.fit_omega(c * f, alpha, beta, 50., c * 52., 0.7, cs, g, g) ==
            Approx(gw.fit_omega(f, alpha, beta, 50., 52., 0.7, cs, g, g)).epsilon(1e-10));
    }
  }

  SECTION("The bubble collision spectrum scales with beta as 1/beta^2 at fixed f/f_peak") {
    const double c = 2.;
    for (const double f : {1e-4, 1e-2, 1.}) {
      CHECK(gw.GW_bubble_collision(c * f, alpha, c * beta, 5., 5.2, 0.7, cs, g, g) ==
            Approx(gw.GW_bubble_collision(f, alpha, beta, 5., 5.2, 0.7, cs, g, g) / (c * c)).epsilon(1e-10));
    }
  }

  SECTION("R*H uses the wall speed passed in, through max(vw, cs)") {
    // The collision spectrum depends on vw only through R*H = (8 pi / f_perc)^(1/3) max(vw, cs) / beta
    const double f = 1e-3, v1 = 0.7, v2 = 0.9;
    const double o1 = gw.GW_bubble_collision(f, alpha, beta, 5., 5.2, v1, cs, g, g);
    const double o2 = gw.GW_bubble_collision(f * v1 / v2, alpha, beta, 5., 5.2, v2, cs, g, g);
    CHECK(o2 == Approx(o1 * (v2 / v1) * (v2 / v1)).epsilon(1e-10));
    // Below the sound speed R*H is set by cs
    CHECK(gw.GW_bubble_collision(f, alpha, beta, 5., 5.2, 0.3, cs, g, g) ==
          Approx(gw.GW_bubble_collision(f, alpha, beta, 5., 5.2, 0.5, cs, g, g)).epsilon(1e-12));
  }

  SECTION("The sound-wave amplitude vanishes continuously as vw -> cs") {
    // The normalisation N is proportional to the shell thickness |vw - cs| / max(vw, cs)
    const double at = gw.GW_sound_wave(1e-3, alpha, beta, 50., 52., cs, cs, g, g);
    const double near = gw.GW_sound_wave(1e-3, alpha, beta, 50., 52., cs + 1e-6, cs, g, g);
    const double far = gw.GW_sound_wave(1e-3, alpha, beta, 50., 52., 0.7, cs, g, g);
    CHECK(at == 0.);
    CHECK(near > 0.);
    CHECK(near < 1e-3 * far);
  }

  SECTION("SNR is linear in the amplitude") {
    std::vector<double> f, o, o2;
    for (int i = 0; i < 400; ++i) {
      f.push_back(std::pow(10., -10. + 13. * i / 399.));
      o.push_back(gw.fit_omega(f.back(), alpha, beta, 50., 52., 0.7, cs, g, g));
      o2.push_back(2. * o.back());
    }
    const auto r = gw.get_SNR_tabulated(f, o);
    const auto r2 = gw.get_SNR_tabulated(f, o2);
    REQUIRE(r.size() == r2.size());
    for (size_t j = 0; j < r.size(); ++j) {
      CHECK(r2[j].snr == Approx(2. * r[j].snr).epsilon(1e-12));
    }
  }

  SECTION("Legacy turbulence treats vw = 0 as vw = 0.3") {
    CHECK(gw.GW_turbulence_legacy(1e-3, alpha, beta, 50., g, 0.) == gw.GW_turbulence_legacy(1e-3, alpha, beta, 50., g, 0.3));
    CHECK(std::isfinite(gw.GW_turbulence_legacy(1e-3, alpha, beta, 50., g, 0.)));
  }

  SECTION("A user-set wall speed overrides the milestone's") {
    gw.set_vw(0.9);
    const auto sp = gw.calc_spectrum(test_milestone());
    CHECK(sp.vw == 0.9);
    gw.set_vw(0.);
    CHECK(gw.calc_spectrum(test_milestone()).vw == 0.7);
  }
}

TEST_CASE("GravWaveCalculator input validation", "[GravWaveCalculator]") {

  LOGGER(fatal);

  FitHost h;
  auto &gw = h.gw;

  SECTION("Constructing from a TransitionFinder is no longer supported") {
    CHECK_THROWS_AS(PhaseTracer::GravWaveCalculator(h.tf), std::runtime_error);
  }

  SECTION("Invalid frequency grids") {
    gw.set_num_frequency(1);
    CHECK_THROWS_AS(gw.calc_spectrum(test_milestone()), std::runtime_error);
    gw.set_num_frequency(10);
    gw.set_min_frequency(1.);
    gw.set_max_frequency(1e-3);
    CHECK_THROWS_AS(gw.calc_spectrum(test_milestone()), std::runtime_error);
  }

  SECTION("Unphysical wall speeds") {
    for (const double vw : {0., -0.1, 1.1}) {
      INFO("vw = " << vw);
      CHECK_THROWS_AS(gw.fit_omega(1e-3, 0.1, 100., 50., 52., vw, cs, 100., 100.), std::runtime_error);
    }
  }

  SECTION("Tabulated SNR needs matching grids of at least two points") {
    CHECK_THROWS_AS(gw.get_SNR_tabulated({1e-3, 1e-2}, {1e-10}), std::runtime_error);
    CHECK_THROWS_AS(gw.get_SNR_tabulated({1e-3}, {1e-10}), std::runtime_error);
  }

  SECTION("Summing spectra") {
    CHECK_THROWS_AS(gw.sum_spectrums({}), std::runtime_error);
    gw.set_num_frequency(10);
    const auto a = gw.calc_spectrum(test_milestone());
    gw.set_num_frequency(20);
    const auto b = gw.calc_spectrum(test_milestone());
    CHECK_THROWS_AS(gw.sum_spectrums({a, b}), std::runtime_error);
  }

#ifndef BUILD_WITH_HG
  SECTION("The sound shell model needs HydroGrav") {
    CHECK_THROWS_AS(gw.set_gw_method(PhaseTracer::GravWaveMethod::SoundShell), std::runtime_error);
  }
#endif
}

TEST_CASE("GravWaveCalculator over the pipeline", "[GravWaveCalculator][1DTestModel]") {

  LOGGER(fatal);

  fixtures::Pipeline1D p;
  auto tm = p.make_thermo();
  PhaseTracer::GravWaveCalculator gc(tm);

  SECTION("calc_spectrums can be called repeatedly") {
    gc.calc_spectrums();
    gc.calc_spectrums();
    REQUIRE(gc.get_spectrums().size() == 1);
    CHECK(gc.get_total_spectrum().peak_amplitude == Approx(gc.get_spectrums()[0].peak_amplitude).epsilon(1e-12));
  }

  SECTION("write_spectrum_to_text writes one row per frequency") {
    gc.set_num_frequency(40);
    gc.calc_spectrums();
    const auto path = fixtures::temp_path("gw_spectrum.csv");
    gc.write_spectrum_to_text(0, path);
    CHECK(fixtures::count_lines(path) == 41);
  }
}

namespace {

/** The xSM benchmark of example/TestHydroGrav: HydroGrav's Veff solver handles it, the toy models it does not */
EffectivePotential::xSM_MSbar hydrograv_benchmark_model() {
  auto model = EffectivePotential::xSM_MSbar::from_tadpoles(0.97, 1.0, 125., 100., 1., false, false, true, false, {});
  model.set_daisy_method(EffectivePotential::DaisyMethod::Parwani);
  return model;
}

/** Selects the (0, s) -> (h, 0) transition */
std::vector<PhaseTracer::Transition> singlet_to_higgs(const std::vector<PhaseTracer::Transition> &input) {
  std::vector<PhaseTracer::Transition> output;
  std::copy_if(input.begin(), input.end(), std::back_inserter(output), [](const PhaseTracer::Transition &t) {
    const auto &tv = t.true_vacuum;
    const auto &fv = t.false_vacuum;
    return t.changed[0] && t.changed[1] && std::abs(tv[0]) > 5. && std::abs(tv[1]) < 1e-3 &&
           std::abs(fv[1]) > 5. && std::abs(fv[0]) < 1e-3;
  });
  return output;
}

} // namespace

TEST_CASE("Fluid profiles and the sound shell model through PhaseTracer", "[GravWaveCalculator][xSM]") {

  LOGGER(fatal);

#ifdef BUILD_WITH_HG
  CHECK(PhaseTracer::hydrograv_available());
#else
  CHECK_FALSE(PhaseTracer::hydrograv_available());
#endif

  auto model = hydrograv_benchmark_model();
  PhaseTracer::PhaseFinder pf(model);
  pf.set_seed(0);
  pf.set_check_hessian_singular(true);
  pf.set_check_vacuum_at_high(false);
  pf.find_phases();
  PhaseTracer::TransitionFinder tf(pf);
  tf.find_transitions();
  PhaseTracer::ActionCalculator ac(pf);
  ac.set_action_calculator(PhaseTracer::ActionMethod::PathDeformation);
  ac.set_PD_xtol(1e-8);
  ac.set_PD_phitol(1e-8);
  PhaseTracer::ThermoFinder tm(tf, ac);
  tm.set_transition_filter(singlet_to_higgs);
  tm.set_action_laurent_tail(true);

  REQUIRE(tm.get_thermal_parameters().size() == 1);
  const auto &tps = tm.get_thermal_parameters()[0];
  REQUIRE(tps.percolation.status == PhaseTracer::MilestoneStatus::YES);
  PhaseTracer::GravWaveCalculator gc(tm);

#ifdef BUILD_WITH_HG
  SECTION("Fluid profile of a transition matches the sound shell spectrum's") {
    const auto profile = PhaseTracer::calc_fluid_profile(tps, tps.percolation);
    REQUIRE_FALSE(profile.empty());
    CHECK(profile.v.size() == profile.xi.size());
    CHECK(profile.w.size() == profile.xi.size());
    CHECK(profile.mode >= 0);
    CHECK(profile.mode <= 2);

    const auto ssm = gc.calc_spectrum_ssm(tps, tps.percolation);
    CHECK(ssm.method == PhaseTracer::GravWaveMethod::SoundShell);
    CHECK(ssm.profile.mode == profile.mode);
    CHECK(ssm.profile.xi_max == Approx(profile.xi_max).epsilon(1e-10));
    CHECK(ssm.vw == tps.percolation.vw);
    CHECK(ssm.Treh == tps.percolation.reheating_temperature);
  }

  SECTION("A slower wall gives a deflagration") {
    CHECK(PhaseTracer::calc_fluid_profile(tps, tps.percolation, 0.115339).mode == 0);
  }

  SECTION("A reached milestone is required") {
    PhaseTracer::TransitionMilestone missed;
    CHECK_THROWS_AS(PhaseTracer::calc_fluid_profile(tps, missed), std::invalid_argument);
  }

  SECTION("Sound shell spectrum with collisions and turbulence is finite") {
    gc.set_include_col_and_turb_in_ssm(true);
    const auto ssm = gc.calc_spectrum_ssm(tps, tps.percolation);
    CHECK(std::isfinite(ssm.peak_amplitude));
    CHECK(ssm.peak_amplitude > 0);
    CHECK(std::all_of(ssm.total_amplitude.begin(), ssm.total_amplitude.end(),
                      [](double a) { return std::isfinite(a); }));
  }

  SECTION("Bag model profiles") {
    CHECK(PhaseTracer::calc_fluid_profile_bag(0.3, 0.1).mode == 0);   // deflagration
    CHECK(PhaseTracer::calc_fluid_profile_bag(0.9, 0.1).mode == 2);   // detonation
    CHECK_THROWS_AS(PhaseTracer::calc_fluid_profile_bag(1.2, 0.1), std::invalid_argument);
    CHECK_THROWS_AS(PhaseTracer::calc_fluid_profile_bag(0.5, -0.1), std::invalid_argument);
  }
#else
  SECTION("Without HydroGrav every entry point throws") {
    CHECK_THROWS_AS(PhaseTracer::calc_fluid_profile(tps, tps.percolation), std::runtime_error);
    CHECK_THROWS_AS(PhaseTracer::calc_fluid_profile_bag(0.5, 0.1), std::runtime_error);
    CHECK_THROWS_AS(gc.calc_spectrum_ssm(tps, tps.percolation), std::runtime_error);
  }
#endif
}
