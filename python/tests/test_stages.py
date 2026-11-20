"""Tests of the pipeline classes driven one by one, as in the C++ examples.

Run with  python3 -m pytest python/tests
"""

import gc
import math

import pytest

import phasetracer as pt
from phasetracer.models import TwoDimModel, xSM_MSbar

STAGE_CONFIGS = [
    (pt.PhaseFinderConfig, pt.PhaseFinder),
    (pt.TransitionFinderConfig, pt.TransitionFinder),
    (pt.ActionCalculatorConfig, pt.ActionCalculator),
    (pt.ThermoFinderConfig, pt.ThermoFinder),
    (pt.GravWaveConfig, pt.GravWaveCalculator),
]


def seeded_config():
    config = pt.Config()
    config.phase_finder.seed = 1
    config.pipeline.to_print = False
    return config


def build_chain(model, config):
    """The Runner's sequence, by hand"""
    pf = pt.PhaseFinder(model, config.phase_finder)
    pf.find_phases()
    ac = pt.ActionCalculator(pf, config.action)
    tf = pt.TransitionFinder(pf, config.transition_finder)
    tf.find_transitions()
    tm = pt.ThermoFinder(tf, ac, config.thermo_finder)
    tm.find_thermal_parameters()
    gw = pt.GravWaveCalculator(tm, config.gravwave)
    gw.calc_spectrums()
    return pf, ac, tf, tm, gw


@pytest.fixture(scope="module")
def two_dim_chain():
    return build_chain(TwoDimModel(), seeded_config())


def test_hand_built_chain_matches_runner(two_dim_chain):
    _, _, tf, tm, gw = two_dim_chain
    runner = pt.Runner(TwoDimModel(), seeded_config())
    assert runner.run()

    # Identical in a fresh process. Path deformation depends weakly on earlier calls in the same
    # process (NLopt state), which shifts thermal parameters at the 1e-10 level, so allow 1e-6.
    rel = 1e-6
    assert [t.TC for t in tf.get_transitions()] == pytest.approx([t.TC for t in runner.get_transitions()], rel=1e-10)
    by_hand, by_runner = tm.get_thermal_parameters(), runner.get_thermal_parameters()
    assert len(by_hand) == len(by_runner) >= 1
    for a, b in zip(by_hand, by_runner):
        for name in ("temperature", "alpha", "betaH"):
            assert getattr(a.percolation, name) == pytest.approx(getattr(b.percolation, name), rel=rel), name
    peaks = [s.peak_amplitude for s in gw.get_spectrums()]
    assert peaks == pytest.approx([s.peak_amplitude for s in runner.get_spectra()], rel=rel)


@pytest.mark.parametrize("config_type, stage_type", STAGE_CONFIGS)
def test_every_config_field_is_a_property(config_type, stage_type):
    fields = [name for name in dir(config_type()) if not name.startswith("_") and name != "apply"]
    missing = [name for name in fields if not isinstance(getattr(stage_type, name, None), property)]
    assert not missing, f"{stage_type.__name__} lacks properties for {missing}"


def test_constructor_applies_config():
    config = seeded_config()
    config.phase_finder.t_high = 321.0
    config.phase_finder.upper_bounds = [400.0, 400.0]
    config.transition_finder.TC_tol_rel = 1e-9
    config.action.method = pt.ActionMethod.PathDeformation
    config.action.PD_xtol = 1e-6
    model = TwoDimModel()
    pf = pt.PhaseFinder(model, config.phase_finder)
    assert pf.t_high == 321.0 and pf.get_t_high() == 321.0
    assert pf.upper_bounds == [400.0, 400.0]
    assert pf.seed == 1
    assert pf.n_scalars == 2
    assert pt.TransitionFinder(pf, config.transition_finder).TC_tol_rel == 1e-9
    ac = pt.ActionCalculator(pf, config.action)
    assert ac.method == pt.ActionMethod.PathDeformation and ac.PD_xtol == 1e-6

    # properties and C++-style setters are the same thing, and Config.apply mirrors the constructor
    pf.t_low = 5.0
    assert pf.get_t_low() == 5.0
    pf.set_t_low(6.0)
    assert pf.t_low == 6.0
    config.phase_finder.apply(pf)
    assert pf.t_low == config.phase_finder.t_low
    with pytest.raises(AttributeError):
        pf.n_scalars = 3


def test_objects_keep_their_inputs_alive():
    def build():
        _, _, _, tm, gw = build_chain(TwoDimModel(), seeded_config())
        return gw, tm.get_thermal_parameters()[0]

    gw, tps = build()
    gc.collect()
    assert len(gw.get_spectrums()) >= 1
    T = tps.percolation.temperature
    decay_rate = tps.decay_rate()
    del tps
    gc.collect()
    assert math.isfinite(decay_rate.get_action(T))


def test_lower_level_classes_reproduce_thermal_parameter_set(two_dim_chain):
    _, ac, tf, tm, _ = two_dim_chain
    tps = tm.get_thermal_parameters()[0]
    transition = next(t for t in tf.get_transitions() if t.TC == pytest.approx(tps.TC, rel=1e-12))
    reference = tps.decay_rate()

    decay_rate = pt.FalseVacuumDecayRate(transition, ac)
    decay_rate.t_min, decay_rate.t_max = reference.t_min, reference.t_max
    decay_rate.spline_evaluations = tm.action_spline_evaluations
    decay_rate.calculate()
    T = tps.percolation.temperature
    assert decay_rate.get_action(T) == pytest.approx(reference.get_action(T), rel=1e-6)

    eos = pt.EquationOfState(transition)
    eos.background_dof = tm.eos_background_dof
    eos.calculate()
    assert eos.get_energy(T) == pytest.approx(tps.equation_of_state().get_energy(T), rel=1e-10)

    evolution = pt.FriedmannEvolution(decay_rate, eos)
    evolution.vw = tps.percolation.vw
    evolution.solve()
    assert evolution.is_solved()
    assert 0 < evolution.get_false_vacuum_fraction(T) < 1
    assert len(evolution.system.time) > 0
    assert math.isfinite(evolution.get_false_vacuum_fraction_deriv(T))


def test_thermo_finder_without_transition_finder(two_dim_chain):
    _, ac, tf, tm, _ = two_dim_chain
    lone = pt.ThermoFinder(ac)
    tps = lone.get_thermal_parameter_set(tf.get_transitions()[0])
    assert isinstance(tps, pt.ThermalParameterSet)
    assert tps.TC == tf.get_transitions()[0].TC


def test_gravwave_calculator_methods(two_dim_chain):
    _, _, _, tm, gw = two_dim_chain
    n = len(gw.get_spectrums())
    gw.calc_spectrums()
    assert len(gw.get_spectrums()) == n  # replaced, not appended
    percolation = tm.get_thermal_parameters()[0].percolation
    spectrum = gw.calc_spectrum(percolation)
    assert spectrum.peak_amplitude == pytest.approx(gw.get_spectrums()[0].peak_amplitude, rel=1e-12)
    assert [r.detector for r in gw.get_SNR(percolation)] == [d.name for d in gw.get_detectors()]
    assert gw.fit_omega(spectrum.peak_frequency, percolation) > 0


# ---------------------------------------------------------------------------- hydrodynamics

def hydrograv_benchmark():
    """The xSM point of example/TestHydroGrav; HydroGrav's Veff solver does not handle the toy models"""
    model = xSM_MSbar.from_tadpoles(0.97, 1.0, 125.0, 100.0, 1.0)
    model.set_daisy_method(pt.DaisyMethod.Parwani)

    def singlet_to_higgs(transitions):
        return [t for t in transitions
                if t.changed[0] and t.changed[1] and abs(t.true_vacuum[0]) > 5 and abs(t.true_vacuum[1]) < 1e-3
                and abs(t.false_vacuum[1]) > 5 and abs(t.false_vacuum[0]) < 1e-3]

    config = pt.Config()
    config.phase_finder.seed = 0
    config.phase_finder.check_hessian_singular = True
    config.phase_finder.check_vacuum_at_high = False
    config.action.method = pt.ActionMethod.PathDeformation
    config.action.PD_xtol = config.action.PD_phitol = 1e-8
    config.thermo_finder.transition_filter = singlet_to_higgs
    config.thermo_finder.action_laurent_tail = True
    return build_chain(model, config)


@pytest.mark.skipif(not pt.hydrograv_available(), reason="PhaseTracer built without HydroGrav")
def test_fluid_profiles_with_hydrograv():
    _, _, _, tm, gw = hydrograv_benchmark()
    tps = tm.get_thermal_parameters()[0]
    milestone = tps.percolation

    profile = pt.calc_fluid_profile(tps, milestone)
    assert not profile.empty()
    assert len(profile.v) == len(profile.w) == len(profile.xi)
    assert profile.mode in (0, 1, 2)

    spectrum = gw.calc_spectrum_ssm(tps, milestone)
    assert spectrum.method == pt.GravWaveMethod.SoundShell
    assert spectrum.profile.mode == profile.mode
    assert spectrum.profile.xi_max == pytest.approx(profile.xi_max, rel=1e-10)
    assert spectrum.vw == milestone.vw

    assert pt.calc_fluid_profile(tps, milestone, vw=0.115339).mode == 0
    assert pt.calc_fluid_profile_bag(0.3, 0.1).mode == 0
    assert pt.calc_fluid_profile_bag(0.9, 0.1).mode == 2
    with pytest.raises(ValueError):
        pt.calc_fluid_profile_bag(1.2, 0.1)
    with pytest.raises(ValueError):
        pt.calc_fluid_profile(tps, pt.TransitionMilestone())


@pytest.mark.skipif(pt.hydrograv_available(), reason="PhaseTracer built with HydroGrav")
def test_fluid_profiles_without_hydrograv(two_dim_chain):
    _, _, _, tm, gw = two_dim_chain
    tps = tm.get_thermal_parameters()[0]
    with pytest.raises(RuntimeError, match="HydroGrav"):
        pt.calc_fluid_profile(tps, tps.percolation)
    with pytest.raises(RuntimeError, match="HydroGrav"):
        pt.calc_fluid_profile_bag(0.5, 0.1)
    with pytest.raises(RuntimeError, match="HydroGrav"):
        gw.calc_spectrum_ssm(tps, tps.percolation)
