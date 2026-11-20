"""Tests of the Python interface: run with  python3 -m pytest python/tests"""

import copy
import math

import pytest

import phasetracer as pt
from phasetracer.models import OneDimModel, QuarticThermal, TwoDimModel, Z2ScalarSingletModel


def precise_config(stop_after=pt.Stage.TransitionFinder):
    config = pt.Config()
    config.phase_finder.seed = 1
    config.phase_finder.find_min_x_tol_rel = 1e-8
    config.phase_finder.find_min_x_tol_abs = 1e-8
    config.transition_finder.TC_tol_rel = 1e-16
    config.pipeline.stop_after = stop_after
    config.pipeline.to_print = False
    return config


def test_one_dim_model_up_to_transition_finder():
    model = OneDimModel()
    runner = pt.Runner(model, precise_config())
    assert runner.run_id == 0

    status = runner.run()
    assert status
    assert status.code == pt.StatusCode.Success
    assert runner.run_id == 1

    assert len(runner.get_phases()) > 0
    transitions = runner.get_transitions()
    assert len(transitions) == 1
    assert transitions[0].TC == pytest.approx(model.get_TC_from_expression(), rel=1e-8)

    assert runner.has(pt.Stage.TransitionFinder)
    assert not runner.has(pt.Stage.ThermoFinder)
    with pytest.raises(RuntimeError):
        runner.thermo_finder()


def test_config_edits_and_copies():
    config = pt.Config()
    config.phase_finder.seed = 3
    config.phase_finder.upper_bounds = [500.0]
    assert config.phase_finder.seed == 3
    assert config.phase_finder.upper_bounds == [500.0]

    runner = pt.Runner(OneDimModel(), config)
    runner.config.phase_finder.t_high = 321.0
    assert runner.config.phase_finder.t_high == 321.0

    clone = copy.deepcopy(config)
    clone.phase_finder.seed = 7
    assert config.phase_finder.seed == 3

    assert config.validate()
    config.gravwave.min_frequency, config.gravwave.max_frequency = 1.0, 1e-3
    status = config.validate()
    assert not status
    assert status.code == pt.StatusCode.InvalidConfig
    assert "min_frequency" in status.message


def test_scale():
    config = pt.Config()
    assert config.pipeline.scale == pt.Scale.GEV
    assert pt.Scale.MEV.factor == 1e3 and pt.Scale.TEV.name == "TeV"

    config.pipeline.scale = pt.Scale.MEV
    assert config.pipeline.scale == pt.Scale.MEV
    assert config.pipeline.scale != pt.Scale.GEV
    assert "scale = MeV" in repr(config)
    assert copy.deepcopy(config).pipeline.scale == pt.Scale.MEV


def test_python_potential():
    model = QuarticThermal()
    config = precise_config()
    config.phase_finder.t_high = 200.0
    pt.set_num_threads(1)
    runner = pt.Runner(model, config)
    del model  # the Runner keeps the model alive
    status = runner.run()
    assert status, str(status)
    transitions = runner.get_transitions()
    assert len(transitions) == 1
    assert transitions[0].TC == pytest.approx(QuarticThermal().TC(), rel=1e-6)


def test_filter_rejecting_everything():
    config = precise_config(stop_after=pt.Stage.GravWave)
    config.thermo_finder.transition_filter = lambda transitions: []
    runner = pt.Runner(OneDimModel(), config)
    status = runner.run()
    assert status.code == pt.StatusCode.NoThermalParameters
    assert status.stage == pt.Stage.ThermoFinder
    assert runner.get_thermal_parameters() == []


def test_throw_on_error():
    config = precise_config()
    config.gravwave.min_frequency, config.gravwave.max_frequency = 1.0, 1e-3
    config.pipeline.throw_on_error = True
    runner = pt.Runner(OneDimModel(), config)
    with pytest.raises(pt.RunnerError) as error:
        runner.run()
    assert error.value.status.code == pt.StatusCode.InvalidConfig
    assert error.value.status.stage == pt.Stage.Config


def test_stage_objects_are_snapshots():
    runner = pt.Runner(OneDimModel(), precise_config())
    runner.run()
    phase_finder = runner.phase_finder()
    transition_finder = runner.transition_finder()
    phases = runner.get_phases()
    TC = runner.get_transitions()[0].TC
    assert isinstance(phase_finder, pt.PhaseFinder)
    assert len(phase_finder.get_phases()) == len(phases)

    # a new run builds new stages; the old ones stay a valid snapshot of the first run
    runner.config.phase_finder.t_high = 500.0
    runner.run()
    assert runner.phase_finder() is not phase_finder
    assert runner.phase_finder().t_high == 500.0
    assert phase_finder.t_high != 500.0
    assert len(phase_finder.get_phases()) == len(phases)
    assert transition_finder.get_transitions()[0].TC == TC
    assert len(phases) > 0  # copies stay valid


def test_handle_keeps_runner_alive():
    runner = pt.Runner(OneDimModel(), precise_config())
    runner.run()
    transition_finder = runner.transition_finder()
    del runner
    assert len(transition_finder.get_transitions()) == 1


def test_full_pipeline_two_dim_model():
    config = pt.Config()
    config.phase_finder.seed = 1
    config.pipeline.to_print = False
    runner = pt.Runner(TwoDimModel(), config)
    status = runner.run()
    assert status, str(status)

    sets = runner.get_thermal_parameters()
    assert len(sets) >= 1
    percolation = sets[0].percolation
    assert percolation.status == pt.MilestoneStatus.YES
    assert 0 < percolation.temperature < sets[0].TC
    assert math.isfinite(sets[0].decay_rate().get_action(percolation.temperature))
    energy_false, energy_true = sets[0].equation_of_state().get_energy(percolation.temperature)
    assert energy_false > energy_true

    spectra = runner.get_spectra()
    assert len(spectra) >= 1
    assert len(spectra[0].frequency) == config.gravwave.num_frequency
    names = [d.name for d in runner.gravwave_calculator().get_detectors()]
    assert [r.detector for r in spectra[0].snr] == names
    for r in spectra[0].snr:
        assert len(r.noise) == len(spectra[0].frequency)
        assert r.detected == (r.snr >= r.threshold)
    assert spectra[0].snr_for("LISA").detector == "LISA"
    with pytest.raises(KeyError):
        spectra[0].snr_for("no such detector")

    snr = runner.gravwave_calculator().get_SNR(percolation)
    assert [r.detector for r in snr] == names


def test_z2_model_reports_thermal_failure():
    """The Z2 high-temperature model has a transition, but too weak for the thermal stage."""
    model = Z2ScalarSingletModel()
    config = pt.Config()
    config.pipeline.to_print = False
    runner = pt.Runner(model, config)
    status = runner.run()
    assert runner.get_transitions()[0].TC == pytest.approx(model.get_TC_from_expression(), rel=1e-3)
    if not status:
        assert status.code == pt.StatusCode.NoThermalParameters
        assert status.warnings


def test_log_level():
    pt.set_log_level("warning")
    pt.set_log_level(pt.LogLevel.fatal)
    with pytest.raises(ValueError):
        pt.set_log_level("loud")


def test_python_prefactor_function():
    calls = []

    def prefactor(T, S_over_T, result):
        calls.append(T)
        return T**4

    config = pt.Config()
    config.phase_finder.seed = 1
    config.pipeline.to_print = False
    config.pipeline.stop_after = pt.Stage.ThermoFinder
    config.thermo_finder.prefactor_function = prefactor
    runner = pt.Runner(TwoDimModel(), config)
    assert runner.run()
    assert calls
    decay_rate = runner.get_thermal_parameters()[0].decay_rate()
    T = 0.5 * (decay_rate.t_min + decay_rate.t_max)
    assert decay_rate.get_prefactor(T) == pytest.approx(T**4, rel=1e-6)


def test_raising_prefactor_function_does_not_crash():
    # The prefactor runs inside an OpenMP region; an exception must drop the knot,
    # not terminate the process.
    def prefactor(T, S_over_T, result):
        raise ValueError("deliberate failure")

    config = pt.Config()
    config.phase_finder.seed = 1
    config.pipeline.to_print = False
    config.pipeline.stop_after = pt.Stage.ThermoFinder
    config.thermo_finder.prefactor_function = prefactor
    runner = pt.Runner(TwoDimModel(), config)
    status = runner.run()
    assert not status
