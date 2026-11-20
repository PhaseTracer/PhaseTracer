"""The ThermoFinder tutorial (example/TestThermoFinder/run_thermo_finder.cpp) in Python.

Runs PhaseFinder -> TransitionFinder -> ActionCalculator -> ThermoFinder -> GravWaveCalculator on the
xSM benchmark in example/TestThermoFinder/model_params.json and prints what the C++ example prints.

    PYTHONPATH=build/python python3 python/examples/run_thermo_finder.py [-d]
"""

import json
import sys
from pathlib import Path

import phasetracer as pt
from phasetracer.models import xSM_MSbar

REPO = Path(__file__).resolve().parents[2]


def read_model_parameters():
    try:
        with open(REPO / "example" / "TestThermoFinder" / "model_params.json") as f:
            return json.load(f)
    except (OSError, ValueError):
        print("Running with default values.", file=sys.stderr)
        return {"ms": 125.0, "lambda_s": 1.0, "lambda_hs": 1.05, "Q": 100.0, "xi": 1.0}


def singlet_to_higgs(transitions):
    """Select the (0, s) -> (h, 0) transition"""
    return [t for t in transitions
            if t.changed[0] and t.changed[1]
            and abs(t.true_vacuum[0]) > 5 and abs(t.true_vacuum[1]) < 1e-3
            and abs(t.false_vacuum[1]) > 5 and abs(t.false_vacuum[0]) < 1e-3]


def main():
    pt.set_log_level("debug" if "-d" in sys.argv[1:] else "fatal")

    # This will read model parameters from the example/TestThermoFinder/model_params.json file
    # so we can compare outputs
    p = read_model_parameters()
    model = xSM_MSbar.from_tadpoles(p["lambda_hs"], p["lambda_s"], p["ms"], p["Q"], p["xi"])
    model.set_daisy_method(pt.DaisyMethod.Parwani)

    # Building PhaseFinder and finding phases
    phase_finder = pt.PhaseFinder(model)
    phase_finder.seed = 0
    phase_finder.check_hessian_singular = True
    phase_finder.check_vacuum_at_high = False
    phase_finder.find_phases()
    print(phase_finder)

    # Building TransitionFinder and finding transitions
    transition_finder = pt.TransitionFinder(phase_finder)
    transition_finder.find_transitions()
    print(transition_finder)

    # Building ActionCalculator
    action_calculator = pt.ActionCalculator(phase_finder)
    action_calculator.method = pt.ActionMethod.PathDeformation
    action_calculator.PD_xtol = 1e-4
    action_calculator.PD_phitol = 1e-4

    # Building ThermoFinder and passing some settings onto each helper.
    thermo_finder = pt.ThermoFinder(transition_finder, action_calculator)
    thermo_finder.action_spline_evaluations = 50   # FalseVacuumDecayRate
    thermo_finder.warm_start_chunk_size = 0
    thermo_finder.eos_spline_evaluations = 250     # EquationOfState
    thermo_finder.eos_background_dof = 0.0
    thermo_finder.percolation_target = 0.71        # FriedmannEvolution

    # This screens transitions for the (0, s) -> (h, 0) transition.
    thermo_finder.transition_filter = singlet_to_higgs

    # We stick to the legacy print style in this example.
    thermo_finder.default_print_style = pt.PrintSettings.LEGACY

    # Finding thermal parameters
    thermo_finder.find_thermal_parameters()
    print(thermo_finder)

    thermal_parameter_sets = thermo_finder.get_thermal_parameters()
    if not thermal_parameter_sets:
        print("No thermal parameters found.", file=sys.stderr)
        return 1

    # Each set keeps the ThermoFinder alive, so it can be kept after the ThermoFinder goes out of scope
    tps = thermal_parameter_sets[0]
    eos = tps.equation_of_state()
    decay_rate = tps.decay_rate()
    friedmann = tps.friedmann_evolution()
    percolation = tps.percolation
    print(f"Percolation: T = {percolation.temperature}, alpha = {percolation.alpha}, "
          f"betaH = {percolation.betaH}, vw = {percolation.vw}")
    print(f"S/T at percolation = {decay_rate.get_action(percolation.temperature) / percolation.temperature}")
    print(f"(e_false, e_true) at percolation = {eos.get_energy(percolation.temperature)}")
    print(f"false vacuum fraction at percolation = {friedmann.get_false_vacuum_fraction(percolation.temperature)}")

    # Building GravWaveCalculator and finding spectra
    gw_calculator = pt.GravWaveCalculator(thermo_finder)
    gw_calculator.min_frequency = 1e-5
    gw_calculator.max_frequency = 1e-1
    gw_calculator.num_frequency = 500
    gw_calculator.calc_spectrums()
    print(gw_calculator)
    
    return 0


if __name__ == "__main__":
    sys.exit(main())
