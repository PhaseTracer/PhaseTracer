"""Fluid profiles from HydroGrav, through PhaseTracer (example/TestHydroGrav/run_fluid_profiles.cpp in Python).

Finds the percolation milestone of the xSM benchmark in example/TestHydroGrav/model_params.json, then
solves the self-similar fluid profile around the bubble wall for the transition's equation of state.
The Python interface never touches HydroGrav itself: calc_fluid_profile does the translation in C++.
It needs PhaseTracer built with HydroGrav (the default).

    PYTHONPATH=build/python python3 python/examples/run_fluid_profiles.py [output.csv]
"""

import json
import sys
import time
from pathlib import Path

import phasetracer as pt
from phasetracer.models import xSM_MSbar

REPO = Path(__file__).resolve().parents[2]


def read_model_parameters():
    try:
        with open(REPO / "example" / "TestHydroGrav" / "model_params.json") as f:
            return json.load(f)
    except (OSError, ValueError):
        print("Running with default values.", file=sys.stderr)
        return {"ms": 125.0, "lambda_s": 1.0, "lambda_hs": 1.05, "Q": 100.0, "xi": 1.0, "vw": 1.0}


def singlet_to_higgs(transitions):
    """Select the (0, s) -> (h, 0) transition"""
    return [t for t in transitions
            if t.changed[0] and t.changed[1]
            and abs(t.true_vacuum[0]) > 5 and abs(t.true_vacuum[1]) < 1e-3
            and abs(t.false_vacuum[1]) > 5 and abs(t.false_vacuum[0]) < 1e-3]


def main():
    if not pt.hydrograv_available():
        print("PhaseTracer was built without HydroGrav (BUILD_WITH_HG=OFF): no fluid profiles.", file=sys.stderr)
        return 1
    output = sys.argv[1] if len(sys.argv) > 1 else "fluid_profile.csv"
    start = time.perf_counter()

    p = read_model_parameters()
    model = xSM_MSbar.from_tadpoles(p["lambda_hs"], p["lambda_s"], p["ms"], p["Q"], p["xi"])
    model.set_daisy_method(pt.DaisyMethod.Parwani)

    # the settings of example/TestHydroGrav/helper_functions.hpp
    phase_finder = pt.PhaseFinder(model)
    phase_finder.seed = 0
    phase_finder.check_hessian_singular = True
    phase_finder.check_vacuum_at_high = False
    phase_finder.find_phases()

    transition_finder = pt.TransitionFinder(phase_finder)
    transition_finder.find_transitions()
    print(transition_finder)

    action_calculator = pt.ActionCalculator(phase_finder)
    action_calculator.method = pt.ActionMethod.PathDeformation
    action_calculator.PD_xtol = 1e-8
    action_calculator.PD_phitol = 1e-8
    action_calculator.PD_V_spline_samples = 100
    action_calculator.PD_fRatioConv = 0.005
    action_calculator.PD_warm_start_fRatioConv = 0.005
    action_calculator.PD_deformation_npoints = 200

    thermo_finder = pt.ThermoFinder(transition_finder, action_calculator)
    thermo_finder.transition_filter = singlet_to_higgs
    thermo_finder.percolation_print_setting = pt.PrintSettings.VERBOSE
    thermo_finder.warm_start_chunk_size = 0
    thermo_finder.action_spline_evaluations = 50
    thermo_finder.update_percolation_temperature = True
    thermo_finder.action_smoothing_window = 1
    thermo_finder.action_smoothing_order = 3
    thermo_finder.action_laurent_tail = True
    thermo_finder.find_thermal_parameters()

    thermal_parameter_sets = thermo_finder.get_thermal_parameters()
    if not thermal_parameter_sets:
        print("No thermal parameters found.", file=sys.stderr)
        return 1
    thermal_parameters = thermal_parameter_sets[0]
    percolation = thermal_parameters.percolation
    print(percolation)

    # The fluid profile at percolation, for the wall speed of model_params.json (vw < 0 would use percolation.vw)
    profile = pt.calc_fluid_profile(thermal_parameters, percolation)
    print(profile)
    profile.write(output)
    print(f"Fluid profile ({profile.mode_str()}, {len(profile.xi)} points) written to {output}")

    # The bag model needs only vw and alpha
    bag = pt.calc_fluid_profile_bag(p["vw"], percolation.alpha_munu)
    print(f"Bag model at the same vw and alpha: {bag.mode_str()}, shock at xi = {bag.xi_max}")

    print(f"Elapsed time: {time.perf_counter() - start} seconds")
    return 0


if __name__ == "__main__":
    sys.exit(main())
