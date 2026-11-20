"""
    A translation of example/run_2D_test_model.cpp

    PYTHONPATH=build/python python3 python/examples/run_2D_test_model.py
"""

import sys

import phasetracer as pt
from phasetracer.models import TwoDimModel


def main():

    model = TwoDimModel()

    pf = pt.PhaseFinder(model)
    pf.find_phases()
    print(pf)

    ac = pt.ActionCalculator(pf)
    ac.set_action_calculator(pt.ActionMethod.PathDeformation)
    ac.set_PD_xtol(1e-10)
    ac.set_PD_phitol(1e-10)

    tf = pt.TransitionFinder(pf)
    tf.find_transitions()
    print(tf)

    tm = pt.ThermoFinder(tf, ac)
    tm.set_eos_background_dof(100)
    tm.find_thermal_parameters()
    print(tm)

    gc = pt.GravWaveCalculator(tm)
    gc.set_min_frequency(1e-5)
    gc.set_max_frequency(1e0)
    gc.calc_spectrums()
    print(gc)
    
    return 0


if __name__ == "__main__":
    sys.exit(main())
