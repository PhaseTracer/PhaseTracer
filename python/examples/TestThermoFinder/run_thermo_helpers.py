"""The lower-level classes by hand: FalseVacuumDecayRate, EquationOfState and FriedmannEvolution
(example/TestThermoFinder/run_false_vacuum_decay_rate.cpp and its siblings, in Python).

ThermoFinder normally builds these for each transition; here they are built directly for the first
transition of the two-field test model.

    PYTHONPATH=build/python python3 python/examples/run_friedmann_evolution.py
"""

import sys

import phasetracer as pt
from phasetracer.models import TwoDimModel


def main():
    # This example demonstrates using the three ThermoFinder helpers: FalseVacuumDecayRate,
    # EquationOfState, and FriedmannEvolution by hand using the 2D example model.
    # This parallels the C++ examples in example/TestThermoFinder

    model = TwoDimModel()

    phase_finder = pt.PhaseFinder(model)
    phase_finder.seed = 1
    phase_finder.find_phases()

    transition_finder = pt.TransitionFinder(phase_finder)
    transition_finder.find_transitions()
    
    transition = transition_finder.get_transitions()[0]
    print(transition)

    action_calculator = pt.ActionCalculator(phase_finder)
    action_calculator.method = pt.ActionMethod.PathDeformation

    decay_rate = pt.FalseVacuumDecayRate(transition, action_calculator)
    decay_rate.spline_evaluations = 50
    decay_rate.calculate()

    # Printing some outputs
    for T in (0.9 * transition.TC, 0.8 * transition.TC):
        print(f"T = {T:.3f}: S/T = {decay_rate.get_action(T) / T:.3f}, Gamma = {decay_rate.get_gamma(T):.3e}")

    # The custom prefactor API is the same as the C++ case
    decay_rate.prefactor_function = lambda T, S_over_T, bounce: T**4 * (S_over_T / (2 * 3.141592653589793))**1.5
    decay_rate.calculate()

    print(f"Prefactor at 0.9 TC = {decay_rate.get_prefactor(0.9 * transition.TC):.3e}")

    # We can further construct the EoS
    eos = pt.EquationOfState(transition)
    eos.background_dof = 100
    eos.calculate()

    T = 0.9 * transition.TC
    print(f"(e_false, e_true) at 0.9 TC = {eos.get_energy(T)}, (cs_false, cs_true) = {eos.get_sound_speed(T)}")

    # Lastly, building the friedmann evolution from the two previous helpers
    evolution = pt.FriedmannEvolution(decay_rate, eos)
    evolution.vw = 0.577
    evolution.solve()

    # Looking at the percolation milestone using the get_transition_milestone helper
    percolation = evolution.get_transition_milestone(pt.MilestoneType.PERCOLATION)
    print(f"Percolation at T = {percolation.temperature} ({percolation.status})")
    print(f"False vacuum fraction there = {evolution.get_false_vacuum_fraction(percolation.temperature):.3f}")
    
    return 0


if __name__ == "__main__":
    sys.exit(main())
