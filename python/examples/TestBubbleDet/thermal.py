import sys
from pathlib import Path

import numpy as np

import phasetracer as pt
from phasetracer.bubbledet import BubbleDetPrefactor, SingleFieldAdapter
from phasetracer.models import ScalarYukawa3D


def main(argc, argv):

    model = ScalarYukawa3D()

    pf = pt.PhaseFinder(model)
    pf.set_t_low(1)
    pf.set_t_high(15)
    pf.set_check_vacuum_at_high(False)
    pf.find_phases()

    tf = pt.TransitionFinder(pf)
    tf.find_transitions()

    ac = pt.ActionCalculator(pf)
    ac.set_action_calculator(pt.ActionMethod.PathDeformation)
    ac.set_PD_xtol(1e-10)
    ac.set_PD_phitol(1e-10)

    t = tf.get_transitions()[0]
    print(t)

    prefactor = BubbleDetPrefactor(SingleFieldAdapter(model))

    decay_rate = pt.FalseVacuumDecayRate(t, ac)
    decay_rate.set_prefactor_function(prefactor)
    decay_rate.calculate()

    temps = [T for T in np.linspace(8.4, 7.9, 75+1) if decay_rate.t_min <= T <= decay_rate.t_max]
    rows = []
    print(f"\n{'T':<12} {'S0':<12} {'-log(A/T^4)':<12} {'-log(rate/T^4)':<12}")

    for T in temps:
        S0 = decay_rate.get_action(T) / T
        minus_log_A_T4 = -np.log(decay_rate.get_prefactor(T)) + 4. * np.log(T)
        print(f"{T:<12g} {S0:<12g} {minus_log_A_T4:<12g} {S0 + minus_log_A_T4:<12g}")
        rows.append((T, S0, minus_log_A_T4, S0 + minus_log_A_T4))

    # out = Path(__file__).resolve().parent / "thermal_output.csv"
    # np.savetxt(out, rows, delimiter=",", header="T,S0,-log(A/T^4),-log(rate/T^4)", comments="")
    # print(f"Saved {out}")

    return 0


if __name__ == "__main__":
    sys.exit(main(len(sys.argv), sys.argv))
