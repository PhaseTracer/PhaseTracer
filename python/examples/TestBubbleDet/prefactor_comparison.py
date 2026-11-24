"""Shared helpers for the BubbleDet prefactor examples in this folder.

Each example (conformal_u1.py, one_dim_test.py, two_dim_test.py) builds its model, its BubbleDet
adapter and its model-specific settings (scale, background dof, GW frequency range, ...), and
calls compare_prefactors. That runs the full calculation twice, with the analytic prefactor
A = T^4 (S3/2piT)^{3/2} and with BubbleDet's A = exp(-S1), and prints the per-knot BubbleDet log
and a table of the percolation parameters and the GW peak for each, with their relative
difference. With --plot it also plots both prefactors against temperature.

The examples import this file as a sibling module, so keep it next to them; they can be run
from any directory.
"""

import argparse
import copy
import math

import pandas as pd

import phasetracer as pt
from phasetracer.bubbledet import BubbleDetPrefactor

# success code - indicates a successful run
SUCCESS_CODE = pt.StatusCode.Success

# valid codes - these are physical
VALID_CODES = [
    pt.StatusCode.NoPhases,
    pt.StatusCode.NoTransitions,
    pt.StatusCode.NoThermalParameters,
    pt.StatusCode.NoSpectra]

# invalid codes - these are due to errors and should be distinguished
INVALID_CODES = [
    pt.StatusCode.InvalidConfig,
    pt.StatusCode.PhaseFinderFailed,
    pt.StatusCode.ActionCalculatorFailed,
    pt.StatusCode.TransitionFinderFailed,
    pt.StatusCode.ThermoFinderFailed,
    pt.StatusCode.GravWaveFailed,
]

LABELS = ("analytic", "BubbleDet")


def columns(snr_detector):
    """Table columns; the SNR is for snr_detector (a name from GravWaveCalculator's detectors, e.g. "LISA")."""
    return ["Tp", "alpha", "betaH", "vw", "peak_amp", "peak_freq", f"{snr_detector}_SNR"]


def make_config():
    """Settings common to all the examples; model-specific ones are set in each example's main."""

    config = pt.Config()

    config.phase_finder.seed = 1
    config.pipeline.to_print = False

    return config


def parse_args(argv, description):
    parser = argparse.ArgumentParser(description=description, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--plot", action="store_true", help="plot the prefactor of each run next to the script")
    return parser.parse_args(argv[1:])


def run(model, config, snr_detector):
    """Full pipeline; the percolation parameters and the GW spectrum, or None for a physical null result."""

    config.pipeline.stop_after = pt.Stage.GravWave

    runner = pt.Runner(model, config)
    status = runner.run()

    output_code = status.code
    print(f"Output code: {output_code}, message: {status.message}")

    if output_code == SUCCESS_CODE:
        milestone = runner.get_thermal_parameters()[0].percolation
        spectrum = runner.get_spectra()[0]
        return {
            "Tp": milestone.temperature,
            "alpha": milestone.alpha,
            "betaH": milestone.betaH,
            "vw": milestone.vw,
            "peak_amp": spectrum.peak_amplitude,
            "peak_freq": spectrum.peak_frequency,
            f"{snr_detector}_SNR": spectrum.snr_for(snr_detector).snr,
        }
    elif output_code in VALID_CODES:
        return None
    elif output_code in INVALID_CODES:
        raise RuntimeError(f"Invalid status code: {output_code}")
    else:
        raise RuntimeError(f"Unknown status code: {output_code}")


def comparison_table(results, snr_detector):
    """One row per prefactor, and the relative difference of BubbleDet from analytic."""
    cols = columns(snr_detector)
    nan_row = {c: float("nan") for c in cols}
    df = pd.DataFrame({label: (r if r is not None else nan_row) for label, r in results.items()}).T[cols]
    df.loc["rel. diff"] = (df.loc["BubbleDet"] - df.loc["analytic"]) / df.loc["analytic"]
    return df


def format_table(df):
    """Values to 4 significant figures, and the relative difference as a percentage."""
    shown = df.map(lambda x: f"{x:.4g}")
    shown.loc["rel. diff"] = df.loc["rel. diff"].map(lambda x: f"{x:+.2%}")
    return shown.to_string()


def plot_prefactor(prefactor, results, path):
    """Plot A(T) for both prefactors, and their ratio, at the action knots of the BubbleDet run.

    The analytic curve is the T^4 (S3/2piT)^{3/2} that the analytic run uses, evaluated with
    the same S3/T, so both curves share the knots. Knots where BubbleDet fell back to the
    analytic prefactor are marked with crosses; knots where exp(-S1) overflowed are left out.

    log10 A is plotted on linear axes rather than A on log axes: near TC A can span hundreds of
    decades, and matplotlib's log-axis ticks then overflow a double.
    """
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    log = sorted(prefactor.log, key=lambda e: e["T"])
    positive = [e for e in log if math.isfinite(e["A_analytic"]) and e["A_analytic"] > 0.]
    ok = [e for e in positive if not e["fallback"] and math.isfinite(e["A"]) and e["A"] > 0.]
    fell_back = [e for e in positive if e["fallback"]]

    fig, (ax, ax_ratio) = plt.subplots(2, 1, sharex=True, figsize=(6, 6), gridspec_kw={"height_ratios": [2, 1]})

    ax.plot([e["T"] for e in positive], [math.log10(e["A_analytic"]) for e in positive], "-", label=r"Analytic")
    ax.plot([e["T"] for e in ok], [math.log10(e["A"]) for e in ok], "o-", ms=3, label=r"BubbleDet")

    if fell_back:
        ax.plot([e["T"] for e in fell_back], [math.log10(e["A"]) for e in fell_back], "x", color="k",
                label="BubbleDet fell back to analytic")
    ax.set_ylabel(r"$\log_{10} A(T)$")

    ax_ratio.plot([e["T"] for e in ok], [math.log10(e["A"]) - math.log10(e["A_analytic"]) for e in ok], "o-", ms=3, color="C1")
    ax_ratio.axhline(0., color="grey", lw=0.8)
    ax_ratio.set_ylabel(r"$\log_{10}(A_\mathrm{BD} / A_\mathrm{analytic})$")
    ax_ratio.set_xlabel(r"$T$")

    # percolation temperature of each run, where it percolated
    for (label, r), color in zip(results.items(), ("C0", "C1")):
        if r is not None:
            for a in (ax, ax_ratio):
                a.axvline(r["Tp"], color=color, ls="--", lw=0.8)
            ax.plot([], [], color=color, ls="--", lw=0.8, label=f"$T_p$ ({label})")

    ax.legend(fontsize="small")
    fig.tight_layout()
    fig.savefig(path)
    plt.close(fig)
    print(f"Saved {path}")


def compare_prefactors(model, adapter, config, snr_detector, plot_path=None):
    """Run the full calculation with each prefactor and print (and optionally plot) the comparison.

    config holds the model-specific settings; each run uses its own copy, and only the BubbleDet
    copy gets the prefactor. Returns (results, prefactor): results maps each label to run()'s
    output, and prefactor is the BubbleDetPrefactor, whose log has the per-knot details.
    """
    results = {}
    for label in LABELS:
        run_config = copy.deepcopy(config)
        if label == "BubbleDet":
            # create and install the prefactor
            prefactor = BubbleDetPrefactor(adapter)
            run_config.thermo_finder.prefactor_function = prefactor
        print(f"--- {label} prefactor")
        results[label] = run(model, run_config, snr_detector)

    print("\nPrefactor calculation summary:")
    print(prefactor.summary())

    print("\nComparison:")
    print(format_table(comparison_table(results, snr_detector)))

    if plot_path is not None:
        plot_path.parent.mkdir(parents=True, exist_ok=True)
        plot_prefactor(prefactor, results, plot_path)

    return results, prefactor
