"""Percolation parameters of the conformal dark U(1) model (arXiv:2502.19478), on the MeV scale.

Runs the pipeline up to ThermoFinder for one parameter point and shows how to sort the RunStatus
codes into a success, a physical "no transition" outcome (e.g. a null likelihood in a scan) and a
genuine error.

    python3 run_conformal_u1.py
"""

import sys
import argparse
import time
import numpy as np

import phasetracer as pt
from phasetracer.models import ConformalDarkU1

# success code - indicates a successful run
SUCCESS_CODE = pt.StatusCode.Success

# valid codes - these are physical and should return some null likelihood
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

def get_thermal_params(model, config):

    config.pipeline.stop_after = pt.Stage.ThermoFinder

    runner = pt.Runner(model, config)
    status = runner.run()

    output_code = status.code
    print(f"Output code: {output_code}, message: {status.message}")

    if output_code == SUCCESS_CODE:
        milestone = runner.get_thermal_parameters()[0].percolation
        alpha = milestone.alpha
        Tp = milestone.temperature
        Rs = milestone.Rs
        vw = milestone.vw
        g_eff = milestone.g_eff
        return [alpha, Tp, Rs, vw, g_eff]
    elif output_code in VALID_CODES:
        # A valid code, I'll leave you to judge how to handle it
        return None
    elif output_code in INVALID_CODES:
        # An invalid code, I'll leave you to judge how to handle it
        raise RuntimeError(f"Invalid status code: {output_code}")
    else:
        raise RuntimeError(f"Unknown status code: {output_code}")

def get_spectra(model, config):

    config.pipeline.stop_after = pt.Stage.GravWave

    runner = pt.Runner(model, config)
    status = runner.run()

    output_code = status.code
    print(f"Output code: {output_code}, message: {status.message}")

    if output_code == SUCCESS_CODE:
        spectra = runner.get_spectra()[0]
        frequency = spectra.frequency
        amplitude = spectra.total_amplitude
        peak_freq = spectra.peak_frequency
        peak_amp = spectra.peak_amplitude
        nanograv_snr = spectra.snr_for("NANOGrav_15").snr
        epta_snr = spectra.snr_for("EPTA").snr
        ska_snr = spectra.snr_for("SKA_20").snr
        return [frequency, amplitude, peak_freq, peak_amp, nanograv_snr, epta_snr, ska_snr]
    elif output_code in VALID_CODES:
        # A valid code, I'll leave you to judge how to handle it
        return None
    elif output_code in INVALID_CODES:
        # An invalid code, I'll leave you to judge how to handle it
        raise RuntimeError(f"Invalid status code: {output_code}")
    else:
        raise RuntimeError(f"Unknown status code: {output_code}")

def plot_potential(model, T, phi_max, filename, num_points=200):
    """Save a plot of V(phi, T) - V(0, T) along the scalar direction."""
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    phi_vals = np.linspace(0, phi_max, num_points)
    V0 = model.V([0.0], T)
    dV = np.array([model.V([phi], T) - V0 for phi in phi_vals])

    fig, ax = plt.subplots()
    ax.plot(phi_vals, dV)
    ax.axhline(0, color="grey", lw=0.5)
    ax.set_xlabel(r"$\phi$ [MeV]")
    ax.set_ylabel(r"$V(\phi, T) - V(0, T)$ [MeV$^4$]")
    ax.set_title(f"T = {T:g} MeV")
    fig.tight_layout()
    fig.savefig(filename, dpi=150)
    plt.close(fig)
    print(f"Potential plot saved to {filename}")

def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--g", type=float, default=0.72, help="gauge coupling")
    parser.add_argument("--v", type=float, default=100, help="vev")
    parser.add_argument("--y", type=float, default=0.1, help="yukawa")
    parser.add_argument("--mode", type=str, default="thermal", help="calculation mode. either thermal or spectra")
    parser.add_argument("--plot-T", type=float, default=25, help="temperature at which to plot the potential [MeV]")
    parser.add_argument("--plot-phi-max", type=float, default=100, help="upper end of the field range in the potential plot [MeV]")
    parser.add_argument("--plot-file", type=str, default="potential.png", help="output file for the potential plot")
    args = parser.parse_args()

    g = args.g
    v = args.v
    y = args.y # 0.6

    print(f'Running with parameters: g={g}, v={v}, y={y}, performing mode {args.mode}.')

    model = ConformalDarkU1(g=g, v=v, y=y)

    plot_potential(model, T=args.plot_T, phi_max=args.plot_phi_max, filename=args.plot_file)

    config = pt.Config()

    config.phase_finder.seed = 1
    # config.phase_finder.t_high = 25
    config.phase_finder.check_vacuum_at_high = False

    config.thermo_finder.percolation_target = 0.71

    # This corresponds to adding an extra term propto g_eff * T^4 to the EoS,
    # used to include any contributions from radiation not included in Jb and Jf.
    # Set accordingly.
    config.thermo_finder.eos_background_dof = 20

    config.gravwave.min_frequency = 1e-10
    config.gravwave.max_frequency = 1e-5
    config.gravwave.num_frequency = 500

    config.pipeline.scale = pt.Scale.MEV
    config.pipeline.to_print = True

    if args.mode == "thermal":
        start = time.perf_counter()
        thermal_params = get_thermal_params(model, config)
        elapsed = time.perf_counter() - start
        print(f"Elapsed: {elapsed:.4f} s")
        if thermal_params is not None:
            alpha, Tp, Rs, vw, g_eff = thermal_params
            print(f"alpha: {alpha}, Tp: {Tp}, Rs: {Rs}, vw: {vw}, g_eff: {g_eff}")
    elif args.mode == "spectra":
        start = time.perf_counter()
        spectra = get_spectra(model, config)
        elapsed = time.perf_counter() - start
        print(f"Elapsed: {elapsed:.4f} s")
        if spectra is not None:
            freq, amp, peak_freq, peak_amp, nanograv, epta, ska = spectra
            print(f"peak_freq: {peak_freq:.3g}, peak_amp: {peak_amp:.3g}, nanograv snr: {nanograv:.3g}, epta snr: {epta:.3g}, ska snr: {ska:.3g}")
        # write spectra to file
        if spectra is not None:
            with open("spectra.txt", "w") as f:
                for i in range(len(freq)):
                    f.write(f"{freq[i]},{amp[i]}\n")
    else:
        print("Mode not recognised")
        return 1

    return 0


if __name__ == "__main__":
    sys.exit(main())
