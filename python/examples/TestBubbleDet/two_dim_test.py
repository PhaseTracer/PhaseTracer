"""TwoDimModel with the analytic and the BubbleDet prefactor.

The decay rate is Gamma = A exp(-S3/T). By default PhaseTracer uses the analytic
A = T^4 (S3/2piT)^{3/2}; here A = exp(-S1) is the one-loop functional determinant
computed by BubbleDet (https://github.com/bubbledet/bubbledet) on PhaseTracer's bounce.

TwoDimModel has two scalars, so it uses MultiFieldAdapter, which reduces the bounce to the
tunnelling path: the longitudinal mode along the path and the transverse mode orthogonal to
it. That neglects their mixing where the path curves (see MultiFieldAdapter's docstring).

Runs the full calculation with each prefactor, and prints a table of the percolation
parameters and the GW peak (with the LISA SNR, as this is a GeV-scale model) for each, with
their relative difference; --plot also plots both prefactors. The shared helpers are in
prefactor_comparison.py.

    python3 two_dim_test.py [--plot]

Needs BubbleDet, pandas and (for --plot) matplotlib (e.g. ~/.venvs/phasetracer_venv).
"""

import sys
from pathlib import Path

import phasetracer as pt
from phasetracer.bubbledet import MultiFieldAdapter
from phasetracer.models import TwoDimModel

from prefactor_comparison import compare_prefactors, make_config, parse_args

OUTPUT_DIR = Path(__file__).resolve().parent

def main(argc, argv):

    args = parse_args(argv, __doc__)

    model = TwoDimModel()

    config = make_config()
    config.pipeline.scale = pt.Scale.GEV
    config.thermo_finder.eos_background_dof = 100

    compare_prefactors(
        model, 
        MultiFieldAdapter(model, subtract_local=True), 
        config, 
        snr_detector="LISA",
        plot_path=OUTPUT_DIR / "2d_test_prefactor.pdf" if args.plot else None
        )

    return 0


if __name__ == "__main__":
    sys.exit(main(len(sys.argv), sys.argv))
