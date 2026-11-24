"""Thermal parameters of the conformal dark U(1) model with a BubbleDet prefactor.

The decay rate is Gamma = A exp(-S3/T). By default PhaseTracer uses the analytic
A = T^4 (S3/2piT)^{3/2}; here A = exp(-S1) is the one-loop functional determinant
computed by BubbleDet (https://github.com/bubbledet/bubbledet) on PhaseTracer's bounce.

BubbleDet is called in-process from config.thermo_finder.prefactor_function, which
PhaseTracer invokes once per action knot with (T, S3/T, ActionResult). The action knots
are still computed in parallel; only the BubbleDet calls are serialised by a lock.

BubbleDetPrefactor and the generic single-field adapter come from phasetracer.bubbledet;
the model-specific part is ConformalU1ForBubbleDet below, which lists the light 3d fields
of this model. Use it as a template for other single-field models.

Runs the full calculation with the analytic and the BubbleDet prefactor, and prints a table of
the percolation parameters and the GW peak (with the NANOGrav SNR, as this is an MeV-scale
model) for each, with their relative difference; --plot also plots both prefactors. The shared
helpers are in prefactor_comparison.py.

    python3 conformal_u1.py [--plot]

Needs BubbleDet, pandas and (for --plot) matplotlib (e.g. ~/.venvs/phasetracer_venv).
"""

import sys
from pathlib import Path

import phasetracer as pt
from phasetracer.bubbledet import LightField, SingleFieldAdapter
from phasetracer.models import ConformalDarkU1

from prefactor_comparison import compare_prefactors, make_config, parse_args

OUTPUT_DIR = Path(__file__).resolve().parent


class ConformalU1ForBubbleDet(SingleFieldAdapter):
    """
    Presents ConformalDarkU1 and a PhaseTracer bounce to BubbleDet. Subclasses
    SingleFieldAdapter, so this only needs to modify the light fields included.

    The dark photon is left out by default: its loops generate the barrier of this
    conformal model, so they are already in PhaseTracer's V(phi, T), and its mass g phi
    is far above the bubble scale. Including it double counts them and gives
    |S1| >> S3/T. include_gauge=True adds it anyway (BubbleDet's spin 1 counts
    dim-1 transverse polarisations, i.e. Landau gauge):
      - spatial dark photon A'_i: g^2 phi^2
      - temporal dark photon A'_0: g^2 phi^2 + m_D^2
    """

    def __init__(self, model, include_gauge=False, **kwargs):
        super().__init__(model, **kwargs)
        self.include_gauge = include_gauge

    def light_fields(self, T):
        model = self.model
        xi = model.xi
        fields = [LightField("goldstone", spin=0,
                             mass_sq=lambda phi: model.get_scalar_debye_sq(phi, xi, T)[1])]
        if self.include_gauge:
            fields.append(LightField("dark_photon_spatial", spin=1,
                                     mass_sq=lambda phi: model.get_vector_masses_sq(phi)[0]))
            fields.append(LightField("dark_photon_temporal", spin=0,
                                     mass_sq=lambda phi: model.get_vector_debye_sq(phi, T)[1]))
        return fields


def main(argc, argv):

    args = parse_args(argv, __doc__)

    g = 0.641
    v = 100
    y = 0.1
    model = ConformalDarkU1(g=g, v=v, y=y)

    # model-specific settings: an MeV-scale transition, so a PTA frequency band
    config = make_config()
    config.pipeline.scale = pt.Scale.MEV
    config.thermo_finder.eos_background_dof = 20
    config.thermo_finder.percolation_target = 0.71
    config.action.PD_phitol = 1e-9
    config.action.PD_xtol = 1e-9
    config.gravwave.min_frequency = 1e-10
    config.gravwave.max_frequency = 1e-5
    config.gravwave.num_frequency = 500

    print(f"ConformalDarkU1(g={g}, v={v}, y={y}), percolation, MeV")
    adapter = ConformalU1ForBubbleDet(model, subtract_local=True)

    compare_prefactors(
        model, 
        adapter, 
        config, 
        snr_detector="NANOGrav_15", 
        plot_path=OUTPUT_DIR / "conformal_u1_prefactor.pdf" if args.plot else None
        )

    return 0


if __name__ == "__main__":
    sys.exit(main(len(sys.argv), sys.argv))
