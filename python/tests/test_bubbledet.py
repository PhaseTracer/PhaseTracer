"""phasetracer.bubbledet: the optional BubbleDet prefactor.

The tests marked needs_bubbledet are skipped when BubbleDet is not installed; the others check
that phasetracer itself never needs it.
"""

import math
import subprocess
import sys

import pytest

import phasetracer as pt
from phasetracer.models import OneDimModel, TwoDimModel

needs_bubbledet = pytest.mark.skipif(not pt.bubbledet_available(), reason="BubbleDet is not installed")


def test_import_phasetracer_does_not_import_bubbledet():
    code = "import sys, phasetracer; assert 'BubbleDet' not in sys.modules; assert 'phasetracer.bubbledet' not in sys.modules"
    subprocess.run([sys.executable, "-c", code], check=True)


def test_bubbledet_available_is_bool():
    assert isinstance(pt.bubbledet_available(), bool)


@pytest.mark.skipif(pt.bubbledet_available(), reason="BubbleDet is installed")
def test_import_without_bubbledet_explains():
    with pytest.raises(ImportError, match="pip install BubbleDet"):
        import phasetracer.bubbledet  # noqa: F401


@needs_bubbledet
def test_adapter_interface_is_abstract():
    from phasetracer.bubbledet import BubbleDetAdapter
    with pytest.raises(TypeError):
        BubbleDetAdapter()


@needs_bubbledet
def test_single_field_adapter_rejects_multi_field_models():
    from phasetracer.bubbledet import SingleFieldAdapter
    with pytest.raises(ValueError, match="one scalar field"):
        SingleFieldAdapter(TwoDimModel())


@needs_bubbledet
def test_prefactor_falls_back_to_analytic():
    from phasetracer.bubbledet import BubbleDetAdapter, BubbleDetPrefactor, analytic_prefactor

    class Broken(BubbleDetAdapter):
        def bubble_config(self, T, result):
            raise RuntimeError("deliberate failure")

        def particles(self, T, bubble):
            return []

    prefactor = BubbleDetPrefactor(Broken())
    assert prefactor(2., 100., None) == pytest.approx(analytic_prefactor(2., 100.))
    assert prefactor.log[0]["fallback"]
    assert "deliberate failure" in prefactor.log[0]["error"]
    assert "fell back" in prefactor.summary()


@needs_bubbledet
def test_prefactor_through_runner():
    from phasetracer.bubbledet import BubbleDetPrefactor, SingleFieldAdapter

    model = OneDimModel()
    prefactor = BubbleDetPrefactor(SingleFieldAdapter(model))
    config = pt.Config()
    config.phase_finder.seed = 1
    config.pipeline.to_print = False
    config.pipeline.stop_after = pt.Stage.ThermoFinder
    config.thermo_finder.prefactor_function = prefactor
    # OneDimModel does not percolate with this config, but the decay rate (and so the prefactor) is evaluated
    status = pt.Runner(model, config).run()
    assert status.code in (pt.StatusCode.Success, pt.StatusCode.NoThermalParameters), status.message

    evaluated = [e for e in prefactor.log if not e["fallback"]]
    assert prefactor.log
    assert len(evaluated) >= len(prefactor.log) // 2
    for e in evaluated:
        # the 3d-normalised profile handed to BubbleDet reproduces PhaseTracer's S/T
        assert e["S_over_T_bubbledet"] == pytest.approx(e["S_over_T"], rel=prefactor.action_rtol)
        # NaN where exp(-S1) would overflow; it may underflow to 0 far from TC
        assert math.isnan(e["A"]) or (math.isfinite(e["A"]) and e["A"] >= 0.)
