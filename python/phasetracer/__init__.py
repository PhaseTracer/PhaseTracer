"""Python interface to PhaseTracer.

Run the full pipeline for a model with a Runner:

    import phasetracer as pt
    from phasetracer.models import TwoDimModel

    config = pt.Config()
    config.pipeline.to_print = False
    runner = pt.Runner(TwoDimModel(), config)
    status = runner.run()
    if status:
        for tps in runner.get_thermal_parameters():
            print(tps.TC, tps.percolation.temperature)

or drive each class yourself, as in the C++ examples:

    model = TwoDimModel()
    pf = pt.PhaseFinder(model)                 # settings are properties, or pass config.phase_finder
    pf.seed = 1
    pf.find_phases()
    tf = pt.TransitionFinder(pf)
    tf.find_transitions()
    ac = pt.ActionCalculator(pf)               # copies pf: build it after find_phases()
    ac.method = pt.ActionMethod.PathDeformation
    tm = pt.ThermoFinder(tf, ac)               # copies tf: build it after find_transitions()
    tm.find_thermal_parameters()
    gw = pt.GravWaveCalculator(tm)
    gw.calc_spectrums()

Every object keeps alive the objects it was built from. Fluid profiles and the sound shell model
need PhaseTracer built with HydroGrav (see hydrograv_available()).

Define a model in Python by subclassing pt.Potential (or pt.OneLoopPotential).

A decay-rate prefactor from BubbleDet's functional determinant is in phasetracer.bubbledet. BubbleDet
is optional and only imported by that module (see bubbledet_available()).
"""

import importlib.util as _importlib_util

from . import _phasetracer
from ._phasetracer import (
    # pipeline
    Runner,
    Config,
    PhaseFinderConfig,
    TransitionFinderConfig,
    ActionCalculatorConfig,
    ThermoFinderConfig,
    GravWaveConfig,
    PipelineConfig,
    Scale,
    RunStatus,
    RunnerError,
    Stage,
    StatusCode,
    # potentials
    Potential,
    OneLoopPotential,
    DaisyMethod,
    # settings enums
    LogLevel,
    ActionMethod,
    NLoptAlgorithm,
    PrintSettings,
    ValidateMethod,
    MilestoneType,
    GravWaveMethod,
    # results
    Point,
    Phase,
    PhaseEnd,
    Transition,
    Message,
    Profile1D,
    ActionResult,
    TransitionMilestone,
    MilestoneStatus,
    NucleationType,
    ThermalProfiles,
    NucleationHistory,
    FluidProfile,
    GravWaveSpectrum,
    Detector,
    SNRResult,
    TransitionEdge,
    TransitionPath,
    FriedmannSystem,
    LifetimeDistribution,
    # pipeline classes (construct them, or obtain them from a Runner)
    PhaseFinder,
    ActionCalculator,
    TransitionFinder,
    ThermoFinder,
    ThermalParameterSet,
    FalseVacuumDecayRate,
    EquationOfState,
    FriedmannEvolution,
    GravWaveCalculator,
    # hydrodynamics (HydroGrav through PhaseTracer)
    hydrograv_available,
    calc_fluid_profile,
    calc_fluid_profile_bag,
    # utilities
    set_log_level,
    set_num_threads,
    get_max_threads,
)
from . import models


def bubbledet_available():
    """True if BubbleDet is installed, so that phasetracer.bubbledet can be imported."""
    return _importlib_util.find_spec("BubbleDet") is not None


__all__ = [name for name in dir() if not name.startswith("_")]
