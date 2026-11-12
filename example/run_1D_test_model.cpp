/**
  1D example program for PhaseTracer.
*/

#include <iostream>

#include "models/1D_test_model.hpp" // Located in effective-potential/include/models
#include "phasetracer.hpp"

int main(int argc, char *argv[]) {

  const bool debug_mode = argc > 1 && strcmp(argv[1], "-d") == 0;

  // Set level of screen  output
  if (debug_mode) {
    LOGGER(debug);
  } else {
    LOGGER(fatal);
  }

  // Construct model
  EffectivePotential::OneDimModel model;

  // Make PhaseFinder object and find the phases
  PhaseTracer::PhaseFinder pf(model);
  pf.find_phases();
  std::cout << pf;

  // Make ActionCalculator object
  PhaseTracer::ActionCalculator ac(pf);
  ac.set_action_calculator(PhaseTracer::ActionMethod::PathDeformation);
  ac.set_PD_xtol(1e-10);
  ac.set_PD_phitol(1e-10);

  // Make TransitionFinder object and find the transitions
  PhaseTracer::TransitionFinder tf(pf);
  tf.find_transitions();
  std::cout << tf;

  // Make ThermoFinder object and find thermal parameters
  PhaseTracer::ThermoFinder tm(tf, ac);
  tm.set_eos_background_dof(100);
  tm.find_thermal_parameters();
  std::cout << tm;

  // Make GravWaveCalculator object and find spectra
  PhaseTracer::GravWaveCalculator gc(tm);
  gc.set_min_frequency(1e-5);
  gc.set_max_frequency(1e0);
  gc.calc_spectrums();
  std::cout << gc;

  return 0;
}
