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

  // Make TransitionFinder object and find the transitions
  PhaseTracer::TransitionFinder tf(pf, ac);
  tf.find_transitions();
  std::cout << tf;

  // // Make GravWaveCalculator object
  // PhaseTracer::GravWaveCalculator gc(tf);
  // gc.set_T_threshold_bubble_collision(1e10);

  // const auto sps = gc.calc_spectrums();
  // for (size_t ii = 0; ii < sps.size(); ii++) {
  //   std::cout << sps[ii];
  //   if (debug_mode) {
  //     gc.write_spectrum_to_text(sps[ii], "GW_spectrum_1D_test_model" + std::to_string(ii) + ".txt");
  //   }
  // }

  // if (debug_mode) {
  //   PhaseTracer::spectrum_plotter(gc, "1D_test");
  // }

  return 0;
}
