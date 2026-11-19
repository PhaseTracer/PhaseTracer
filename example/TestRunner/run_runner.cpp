#include <algorithm>
#include <fstream>
#include <iostream>
#include <iterator>
#include <string>
#include <vector>

#include "phasetracer.hpp"
#include "models/2D_test_model.hpp"

int main(int argc, char* argv[]) {

    LOGGER(fatal);
    if (argc > 1 && std::string(argv[1]) == "-d")
    {
        LOGGER(debug);
    }

    /*
        In order to use Runner, we first need to provide an effective potential.
        We use the 2D test model for this.
    */
    EffectivePotential::TwoDimModel model;

    /*
        A Runner also needs a Config object. We can initialise this using 
        PhaseTracer::Config(). This creates a default configuration, which we
        can then modify to fit our liking.
    */
    auto config = PhaseTracer::Config();

    config.phase_finder.seed = 0;
    config.phase_finder.check_hessian_singular = true;
    config.phase_finder.check_vacuum_at_high = false;
    config.action.method = PhaseTracer::ActionMethod::PathDeformation;
    config.thermo_finder.eos_background_dof = 100;
    config.pipeline.to_print = false;
    config.pipeline.stop_after = PhaseTracer::Stage::GravWave;

    /* 
        Then, we run the pipeline with Runner.
    */
    PhaseTracer::Runner runner(model, config);
    const auto status = runner.run();

    /*
        This pretty printer tells us the final stage, output code, and message.
    */
    std::cout << status;

    if (!status) // status.ok() also works here
    {
        return 1;
    }

    /*
        We can also check for any warnings.
    */
    for (auto warning : status.warnings)
    {
        std::cout << "Warning: " << (warning=="" ? "empty" : warning) << "." << "\n";
    }
    if (status.warnings.size() == 0) { std::cout << "No warnings passed during run.\n";}

    /*
        The outputs can be obtained using get_phases, etc., the same as the 
        underlying PhaseTracer classes themselves.
    */
    auto& phases = runner.get_phases();
    auto& transitions = runner.get_transitions();
    auto& thermal_parameters = runner.get_thermal_parameters();
    auto& spectra = runner.get_spectra();

    /*
        Alternatively, we can access each of the core internal classes by 
        reference.

        Note if Runner failed before a certain class was reached, this would
        result in a logic error.
    */
    auto& phase_finder = runner.phase_finder();
    auto& transition_finder = runner.transition_finder();
    auto& action_calculator = runner.action_calculator();

    // const references work too
    const auto& thermo_finder = runner.thermo_finder();
    const auto& gravwave_calculator = runner.gravwave_calculator();

    std::cout << gravwave_calculator;

    return 0;
}
