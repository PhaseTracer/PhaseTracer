// ====================================================================
// This file is part of PhaseTracer

// This program is free software: you can redistribute it and/or modify
// it under the terms of the GNU General Public License as published by
// the Free Software Foundation, either version 3 of the License, or
// (at your option) any later version.

// This program is distributed in the hope that it will be useful,
// but WITHOUT ANY WARRANTY; without even the implied warranty of
// MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
// GNU General Public License for more details.

// You should have received a copy of the GNU General Public License
// along with this program.  If not, see <http://www.gnu.org/licenses/>.
// ====================================================================

#include "runner.hpp"

#include <iostream>
#include <optional>
#include <utility>

#include "logger.hpp"

namespace PhaseTracer {

namespace {

const TransitionMilestone& milestone_of(const ThermalParameterSet& tps, MilestoneType type)
{
    switch (type)
    {
        case ONSET:      return tps.onset;
        case NUCLEATION: return tps.nucleation;
        case COMPLETION: return tps.completion;
        case PERCOLATION:
        default:         return tps.percolation;
    }
}

const char* milestone_name(MilestoneType type)
{
    switch (type)
    {
        case ONSET:       return "onset";
        case NUCLEATION:  return "nucleation";
        case COMPLETION:  return "completion";
        case PERCOLATION: return "percolation";
    }
    return "unknown";
}

std::logic_error not_constructed(Stage s)
{
    return std::logic_error(std::string("Runner: ") + to_string(s) + " was not constructed in the last run(); check status()");
}

} // namespace

Runner::Runner(EffectivePotential::Potential& model, Config config)
    : model_(model), config_(std::move(config)) {}

// =========================== stage access ===========================

PhaseFinder& Runner::phase_finder()
{
    if (!stages_->pf) { throw not_constructed(Stage::PhaseFinder); }
    return *stages_->pf;
}

const PhaseFinder& Runner::phase_finder() const
{
    if (!stages_->pf) { throw not_constructed(Stage::PhaseFinder); }
    return *stages_->pf;
}

ActionCalculator& Runner::action_calculator()
{
    if (!stages_->ac) { throw not_constructed(Stage::ActionCalculator); }
    return *stages_->ac;
}

TransitionFinder& Runner::transition_finder()
{
    if (!stages_->tf) { throw not_constructed(Stage::TransitionFinder); }
    return *stages_->tf;
}

const TransitionFinder& Runner::transition_finder() const
{
    if (!stages_->tf) { throw not_constructed(Stage::TransitionFinder); }
    return *stages_->tf;
}

ThermoFinder& Runner::thermo_finder()
{
    if (!stages_->tm) { throw not_constructed(Stage::ThermoFinder); }
    return *stages_->tm;
}

GravWaveCalculator& Runner::gravwave_calculator()
{
    if (!stages_->gw) { throw not_constructed(Stage::GravWave); }
    return *stages_->gw;
}

const GravWaveCalculator& Runner::gravwave_calculator() const
{
    if (!stages_->gw) { throw not_constructed(Stage::GravWave); }
    return *stages_->gw;
}

bool Runner::has(Stage s) const
{
    switch (s)
    {
        case Stage::PhaseFinder:      return static_cast<bool>(stages_->pf);
        case Stage::ActionCalculator: return static_cast<bool>(stages_->ac);
        case Stage::TransitionFinder: return static_cast<bool>(stages_->tf);
        case Stage::ThermoFinder:     return static_cast<bool>(stages_->tm);
        case Stage::GravWave:         return static_cast<bool>(stages_->gw);
        default:                      return false;
    }
}

// =========================== helpers ===========================

void Runner::reset()
{
    stages_ = std::make_shared<RunStages>();
    status_ = RunStatus{};
}

template <class F>
bool Runner::stage(Stage s, StatusCode fail_code, F&& f)
{
    try {
        f();
        return true;
    } catch (const std::exception& e) {
        return fail(s, fail_code, e.what());
    } catch (...) {
        return fail(s, fail_code, "unknown exception");
    }
}

void Runner::log_status(Stage s, StatusCode code, std::string message)
{
    status_.code = code;
    status_.stage = s;
    status_.message = std::move(message);
}

bool Runner::fail(Stage s, StatusCode code, std::string message)
{
    log_status(s, code, message);
    LOG(debug) << "Runner stopped: " << status_;
    return false;
}

bool Runner::pass(Stage s, StatusCode code, std::string message)
{
    log_status(s, code, message);
    LOG(debug) << "Runner passed: " << status_;
    return true;
}

RunStatus Runner::finish()
{
    if (config_.pipeline.throw_on_error && !status_.ok())
    {
        throw RunnerError(status_);
    }
    return status_;
}

bool Runner::run_phase_finder()
{
    if (!stage(Stage::PhaseFinder, StatusCode::PhaseFinderFailed, [&] { stages_->pf = std::make_unique<PhaseFinder>(model_); })
        || !stage(Stage::PhaseFinder, StatusCode::InvalidConfig, [&] { apply(config_.phase_finder, *stages_->pf); })
        || !stage(Stage::PhaseFinder, StatusCode::PhaseFinderFailed, [&] { stages_->pf->find_phases(); })
    ) {
        return false;
    }

    if (stages_->pf->get_phases().empty())
    {
        return fail(Stage::PhaseFinder, StatusCode::NoPhases, "PhaseFinder found no phases");
    }

    if (config_.pipeline.to_print) { std::cout << *stages_->pf; }

    if (done(Stage::PhaseFinder)) 
    { 
        return !pass(Stage::PhaseFinder, StatusCode::Success, "PhaseFinder found " + std::to_string(stages_->pf->get_phases().size()) + " phases");
    }

    return true;
}

bool Runner::run_action_calculator()
{
    if (!stage(Stage::ActionCalculator, StatusCode::ActionCalculatorFailed, [&] { stages_->ac = std::make_unique<ActionCalculator>(*stages_->pf); })
        || !stage(Stage::ActionCalculator, StatusCode::InvalidConfig, [&] { apply(config_.action, *stages_->ac); })
    ) {
        return false;
    }
    if (done(Stage::ActionCalculator)) 
    { 
        return !pass(Stage::ActionCalculator, StatusCode::Success, "ActionCalculator initialised.");
    }

    return true;
}

bool Runner::run_transition_finder()
{
    if (!stage(Stage::TransitionFinder, StatusCode::TransitionFinderFailed, [&] { stages_->tf = std::make_unique<TransitionFinder>(*stages_->pf); })
        || !stage(Stage::TransitionFinder, StatusCode::InvalidConfig, [&] { apply(config_.transition_finder, *stages_->tf); })
        || !stage(Stage::TransitionFinder, StatusCode::TransitionFinderFailed, [&] { stages_->tf->find_transitions(); }))
    {
        return false;
    }

    if (stages_->tf->get_transitions().empty())
    {
        fail(Stage::TransitionFinder, StatusCode::NoTransitions, "TransitionFinder found no transitions");
        return false;
    }

    if (config_.pipeline.to_print) { std::cout << *stages_->tf; }

    if (done(Stage::TransitionFinder)) 
    { 
        return !pass(Stage::TransitionFinder, StatusCode::Success, "TransitionFinder found " + std::to_string(stages_->tf->get_transitions().size()) + " transitions");
    }

    return true;
}

bool Runner::run_thermo_finder()
{
    if (!stage(Stage::ThermoFinder, StatusCode::ThermoFinderFailed, [&] { stages_->tm = std::make_unique<ThermoFinder>(std::optional<TransitionFinder>(*stages_->tf), *stages_->ac); })
        || !stage(Stage::ThermoFinder, StatusCode::InvalidConfig, [&] { apply(config_.thermo_finder, *stages_->tm); })
        || !stage(Stage::ThermoFinder, StatusCode::ThermoFinderFailed, [&] { stages_->tm->find_thermal_parameters(); }))
    {
        return false;
    }

    status_.warnings = stages_->tm->get_failure_messages();

    if (stages_->tm->get_thermal_parameters().empty())
    {
        const auto n_failed = status_.warnings.size();
        fail(Stage::ThermoFinder, StatusCode::NoThermalParameters,
             n_failed == 0 ? "no transition passed the transition filter" 
             : "thermal parameters failed for all " + std::to_string(n_failed) 
             + " transition(s) that passed the filter (see warnings)");
        return false;
    }
    
    // checks that any transitions percolated
    bool any_percolation = false;
    for(auto& tps : stages_->tm->get_thermal_parameters())
    {
        auto percolation = tps.percolation;
        any_percolation = any_percolation || (percolation.status == MilestoneStatus::YES);
    }
    if (!any_percolation)
    {
        fail(Stage::ThermoFinder, StatusCode::NoThermalParameters, "no transition percolated");
        return false;
    }

    if (config_.pipeline.to_print) { std::cout << *stages_->tm; }

    if (done(Stage::ThermoFinder)) 
    { 
        return !pass(Stage::ThermoFinder, StatusCode::Success, "ThermoFinder found " + std::to_string(stages_->tm->get_thermal_parameters().size()) + " thermal parameter sets");
    }

    return true;
}

bool Runner::run_gravwave_calculator()
{
    // first we need to make sure we have a valid transition for the given milestone
    const auto milestone = config_.gravwave.default_milestone;
    bool any_milestone = false;
    for (const auto& tps : stages_->tm->get_thermal_parameters())
    {
        any_milestone = any_milestone || milestone_of(tps, milestone).status == MilestoneStatus::YES;
    }
    if (!any_milestone)
    {
        fail(Stage::GravWave, StatusCode::NoSpectra, std::string("no transition reached the ") + milestone_name(milestone) + " milestone");
        return false;
    }

    if (!stage(Stage::GravWave, StatusCode::GravWaveFailed, [&] { stages_->gw = std::make_unique<GravWaveCalculator>(*stages_->tm); })
        || !stage(Stage::GravWave, StatusCode::InvalidConfig, [&] { apply(config_.gravwave, *stages_->gw); })
        || !stage(Stage::GravWave, StatusCode::GravWaveFailed, [&] { stages_->gw->calc_spectrums(); }))
    {
        return false;
    }

    if (stages_->gw->get_spectrums().empty())
    {
        fail(Stage::GravWave, StatusCode::NoSpectra, "GravWaveCalculator produced no spectra");
        return false;
    }

    if (config_.pipeline.to_print) { std::cout << *stages_->gw; }

    if (done(Stage::GravWave)) 
    { 
        return !pass(Stage::GravWave, StatusCode::Success, "GravWaveCalculator found " + std::to_string(stages_->gw->get_spectrums().size()) + " spectra");
    }

    return true;
}

// =========================== run ===========================

RunStatus Runner::run()
{
    ++run_id_;
    reset();
    const auto& pipeline = config_.pipeline;

    if (pipeline.log_level)
    {
        boost::log::core::get()->set_filter(boost::log::trivial::severity >= *pipeline.log_level);
    }

    PhaseTracer::scale = pipeline.scale;

    status_ = config_.validate();
    if (!status_.ok()) { return finish(); }

    if (!run_phase_finder() ){ return finish(); }

    if (!run_action_calculator() ){ return finish(); }

    if (!run_transition_finder() ){ return finish(); }

    if (!run_thermo_finder() ){ return finish(); }

    if (!run_gravwave_calculator() ){ return finish(); }
    
    LOG(warning) << "This text should never appear. Runner completed without meeting any termination condition.";

    return finish();
}

} // namespace PhaseTracer
