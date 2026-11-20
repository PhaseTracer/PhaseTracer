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

#include "bindings.hpp"

#include <cmath>
#include <optional>
#include <string>
#include <vector>

using PhaseTracer::GravWaveCalculator;
using PhaseTracer::GravWaveSpectrum;
using PhaseTracer::SNRResult;
using PhaseTracer::TransitionMilestone;

void bind_gravwave_calculator(py::module_ &m) {

  py::class_<GravWaveCalculator, std::shared_ptr<GravWaveCalculator>> cls(
      m, "GravWaveCalculator",
      "Gravitational wave spectra and their SNR in each detector.\n\n"
      "    gw = GravWaveCalculator(tm, config.gravwave)\n"
      "    gw.calc_spectrums()\n\n"
      "Refers to the ThermoFinder (keeping it alive). With gw_method = GravWaveMethod.SoundShell the spectra\n"
      "come from HydroGrav's sound shell model, which needs a build with HydroGrav (see hydrograv_available()).");

  cls.def(py::init([](PhaseTracer::ThermoFinder &tm, std::optional<PhaseTracer::GravWaveConfig> config) {
            auto gw = std::make_shared<GravWaveCalculator>(tm);
            if (config) {
              PhaseTracer::apply(*config, *gw);
            }
            return gw;
          }),
          py::arg("thermo_finder"), py::arg("config") = py::none(), py::keep_alive<1, 2>(),
          "GravWaveCalculator for a ThermoFinder, optionally configured with a GravWaveConfig");

  cls.def("calc_spectrums", &GravWaveCalculator::calc_spectrums, long_call(),
          "Spectrum of every transition that reached default_milestone (replacing earlier ones)")
      .def("calc_spectrum", &GravWaveCalculator::calc_spectrum, py::arg("milestone"), long_call(),
           "Fit-formula spectrum for one milestone")
      .def("calc_spectrum_ssm", &GravWaveCalculator::calc_spectrum_ssm, py::arg("thermal_parameters"),
           py::arg("milestone"), long_call(),
           "Sound shell model spectrum for one transition at a milestone; its .profile is the fluid profile.\n"
           "Raises RuntimeError without HydroGrav.")
      .def("get_spectrums", [](const GravWaveCalculator &gw) { return gw.get_spectrums(); },
           "Copies of the spectra from the last calc_spectrums()")
      .def("get_total_spectrum", &GravWaveCalculator::get_total_spectrum, "Sum of the spectra")
      .def("sum_spectrums", &GravWaveCalculator::sum_spectrums, py::arg("spectrums"),
           "Sum of spectra on a common frequency grid")
      .def("GW_bubble_collision", &GravWaveCalculator::GW_bubble_collision, py::arg("f"), py::arg("alpha"),
           py::arg("beta_H"), py::arg("T_ref"), py::arg("T_reh"), py::arg("vw"), py::arg("cs"), py::arg("g_eff"),
           py::arg("h_eff"))
      .def("GW_sound_wave", &GravWaveCalculator::GW_sound_wave, py::arg("f"), py::arg("alpha"), py::arg("beta_H"),
           py::arg("T_ref"), py::arg("T_reh"), py::arg("vw"), py::arg("cs"), py::arg("g_eff"), py::arg("h_eff"))
      .def("GW_turbulence", &GravWaveCalculator::GW_turbulence, py::arg("f"), py::arg("alpha"), py::arg("beta_H"),
           py::arg("T_ref"), py::arg("T_reh"), py::arg("vw"), py::arg("cs"), py::arg("g_eff"), py::arg("h_eff"))
      .def("GW_bubble_collision_legacy", &GravWaveCalculator::GW_bubble_collision_legacy, py::arg("f"),
           py::arg("alpha"), py::arg("beta_H"), py::arg("T_ref"), py::arg("g_eff"), py::arg("vw") = 0.3,
           py::arg("cs") = std::sqrt(1. / 3.))
      .def("GW_sound_wave_legacy", &GravWaveCalculator::GW_sound_wave_legacy, py::arg("f"), py::arg("alpha"),
           py::arg("beta_H"), py::arg("T_ref"), py::arg("g_eff"), py::arg("vw") = 0.3, py::arg("cs") = std::sqrt(1. / 3.))
      .def("GW_turbulence_legacy", &GravWaveCalculator::GW_turbulence_legacy, py::arg("f"), py::arg("alpha"),
           py::arg("beta_H"), py::arg("T_ref"), py::arg("g_eff"), py::arg("vw") = 0.3, py::arg("cs") = std::sqrt(1. / 3.))
      .def("fit_omega",
           py::overload_cast<double, double, double, double, double, double, double, double, double>(
               &GravWaveCalculator::fit_omega, py::const_),
           py::arg("f"), py::arg("alpha"), py::arg("beta_H"), py::arg("T_ref"), py::arg("T_reh"), py::arg("vw"),
           py::arg("cs"), py::arg("g_eff"), py::arg("h_eff"), "Total fit-formula h^2 Omega at frequency f")
      .def("fit_omega", py::overload_cast<double, TransitionMilestone>(&GravWaveCalculator::fit_omega, py::const_),
           py::arg("f"), py::arg("milestone"))
      .def("get_SNR",
           py::overload_cast<double, double, double, double, double, double, double, double>(
               &GravWaveCalculator::get_SNR, py::const_),
           py::arg("alpha"), py::arg("beta_H"), py::arg("T_ref"), py::arg("T_reh"), py::arg("vw"), py::arg("cs"),
           py::arg("g_eff"), py::arg("h_eff"), long_call(), "Fit-formula SNRResult in each detector")
      .def("get_SNR", py::overload_cast<TransitionMilestone>(&GravWaveCalculator::get_SNR, py::const_),
           py::arg("milestone"), long_call(), "Fit-formula SNRResult in each detector for a milestone")
      .def("get_SNR_tabulated", &GravWaveCalculator::get_SNR_tabulated, py::arg("frequency"), py::arg("omega"),
           "SNRResult in each detector for a tabulated spectrum h^2 Omega(f)")
      .def(
          "get_detectors",
          [](const GravWaveCalculator &gw) {
            // pybind11 has no const holders; the bound Detector exposes only const methods
            std::vector<std::shared_ptr<PhaseTracer::Detector>> out;
            for (const auto &d : gw.get_detectors()) {
              out.push_back(std::const_pointer_cast<PhaseTracer::Detector>(d));
            }
            return out;
          },
          "The detectors used for every SNR calculation, in the order of GravWaveSpectrum.snr")
      .def("write_spectrum_to_text",
           py::overload_cast<const GravWaveSpectrum &, const std::string &>(&GravWaveCalculator::write_spectrum_to_text,
                                                                            py::const_),
           py::arg("spectrum"), py::arg("filename"), "Write a spectrum")
      .def("write_spectrum_to_text",
           py::overload_cast<int, const std::string &>(&GravWaveCalculator::write_spectrum_to_text, py::const_),
           py::arg("i"), py::arg("filename"), "Write the i-th spectrum")
      .def("write_spectrum_to_text",
           py::overload_cast<const std::string &>(&GravWaveCalculator::write_spectrum_to_text, py::const_),
           py::arg("filename"), "Write the total spectrum");

  cls.def_property("gw_method", &GravWaveCalculator::get_gw_method, &GravWaveCalculator::set_gw_method,
                   "Spectrum backend (a GravWaveMethod); SoundShell needs HydroGrav")
      .def("get_gw_method", &GravWaveCalculator::get_gw_method)
      .def("set_gw_method", &GravWaveCalculator::set_gw_method, py::arg("gw_method"))
      .PT_PROPERTY(GravWaveCalculator, use_legacy_gw_methods)
      .PT_PROPERTY(GravWaveCalculator, min_kRs_value)
      .PT_PROPERTY(GravWaveCalculator, max_kRs_value)
      .PT_PROPERTY(GravWaveCalculator, n_kRs_value)
      .PT_PROPERTY(GravWaveCalculator, min_frequency)
      .PT_PROPERTY(GravWaveCalculator, max_frequency)
      .PT_PROPERTY(GravWaveCalculator, num_frequency)
      .PT_PROPERTY(GravWaveCalculator, num_frequency_ssm)
      .PT_PROPERTY(GravWaveCalculator, T_threshold_bubble_collision)
      .PT_PROPERTY(GravWaveCalculator, h_dVdT)
      .PT_PROPERTY(GravWaveCalculator, h_dSdT)
      .PT_PROPERTY(GravWaveCalculator, np_dSdT)
      .PT_PROPERTY(GravWaveCalculator, default_milestone)
      .PT_PROPERTY(GravWaveCalculator, include_col_and_turb_in_ssm)
      .PT_PROPERTY(GravWaveCalculator, g_0)
      .PT_PROPERTY(GravWaveCalculator, h_0)
      .PT_PROPERTY(GravWaveCalculator, g_eff)
      .PT_PROPERTY(GravWaveCalculator, h_eff)
      .PT_PROPERTY(GravWaveCalculator, omega_hsq_neutrino)
      .PT_PROPERTY(GravWaveCalculator, D)
      .PT_PROPERTY(GravWaveCalculator, vw)
      .PT_PROPERTY(GravWaveCalculator, epsilon)
      .PT_PROPERTY(GravWaveCalculator, SNR_steps_per_decade);

  cls.def("__repr__", &repr_from_stream<GravWaveCalculator>);

  def_config_apply<PhaseTracer::GravWaveConfig, GravWaveCalculator>("GravWaveCalculator");
}
