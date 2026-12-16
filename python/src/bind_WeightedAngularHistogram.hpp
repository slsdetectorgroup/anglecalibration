#pragma once

#include "PhotonCountCorrection.hpp"
#include "WeightedAngularHistogram.hpp"

#include <pybind11/numpy.h>
#include <pybind11/pybind11.h>

#include "np_helpers.hpp"

namespace py = pybind11;

using namespace angcal;

void define_WeightedAngularHistogram_binding(py::module &m) {

    py::enum_<MythenParameters>(m, "MythenParameters", R"(
        Parameter set of the MythenDetector used to calculate the diffraction
        angles.
        )")
        .value("BCPARAMETERS", MythenParameters::BCPARAMETERS)
        .value("DGPARAMETERS", MythenParameters::DGPARAMETERS);

    py::class_<WeightedAngularHistogram>(m, "WeightedAngularHistogram", R"(
        Weighted Angular Histogram of photon counts redistributed to a fixed angle width histogram.
        Stores the 0-2 order weighted moments of the photon counts.
        )")

        // only a view of bad_channels is stored: noconvert prevents a view of a
        // temporary, keep_alive ties the lifetime of bad_channels to self
        .def(py::init([](std::shared_ptr<MythenDetector> mythen_detector,
                         const HistogramMetaData &histogram_meta_data,
                         py::array_t<bool> bad_channels) {
                 auto bad_channels_view = make_view_1d(bad_channels);
                 if (bad_channels_view.size() !=
                     mythen_detector->num_strips()) {
                     throw py::value_error(
                         fmt::format("Expected bad_channels of size {}, got {}",
                                     mythen_detector->num_strips(),
                                     bad_channels_view.size()));
                 }
                 return WeightedAngularHistogram(
                     mythen_detector, histogram_meta_data, bad_channels_view);
             }),
             py::arg("mythen_detector").none(false),
             py::arg("histogram_meta_data"),
             py::arg("bad_channels").noconvert(), py::keep_alive<1, 4>(), R"(
             Parameters
             ----------
             mythen_detector: MythenDetector
                detector geometry and specifications used to calculate the diffraction angles (not copied - changes are reflected)
             histogram_meta_data: HistogramMetaData
                angular range and bin width of fixed angle width histogram
             bad_channels: numpy.ndarray of bool, shape (n_channels,), C-contiguous
                ``True`` if the channel is bad, otherwise ``False`` (non-owning view, not copied - changes are reflected)
             )")

        .def(
            "accumulate_frame",
            [](WeightedAngularHistogram &self,
               py::array_t<uint32_t> photon_counts, const size_t module_index,
               const double detector_angle,
               const CalibrationPhotonCountCorrection &photon_correction,
               const MythenParameters mythen_parameters) {
                auto photon_counts_view = make_view_1d(photon_counts);
                if (module_index >=
                    static_cast<size_t>(photon_counts_view.size() /
                                        MythenDetector::strips_per_module())) {
                    throw py::index_error(fmt::format(
                        "module_index {} out of range for photon_counts of "
                        "size {}",
                        module_index, photon_counts_view.size()));
                }
                if (mythen_parameters == MythenParameters::BCPARAMETERS) {
                    self.accumulate_frame<MythenParameters::BCPARAMETERS>(
                        photon_counts_view, module_index, detector_angle,
                        photon_correction);
                } else {
                    self.accumulate_frame<MythenParameters::DGPARAMETERS>(
                        photon_counts_view, module_index, detector_angle,
                        photon_correction);
                }
            },
            py::arg("photon_counts").noconvert(), py::arg("module_index"),
            py::arg("detector_angle"), py::arg("photon_correction"),
            py::arg("mythen_parameters") = MythenParameters::DGPARAMETERS, R"(
            redistribute the photon counts of one module of a frame to the fixed angle width histogram and update the weighted moments

            Parameters
            ----------
            photon_counts: numpy.ndarray of uint32, shape (n_channels,), C-contiguous
                photon counts of the frame (entire detector)
            module_index: int
                index of module to accumulate
            detector_angle: float
                detector angle of the frame [degrees]
            photon_correction: CalibrationPhotonCountCorrection
                correction applied to the photon counts of each strip
            mythen_parameters: MythenParameters
                parameter set used to calculate the diffraction angles (default: DGPARAMETERS)
            )")

        .def(
            "accumulate_frame",
            [](WeightedAngularHistogram &self,
               py::array_t<uint32_t> photon_counts, const size_t module_index,
               const double detector_angle,
               const ConversionPhotonCountCorrection &photon_correction,
               const MythenParameters mythen_parameters) {
                auto photon_counts_view = make_view_1d(photon_counts);
                if (module_index >=
                    static_cast<size_t>(photon_counts_view.size() /
                                        MythenDetector::strips_per_module())) {
                    throw py::index_error(fmt::format(
                        "module_index {} out of range for photon_counts of "
                        "size {}",
                        module_index, photon_counts_view.size()));
                }
                if (mythen_parameters == MythenParameters::BCPARAMETERS) {
                    self.accumulate_frame<MythenParameters::BCPARAMETERS>(
                        photon_counts_view, module_index, detector_angle,
                        photon_correction);
                } else {
                    self.accumulate_frame<MythenParameters::DGPARAMETERS>(
                        photon_counts_view, module_index, detector_angle,
                        photon_correction);
                }
            },
            py::arg("photon_counts").noconvert(), py::arg("module_index"),
            py::arg("detector_angle"), py::arg("photon_correction"),
            py::arg("mythen_parameters") = MythenParameters::DGPARAMETERS, R"(
            redistribute the photon counts of one module of a frame to the fixed angle width histogram and update the weighted moments

            Parameters
            ----------
            photon_counts: numpy.ndarray of uint32, shape (n_channels,), C-contiguous
                photon counts of the frame (entire detector)
            module_index: int
                index of module to accumulate
            detector_angle: float
                detector angle of the frame [degrees]
            photon_correction: ConversionPhotonCountCorrection
                correction applied to the photon counts of each strip
            mythen_parameters: MythenParameters
                parameter set used to calculate the diffraction angles (default: DGPARAMETERS)
            )")

        .def("reset", &WeightedAngularHistogram::reset,
             R"(reset the weighted moments and number of contributions)")

        .def(
            "weighted_average",
            [](const WeightedAngularHistogram &self) {
                auto result = new NDArray<double, 1>(self.weighted_average());
                return return_image_data(result);
            },
            R"(
            compute the weighted average for each fixed angle width bin

            Returns
            -------
            numpy.ndarray of float64, shape (num_bins,)
                weighted average (-1.0 for bins without contributions)
            )")

        .def(
            "weighted_average_and_error",
            [](const WeightedAngularHistogram &self) {
                auto result =
                    new NDArray<double, 2>(self.weighted_average_and_error());
                return return_image_data(result);
            },
            R"(
            compute the weighted average and error for each fixed angle width bin

            Returns
            -------
            numpy.ndarray of float64, shape (num_bins, 2)
                weighted average (-1.0 for bins without contributions) and error
            )")

        .def_property_readonly(
            "weighted_moments",
            [](const WeightedAngularHistogram &self) {
                auto result = new NDArray<double, 2>(self.weighted_moments());
                return return_image_data(result);
            },
            R"(
            numpy.ndarray of float64, shape (num_bins, 3): sum of statistical weights, sum of weighted photon counts and sum of weighted squared photon counts for each fixed angle width bin (-1.0 for bins not covered), copy
            )")

        .def_property_readonly(
            "num_contributions",
            [](const WeightedAngularHistogram &self) {
                auto result = new NDArray<size_t, 1>(self.num_contributions());
                return return_image_data(result);
            },
            R"(
            numpy.ndarray of uint64, shape (num_bins,): number of contributions to each fixed angle width bin, copy
            )");
}
