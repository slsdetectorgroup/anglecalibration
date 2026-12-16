#pragma once

#include "PhotonCountCorrection.hpp"

#include <pybind11/numpy.h>
#include <pybind11/pybind11.h>

#include "np_helpers.hpp"

namespace py = pybind11;

using namespace angcal;

void define_PhotonCountCorrection_binding(py::module &m) {

    py::class_<CalibrationPhotonCountCorrection>(
        m, "CalibrationPhotonCountCorrection", R"(
        Photon count correction used during angle calibration
        (mighells statistics, transverse width, flatfield).
        )")

        // only a view of flatfield is stored: noconvert prevents a view of a
        // temporary, keep_alive ties the lifetime of flatfield to self
        .def(py::init([](std::shared_ptr<MythenDetector> mythen_detector,
                         py::array_t<double> flatfield) {
                 auto flatfield_view = make_view_2d(flatfield);
                 if (flatfield_view.shape(0) != mythen_detector->num_strips() ||
                     flatfield_view.shape(1) != 2) {
                     throw py::value_error(fmt::format(
                         "Expected flatfield of shape ({}, 2), got ({}, {})",
                         mythen_detector->num_strips(), flatfield_view.shape(0),
                         flatfield_view.shape(1)));
                 }
                 return std::make_unique<CalibrationPhotonCountCorrection>(
                     mythen_detector, flatfield_view);
             }),
             py::arg("mythen_detector").none(false),
             py::arg("flatfield").noconvert(), py::keep_alive<1, 3>(), R"(
             Parameters
             ----------
             mythen_detector: MythenDetector
                detector geometry and specifications, the BC parameters are used to calculate the transverse width (not copied - changes are reflected)
             flatfield: numpy.ndarray of float64, shape (n_channels, 2), C-contiguous
                normalized flatfield and its standard deviation (not copied - changes are reflected)
             )")

        .def("__call__", &CalibrationPhotonCountCorrection::operator(),
             py::arg("photon_count"), py::arg("global_strip_index"), R"(
             correct the photon counts of a single strip

             Parameters
             ----------
             photon_count: int
                measured photon counts of strip
             global_strip_index: int
                global strip index of detector (module_index * 1280 + strip_index), not bounds checked

             Returns
             -------
             tuple of (float, float)
                corrected photon counts and propagated variance
                ((0.0, 0.0) if the flatfield value of the strip is <= 0.1)
             )");

    py::class_<ConversionPhotonCountCorrection>(
        m, "ConversionPhotonCountCorrection", R"(
        Photon count correction used during angular conversion
        (mighells statistics, rate, incident intensity, transverse width, flatfield).

        ``exposure_time`` and ``incident_intensity`` are acquisition dependent and have to be set for every frame.
        )")

        // only a view of flatfield is stored: noconvert prevents a view of a
        // temporary, keep_alive ties the lifetime of flatfield to self
        .def(py::init([](std::shared_ptr<MythenDetector> mythen_detector,
                         py::array_t<double> flatfield,
                         const double scale_factor) {
                 auto flatfield_view = make_view_2d(flatfield);
                 if (flatfield_view.shape(0) != mythen_detector->num_strips() ||
                     flatfield_view.shape(1) != 2) {
                     throw py::value_error(fmt::format(
                         "Expected flatfield of shape ({}, 2), got ({}, {})",
                         mythen_detector->num_strips(), flatfield_view.shape(0),
                         flatfield_view.shape(1)));
                 }
                 return std::make_unique<ConversionPhotonCountCorrection>(
                     mythen_detector, flatfield_view, scale_factor);
             }),
             py::arg("mythen_detector").none(false),
             py::arg("flatfield").noconvert(), py::arg("scale_factor") = 1.0,
             py::keep_alive<1, 3>(), R"(
             Parameters
             ----------
             mythen_detector: MythenDetector
                detector geometry and specifications, the DG parameters are used to calculate the transverse width (not copied - changes are reflected)
             flatfield: numpy.ndarray of float64, shape (n_channels, 2), C-contiguous
                normalized flatfield and its standard deviation (not copied - changes are reflected)
             scale_factor: float
                scale factor to scale incident intensity to a reasonable scale e.g. incident intensity of first acquisition (default: 1.0)
             )")

        .def("__call__", &ConversionPhotonCountCorrection::operator(),
             py::arg("photon_count"), py::arg("global_strip_index"), R"(
             correct the photon counts of a single strip

             Parameters
             ----------
             photon_count: int
                measured photon counts of strip
             global_strip_index: int
                global strip index of detector (module_index * 1280 + strip_index), not bounds checked

             Returns
             -------
             tuple of (float, float)
                corrected photon counts and propagated variance
                ((0.0, 0.0) if photon_count is 0 or the flatfield value of the strip is <= 0.1)

             Raises
             ------
             RuntimeError
                if photon_count is not 0 and exposure_time or incident_intensity is 0 (not set)
             )")

        .def_readwrite("scale_factor",
                       &ConversionPhotonCountCorrection::scale_factor,
                       R"(scale factor for incident intensity correction)")

        .def_readwrite("exposure_time",
                       &ConversionPhotonCountCorrection::exposure_time,
                       R"(exposure time of current acquisition [s])")

        .def_readwrite("incident_intensity",
                       &ConversionPhotonCountCorrection::incident_intensity,
                       R"(incident intensity of current acquisition)");
}
