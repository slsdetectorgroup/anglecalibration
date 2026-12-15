#pragma once

#include "PhotonCountCorrection.hpp"

#include <pybind11/numpy.h>
#include <pybind11/pybind11.h>

#include "np_helpers.hpp"

namespace py = pybind11;

using namespace angcal;

void define_CalibrationPhotonCountCorrection_binding(py::module &m) {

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
}
