#include "bind_AngleCalibration.hpp"
#include "bind_AngleConversion.hpp"
#include "bind_CalibrationPublisher.hpp"
#include "bind_CalibrationViewer.hpp"
#include "bind_FlatField.hpp"
#include "bind_MythenDetector.hpp"
#include "bind_MythenFileReader.hpp"
#include "bind_Parameters.hpp"
#include "bind_PhotonCountCorrection.hpp"
#include "bind_WeightedAngularHistogram.hpp"

// Pybind stuff
#include <pybind11/pybind11.h>
#include <pybind11/stl.h>

namespace py = pybind11;

PYBIND11_MODULE(_angcal, m) {
#ifdef ANGCAL_STREAMING
    m.attr("streaming_supported") = true;
#else
    m.attr("streaming_supported") = false;
#endif
    // publisher first: used in signatures of AngleCalibration and
    // CalibrationViewer
    define_CalibrationPublisher_binding(m);
    define_CalibrationViewer_binding(m);
    define_AngleCalibration_binding(m);
    define_AngularConversion_binding(m);
    define_MythenDetector_binding(m);
    define_FlatField_binding(m);
    define_EpicsMythenHeader_bindings(m);
    define_MythenFrame_bindings(m);
    define_MythenFileReader_bindings(m);
    define_Parameters_binding(m);
    define_CalibrationPhotonCountCorrection_binding(m);
    define_WeightedAngularHistogram_binding(m);
}