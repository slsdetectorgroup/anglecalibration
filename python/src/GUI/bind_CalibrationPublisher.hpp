#include "GUI/CalibrationPublisher.hpp"

#include "GUI/CalibrationStep.hpp"
#include "GUI/ZmqStreamingHelpers.hpp"
#include <pybind11/pybind11.h>

namespace py = pybind11;

using namespace angcal;

void define_CalibrationPublisher_binding(py::module &m) {

    py::enum_<CalibrationStage>(m, "CalibrationStage", R"(
        Optimization stage of the angle calibration.
        )")
        .value("COUPLED_PARAMETERS", CalibrationStage::COUPLED_PARAMETERS,
               "optimization of module center distance L and angle delta")
        .value("OFFSET", CalibrationStage::OFFSET,
               "optimization of angle between module center and beam (psi)");

    py::enum_<MessageType>(m, "MessageType", R"(
        Message type sent by the CalibrationPublisher.
        )")
        .value("SETUP", MessageType::SETUP, "setup message")
        .value("CALIBRATIONSTEP", MessageType::CALIBRATIONSTEP,
               "calibration step message")
        .value("FINISHED", MessageType::FINISHED, "finished message");

    py::class_<CalibrationPublisher>(m, "CalibrationPublisher", R"(
        streams the calibration process over ZeroMQ to an observer e.g. the
        :py:class:`~angcal.CalibrationViewer`. Pass it to
        :py:meth:`~angcal.AngleCalibration.calibrate`. Does nothing if
        angle_calibration was built without streaming support
        (see ``angcal.streaming_supported``).
        )")
        .def(py::init<>())
        .def(py::init<const std::string &, uint16_t>(),
             py::arg("host") = "localhost", py::arg("port") = 5555, R"(
             Sends block until the observer has taken the previous message,
             so the calibration runs at the pace of the observer and no
             message is lost. If the observer disconnects (e.g. the window is
             closed), streaming is disabled and the calibration continues.

             Parameters
             ----------
             host : str
                 IP address or hostname of the observer (default "localhost")
             port : int
                 Port the observer binds to (default 5555)
             )")
        .def_property_readonly("endpoint", &CalibrationPublisher::endpoint,
                               "str: endpoint the publisher is connected to")
        .def_property_readonly(
            "is_active", &CalibrationPublisher::is_active,
            "bool: False if streaming is disabled or a send failed");
}