#include "GUI/CalibrationViewer.hpp"

#include <pybind11/pybind11.h>

#include <chrono>
#include <thread>

namespace py = pybind11;

using namespace angcal;

/**
 * @brief waits for the display process to exit while allowing python to handle
 * signals (e.g. Ctrl-C)
 */
inline void wait_for_gui_to_be_closed(CalibrationViewer &viewer) {
    while (true) {
        {
            py::gil_scoped_release release;

            if (viewer.poll()) {
                return;
            }

            std::this_thread::sleep_for(std::chrono::milliseconds(20));
        }

        // checked for external Ctrl-C
        if (PyErr_CheckSignals() != 0) {
            throw py::error_already_set();
        }
    }
}

void define_CalibrationViewer_binding(py::module &m) {

    py::class_<CalibrationViewer>(m, "CalibrationViewer", R"(
        Display window visualizing the angle calibration process.

        Spawns a separate python process (``python -m angcal.CalibrationGUI``)
        running a pyqtgraph window. The display process binds a ZMQ socket to
        ``endpoint`` and receives the messages of a
        :py:class:`~angcal.CalibrationPublisher` connected to the same endpoint
        (see :py:meth:`create_publisher`). For every calibration step the base
        peak region of each frame with base peak overlap is plotted.

        Requires pyqtgraph, pyzmq and a Qt binding (e.g. PySide6) and
        angcal built with streaming support (``angcal.streaming_supported``).

        Use it as a context manager:

        .. code-block:: python

            with CalibrationViewer() as viewer:
                anglecalibration.calibrate(frames, detector_angles, base_peak_angle,
                                           publisher=viewer.create_publisher())
            # waits here until the window is closed (wait_on_exit=True)
        )")

        .def(py::init([](const std::string &host, const uint16_t port,
                         const bool wait_on_exit, const int startup_check_ms) {
                 py::gil_scoped_release release;
                 return std::make_unique<CalibrationViewer>(
                     host, port, wait_on_exit, startup_check_ms);
             }),
             py::arg("host") = "localhost", py::arg("port") = 5555,
             py::arg("wait_on_exit") = true, py::arg("startup_check_ms") = 2000,
             R"(
             Starts the display process (``python -m angcal.CalibrationGUI``,
             with ``python`` taken from ``PATH``) and checks that it does not
             exit during startup.

             Parameters
             ----------
             host : str
                 IP address or hostname of the display process (default "localhost")
             port : int
                 Port the display process binds to (default 5555)
             wait_on_exit : bool
                 if True, leaving the ``with`` block waits until the window is
                 closed, otherwise the window is closed immediately
             startup_check_ms : int
                 time the display process is watched for an early exit [ms]
                 (the reason is printed to stderr by the display process)

             Raises
             ------
             RuntimeError
                 if the display process could not be started or exited within
                 ``startup_check_ms`` (e.g. endpoint already in use, pyqtgraph
                 not installed)
             )")

        .def(
            "__enter__",
            [](CalibrationViewer &self) -> CalibrationViewer & { return self; },
            py::return_value_policy::reference)

        .def(
            "__exit__",
            [](CalibrationViewer &self, py::object exc_type,
               [[maybe_unused]] py::object exc_value,
               [[maybe_unused]] py::object traceback) {
                if (exc_type.is_none() && self.wait_on_exit()) {
                    try {
                        wait_for_gui_to_be_closed(self);
                    } catch (py::error_already_set &) {
                        py::gil_scoped_release release;
                        self.close();
                        throw;
                    }
                } else {
                    py::gil_scoped_release release;
                    self.close();
                }
                return false;
            },
            py::arg("exc_type"), py::arg("exc_value"), py::arg("traceback"))

        .def("create_publisher", &CalibrationViewer::create_publisher, R"(
            Creates a publisher connected to the display process. Pass it to
            :py:meth:`~angcal.AngleCalibration.calibrate`. The calibration
            waits for the display process to take each message and continues
            without streaming once the window is closed.

            Returns
            -------
            CalibrationPublisher
            )")

        .def("wait", &wait_for_gui_to_be_closed,
             "Blocks until the display window is closed.")

        .def(
            "close",
            [](CalibrationViewer &self, const int grace_period_ms) {
                py::gil_scoped_release release;
                self.close(grace_period_ms);
            },
            py::arg("grace_period_ms") = 2000,
            "Closes the display window (terminates the display process).")

        .def_property_readonly("host", &CalibrationViewer::host,
                               "str: host the display process is bound to")

        .def_property_readonly("port", &CalibrationViewer::port,
                               "int: port the display process is bound to")

        .def_property_readonly("is_running", &CalibrationViewer::is_running,
                               "bool: True if the display window is open")

        .def_property_readonly("pid", &CalibrationViewer::pid,
                               "int: process id of the display process")

        .def_property(
            "wait_on_exit",
            py::overload_cast<>(&CalibrationViewer::wait_on_exit, py::const_),
            py::overload_cast<bool>(&CalibrationViewer::wait_on_exit),
            "bool: if True, leaving the ``with`` block waits until the window "
            "is closed");
}
