
#include "AngleCalibration.hpp"
#include "CalibrationPublisher.hpp"
#include <filesystem>
#include <pybind11/numpy.h>
#include <pybind11/pybind11.h>
#include <pybind11/stl.h>
#include <pybind11/stl/filesystem.h>

#include "np_helpers.hpp"

namespace py = pybind11;

using namespace angcal;

void define_AngleCalibration_binding(py::module &m) {

    py::class_<CalibrationPublisher>(m, "CalibrationPublisher", R"(
        streams the calibration process over ZeroMQ to an observer e.g. the
        :py:class:`~angcal.CalibrationViewer`. Pass it to
        :py:meth:`~angcal.AngleCalibration.calibrate`. Does nothing if
        angle_calibration was built without streaming support
        (see ``angcal.streaming_supported``).
        )")
        .def(py::init<>())
        .def(py::init<const std::string &, int>(), py::arg("endpoint"),
             py::arg("send_timeout_ms") = 5000, R"(
             Parameters
             ----------
             endpoint : str
                 ZMQ endpoint the observer binds to e.g. "tcp://127.0.0.1:5555"
             send_timeout_ms : int
                 timeout for sending a message [ms]. If the observer does not
                 receive a message in time, streaming is disabled.
             )")
        .def_property_readonly("endpoint", &CalibrationPublisher::endpoint,
                               "str: endpoint the publisher is connected to")
        .def_property_readonly(
            "is_active", &CalibrationPublisher::is_active,
            "bool: False if streaming is disabled or a send failed");

    py::class_<AngleCalibration>(m, "AngleCalibration")
        .def(py::init<std::shared_ptr<MythenDetector>,
                      std::shared_ptr<FlatField>>(),
             py::arg("MythenDetector"), py::arg("FlatField"), R"(
             Parameters
             ----------
             MythenDetector: MythenDetector 
                storing all mythen specific parameters
             FlatField: FlatField 
                class storing inverse normalized flatfield
             )")

        .def_property("histogram_bin_width",
                      &AngleCalibration::get_histogram_bin_width,
                      &AngleCalibration::set_histogram_bin_width, R"(
                      bin width of fixed angle width histogram [degrees]
                      default: '0.0036°')")

        .def_property("base_peak_ROI_width",
                      &AngleCalibration::get_base_peak_ROI_width,
                      &AngleCalibration::set_base_peak_ROI_width, R"(
                      width of base peak region of interest [degrees]
                      e.g. [base_peak - base_peak_ROI_width, base_peak + base_peak_ROI_width] given in angles
                      default: '0.05°')")

        .def_property_readonly("base_peak_ROI_num_bins",
                               &AngleCalibration::get_base_peak_ROI_num_bins,
                               R"(
                             number of bins covered by base peak region of interest
                             default: '101' bins)")

        .def_property_readonly(
            "num_fixed_angle_width_bins",
            &AngleCalibration::num_fixed_angle_width_bins,
            R"(number of bins in fixed angle width histogram)")

        .def_property(
            "angular_range",
            [](AngleCalibration &self) { return self.get_angular_range(); },
            [](AngleCalibration &self, std::pair<double, double> angle_range) {
                self.set_angular_range(angle_range.first, angle_range.second);
            },
            R"(
            tuple of float (min_angle, max_angle): angular range for conversion [degrees]
            )")

        .def_property_readonly(
            "DGparameters",
            [](AngleCalibration &self) {
                auto DGparameters =
                    new NDArray<double, 2>(self.get_DGparameters().parameters);
                return return_image_data(DGparameters);
            },
            R"(
            DG parameters for each module

            Returns
            -------
            numpy.ndarray of float, shape (n_modules, 3)
                Each row corresponds to a module and contains the parameters:
                [center, conversion, offset]
            )")

        .def_property("base_peak_angle", &AngleCalibration::get_base_peak_angle,
                      &AngleCalibration::set_base_peak_angle,
                      R"(center of chosen base peak for calibration [degrees])
            )")

        .def(
            "base_peak_is_in_module",
            [](AngleCalibration &self, const size_t module_index,
               const double detector_angle) {
                return self.base_peak_is_in_module(module_index,
                                                   detector_angle);
            },
            py::arg("module_index"), py::arg("detector_angle"),
            R"(
            check if base peak ROI is contained within module region
            
            Parameters
            ----------

            module_index : int
                Index of the module.
            detector_angle : double
                Detector position, measured as the offset of the first strip from
                the default detector position [degrees].

            Returns
            -------

            bool
                True if the base peak ROI lies inside the module region, False otherwise.)")

        .def(
            "module_is_disconnected",
            [](AngleCalibration &self, const size_t module_index) {
                return self.module_is_disconnected(module_index);
            },
            py::arg("module_index"),
            R"(
            check if a module only has bad channels or is disconnected 

            Parameters
            ----------
            module_index : int
                Index of the module.
            Returns
            -------
            bool
                True if module is disconnected, False otherwise.
            )")

        .def_property(
            "bad_channels",
            [](AngleCalibration &self) {
                auto bad_channels =
                    new NDArray<bool, 1>(self.get_bad_channels());
                return return_image_data(bad_channels);
            },
            [](AngleCalibration &self,
               py::array_t<bool, py::array::c_style> bad_channels) {
                auto temp_array = make_view_1d(bad_channels);
                self.set_bad_channels(
                    temp_array); // second copy TODO im copying twice
            },
            R"(
            numpy.ndarray of bool, shape (n_channels,) : Each element is ``True`` if the channel is bad, otherwise ``False``. Expected size is the number of channels/strips in the detector.
            )")

        .def(
            "calibrate",
            [](AngleCalibration &self,
               py::array_t<uint32_t, py::array::c_style> frames,
               py::array_t<double, py::array::c_style> detector_angles,
               const double base_peak_angle, const size_t module_index,
               CalibrationPublisher *publisher) {
                auto frames_view = make_view_2d(frames);
                auto detector_angles_view = make_view_1d(detector_angles);
                self.calibrate(frames_view, detector_angles_view,
                               base_peak_angle, module_index, publisher);
            },
            py::arg("frames"), py::arg("detector_angles"),
            py::arg("base_peak_angle"), py::arg("module_index"),
            py::arg("publisher") = nullptr,
            R"(
            calibrates BC parameters for respective module

            Parameters
            ----------

            frames: numpy.ndarray of uint32, shape (n_frames, n_channels)
                Array of photon counts for each acquisition frame and channel. (acquisitions need to be ordered by motor position)
            detector_angles: numpy.ndarray of double, shape (n_frames,)
                Array of motor positions corresponding to each frame.
            base_peak_angle: float
                Angle of base peak center [degree].
            module_index: int
                Index of module
            publisher: CalibrationPublisher, optional
                streams the calibration process to an observer e.g. the
                :py:class:`~angcal.CalibrationViewer`. None disables streaming.
            )")

        .def(
            "calibrate",
            [](AngleCalibration &self,
               py::array_t<uint32_t, py::array::c_style> frames,
               py::array_t<double, py::array::c_style> detector_angles,
               const double base_peak_angle, CalibrationPublisher *publisher) {
                auto frames_view = make_view_2d(frames);
                auto detector_angles_view = make_view_1d(detector_angles);
                self.calibrate(frames_view, detector_angles_view,
                               base_peak_angle, publisher);
            },
            py::arg("frames"), py::arg("detector_angles"),
            py::arg("base_peak_angle"), py::arg("publisher") = nullptr,
            R"(
            calibrates BC parameters for all modules

            Parameters
            ----------
            frames : numpy.ndarray of uint32, shape (n_frames, n_channels)
                Array of photon counts for each acquisition frame and channel. (acquisitions need to be ordered by motor position)
            detector_angles : numpy.ndarray of double, shape (n_frames,)
                Array of motor positions corresponding to each frame.
            base_peak_angle : double
                angle of base peak center [degree]
            publisher : CalibrationPublisher, optional
                streams the calibration process to an observer e.g. the
                :py:class:`~angcal.CalibrationViewer`. None disables streaming.
            )");

}
