"""
Display process of :py:class:`angcal.CalibrationViewer`.

Started by the C++ ``CalibrationViewer`` as::

    python -m angcal.CalibrationGUI <endpoint> --status-fd <fd>

Binds a ZMQ PULL socket to ``endpoint``, receives the messages sent by a
``CalibrationPublisher`` and plots them with pyqtgraph. Reports ``READY`` (or
``ERROR <message>``) on the file descriptor ``fd`` once the socket is bound.

The next message is only received once the previous one was shown (see
``MessageReceiver``). The publisher blocks until then, so the calibration runs
at the pace of the display. Closing the window disconnects the socket, and the
calibration continues without streaming.

Message format (see CalibrationPublisher.cpp and ZmqStreamingHelpers.hpp):
part 0 is a JSON header ``{"message_type": int, "fields": [...]}``, the
following parts are the raw (C-order) arrays in the order given by
``_ARRAY_ORDER``.
"""

import argparse
import json
import math
import os
import signal
import sys
import time
from enum import Enum

from angcal.MessageDecoder import decode_message, DecodingError, SetupMessage, StepMessage, FinishedMessage
from angcal import MythenParameters, CalibrationStage, WeightedAngularHistogram, CalibrationPhotonCountCorrection

from angcal import MythenDetector, HistogramMetaData

import numpy as np

import zmq

import pyqtgraph as pg
from pyqtgraph.Qt import QtCore, QtGui, QtWidgets

# highlights everything belonging to the offset stage
_OFFSET_COLOR = (214, 39, 40)

def bin_centers(histogram_meta_data):
    """
    diffraction angles of the bin centers of the fixed angle width histogram
    (bins are aligned to multiples of the bin width, see WeightedAngularHistogram.cpp)
    """
    bin_width = histogram_meta_data.bin_width
    first_bin = int(histogram_meta_data.angular_range[0] / bin_width)
    num_bins = histogram_meta_data.num_fixed_angle_width_bins
    return (np.arange(num_bins) + first_bin) * bin_width

class MessageReceiver(QtCore.QObject):
    """
    receives the messages of the CalibrationPublisher in the GUI thread

    A message (list[bytes] e.g. header and arrays) is only received after the
    previous one was handled and shown for at least ``min_display_ms``. Until
    then it stays in the socket, and the publisher (blocking send, high water
    mark 1) waits, so the calibration runs at the pace of the display and no
    message is lost. No thread or queue is needed: ``handle_message`` runs in
    the GUI thread, where Qt widgets may be accessed.

    While paused (``set_paused(True)``) no message is received: it stays in the
    socket and the publisher blocks, so the calibration waits until resumed.
    """

    def __init__(self, socket, handle_message, min_display_ms=400, idle_poll_ms=50, parent=None):
        """
        socket: bound zmq PULL socket
        handle_message: called with every received message (list[bytes])
        min_display_ms: minimum time between handling two messages [ms]
        idle_poll_ms: interval to check for a new message if none is pending [ms]
        """
        super().__init__(parent)
        self._socket = socket
        self._handle_message = handle_message
        self._min_display_ms = min_display_ms
        self._idle_poll_ms = idle_poll_ms
        self._paused = False

        self._timer = QtCore.QTimer(self)
        self._timer.setSingleShot(True)
        self._timer.timeout.connect(self._receive)

    def start(self):
        self._timer.start(0)

    def stop(self):
        """stops receiving, the socket can be closed afterwards"""
        self._timer.stop()

    def set_paused(self, paused):
        """pauses (True) or resumes (False) receiving messages"""
        self._paused = paused
        if paused:
            self._timer.stop()
        else:
            self._timer.start(0)

    def _receive(self):

        if self._paused:
            return

        try:
            message = self._socket.recv_multipart(zmq.NOBLOCK)
        except zmq.Again:
            self._timer.start(self._idle_poll_ms)
            return

        start = time.monotonic()
        self._handle_message(message)
        elapsed_ms = (time.monotonic() - start) * 1000.0

        # the next message is received after the current one was shown long enough
        self._timer.start(max(0, int(self._min_display_ms - elapsed_ms)))


class StepInfoPanel(QtWidgets.QWidget):
    """
    panel with information about the current calibration step, including module index,
    coupled parameters, offset parameters, and status messages.
    """

    # columns of the BC parameters (BCParameters in Parameters.hpp)
    _BC_PARAMETER_NAMES = [
        ("angle_center_module_normal", "δ"),
        ("module_center_sample_distance", "L"),
        ("angle_center_beam", "ψ"),
    ]

    _INFO_FONT_SIZE = 14  # pt, font size of the info panel

    _MODULE_INDEX_FONT_SIZE = 16  # pt

    _NO_VALUE = "–"  # shown in the info panel fields before a value was received

    def __init__(self, parent=None):
        super().__init__(parent)

        self.setMinimumWidth(420)
        font = QtGui.QFont(self.font())
        font.setPointSize(self._INFO_FONT_SIZE)
        self.setFont(font)  # inherited by all child widgets
        panel_layout = QtWidgets.QVBoxLayout(self)


        # add module label
        self._module_index_label = QtWidgets.QLabel(f"module: {self._NO_VALUE}/{self._NO_VALUE}")
        module_font = QtGui.QFont(font)
        module_font.setPointSize(self._MODULE_INDEX_FONT_SIZE)
        module_font.setBold(True)
        self._module_index_label.setFont(module_font)
        panel_layout.addWidget(self._module_index_label)

        # calibration details (fixed for the whole calibration, except num_frames)
        _, _, self._detail_fields = self._add_form_box(panel_layout, "<b>Calibration Detail:</b>", [
            ("base_peak_angle", "base_peak_angle:", None),
            ("histogram_bin_width", "histogram_bin_width:", None),
            ("num_frames", "num_frames with base peak overlap:", None),
        ])

        # calibration status with one subsection per calibration stage
        _, status_box, _ = self._add_form_box(panel_layout, "<b>Calibration Status:</b>", [])
        status_form = status_box.layout()
        self._status_html = self._NO_VALUE  # last status, restored on resume
        self._status_label = QtWidgets.QLabel(f"<b>status:</b> {self._NO_VALUE}")
        self._status_label.setTextFormat(QtCore.Qt.TextFormat.RichText)
        self._status_label.setWordWrap(True)
        status_form.addRow(self._status_label)
        self._add_form_section(status_form, "Coupled Parameters (L, δ):")
        self._coupled_fields = self._add_form_rows(status_form, [
            ("num_iterations", "num_iterations:", None),
            ("chi_similarity", "chi_similarity:", None),
        ])
        self._add_form_section(status_form, "Offset Parameter (ψ):", _OFFSET_COLOR)
        self._offset_fields = self._add_form_rows(status_form, [
            ("num_iterations", "num_iterations:", None),
            ("chi_similarity", "chi_similarity:", None),
            ("difference_peak_centers", "center difference:", None),
        ])

        # BC parameters of the current module
        self._parameter_title, parameter_box, self._parameter_fields = self._add_form_box(
            panel_layout, f"<b>Module Parameters (module_idx: {self._NO_VALUE}):</b>",
            [(index, f"{symbol}:", name) for index, (name, symbol) in enumerate(self._BC_PARAMETER_NAMES)])
        # color the label of the offset parameter (last BC parameter)
        offset_label = parameter_box.layout().labelForField(
            self._parameter_fields[len(self._BC_PARAMETER_NAMES) - 1])
        offset_label.setStyleSheet(f"color: rgb{tuple(_OFFSET_COLOR)};")

        panel_layout.addStretch(1)

        # pauses receiving messages - the calibration blocks until resumed
        self.pause_button = QtWidgets.QPushButton("Pause")
        self.pause_button.setCheckable(True)
        self.pause_button.toggled.connect(self._on_pause_toggled)
        panel_layout.addWidget(self.pause_button)

    def _add_form_box(self, layout, title, rows):
        """
        adds a group box with one row per (key, label text, tooltip) to layout,
        returns (title label, box, {key: value label})
        """
        box = QtWidgets.QGroupBox()

        form = QtWidgets.QFormLayout(box)

        title_label = QtWidgets.QLabel(title)
        layout.addWidget(title_label)
        fields = self._add_form_rows(form, rows)

        layout.addWidget(box)
        return title_label, box, fields

    def _add_form_section(self, form, title, color=None):
        """adds a bold section title spanning both columns of form, optionally in color (r, g, b)"""
        label = QtWidgets.QLabel(title)
        font = QtGui.QFont(label.font())
        font.setBold(True)
        label.setFont(font)
        if color is not None:
            label.setStyleSheet(f"color: rgb{tuple(color)};")
        form.addRow(label)

    def _add_form_rows(self, form, rows):
        """
        adds one row per (key, label text, tooltip) to form,
        returns {key: value label}
        """
        value_font = QtGui.QFont(form.parentWidget().font())
        value_font.setFamily("monospace")
        value_font.setStyleHint(QtGui.QFont.StyleHint.TypeWriter)

        fields = {}
        for key, text, tooltip in rows:
            label = QtWidgets.QLabel(text)
            if tooltip is not None:
                label.setToolTip(tooltip)
            value = QtWidgets.QLabel(self._NO_VALUE)
            value.setFont(value_font)
            value.setAlignment(QtCore.Qt.AlignmentFlag.AlignRight | QtCore.Qt.AlignmentFlag.AlignVCenter)
            value.setTextInteractionFlags(QtCore.Qt.TextInteractionFlag.TextSelectableByMouse)
            form.addRow(label, value)
            fields[key] = value

        return fields

    def clear_fields(self):
        for fields in (self._coupled_fields, self._offset_fields, self._parameter_fields):
            for value in fields.values():
                value.setText(self._NO_VALUE)

    def update_calib_details(self, base_peak_angle, histogram_bin_width, total_num_modules):
        """shows the calibration settings sent in the setup message"""
        self._detail_fields["base_peak_angle"].setText(f"{base_peak_angle:.6g}°")
        self._detail_fields["histogram_bin_width"].setText(f"{histogram_bin_width:.6g}°")
        self._total_num_modules = total_num_modules

    def update_calib_step_info(self, calibration_step):
        """updates the fields of the current stage and the module parameters"""

        module_index = calibration_step.module_index
        self._shown_module_index = module_index
        self._module_index_label.setText(f"module_index: {module_index}/{self._total_num_modules}")

        self._detail_fields["num_frames"].setText(
            str(len(calibration_step.frames_with_base_peak_overlap)))

        is_offset = calibration_step.stage == CalibrationStage.OFFSET
        fields = self._offset_fields if is_offset else self._coupled_fields

        fields["num_iterations"].setText(str(calibration_step.iteration))
        fields["chi_similarity"].setText(f"{calibration_step.chi_similarity:.6g}")
        if is_offset:
            fields["difference_peak_centers"].setText(
                    f"{calibration_step.difference_peak_centers:.6g}°")

        self._parameter_title.setText(f"<b>Module Parameters (module_idx: {module_index}):</b>")
        if module_index < len(calibration_step.bc_parameters):
            parameters = calibration_step.bc_parameters[module_index]
            for index in range(len(self._BC_PARAMETER_NAMES)):
                self._parameter_fields[index].setText(f"{parameters[index]:.10g}")

    def update_calib_status(self, html):
        self._status_html = html
        self._status_label.setText(f"<b>status:</b> {html}")

    def _on_pause_toggled(self, paused):
        """shows the pause state, the previous status is restored on resume"""
        self.pause_button.setText("Resume" if paused else "Pause")
        shown = "paused" if paused else self._status_html
        self._status_label.setText(f"<b>status:</b> {shown}")

    def disable_pause(self):
        """resumes if paused and disables the pause button (e.g. once the calibration is done)"""
        self.pause_button.setChecked(False)
        self.pause_button.setEnabled(False)


class BasePeakPlots(): 

    _line_width = 0.7
    _cmap = pg.colormap.get('viridis')

    def __init__(self, graphics_layout : pg.GraphicsLayoutWidget, pos = (0, 0)):

        # for plotting
        self._photon_count_correction : CalibrationPhotonCountCorrection = None
        self._weighted_histogram : WeightedAngularHistogram = None
        self._base_peak_angle : float = None      
        self._bin_angles : np.ndarray = None

        # plotting 
        self._peak_plot = graphics_layout.addPlot(row=pos[0], col=pos[1])
        self._peak_plot.setLabel("bottom", "diffraction angle [°]")
        self._peak_plot.setLabel("left", "photon counts")
        self._peak_plot.showGrid(x=True, y=True, alpha=0.3)
        self._legend = self._peak_plot.addLegend(offset=(10, 10))

        self._base_peak_line = pg.InfiniteLine(
            angle=90, movable=False, pen=pg.mkPen((120, 120, 120), style=QtCore.Qt.PenStyle.DashLine)
        )
        self._base_peak_line.hide()
        self._peak_plot.addItem(self._base_peak_line)

    def setup(self, mythen_detector : MythenDetector, histogram_meta_data : HistogramMetaData, bad_channels : np.ndarray, flatfield : np.ndarray): 
        # keeps a reference to mythen_detector - BC parameters updated in plot_step
        self._weighted_moments = WeightedAngularHistogram(
            mythen_detector, histogram_meta_data, bad_channels)
        
        self._calibration_photon_count_correction = CalibrationPhotonCountCorrection(mythen_detector, flatfield)

        # update x-axis data for plotting 
        self._bin_angles = bin_centers(histogram_meta_data)
         

    def plot_base_peak_position(self, angle : float):
        self._base_peak_angle = angle
        self._base_peak_line.setValue(self._base_peak_angle)
        self._base_peak_line.show()
        self._peak_plot.setTitle(f"base peak {self._base_peak_angle:.4f}°")

    def plot_base_peak_curves(self, frames_with_base_peak_overlap : np.ndarray, detector_angles_with_base_peak_overlap : np.ndarray, module_index : int, color = None): 

        # if color is NONE - each plot has a different color and take the color from the colormap
       
        colors = self._cmap.getLookupTable(
            nPts= len(frames_with_base_peak_overlap),
            alpha=False,
            mode='byte'
        )

        for idx, (frame, detector_angle) in enumerate(zip(
            frames_with_base_peak_overlap,
            detector_angles_with_base_peak_overlap)):

            self._weighted_moments.accumulate_frame(
                frame,
                module_index,
                detector_angle,
                self._calibration_photon_count_correction, MythenParameters.BCPARAMETERS
            )

            curve_color = colors[idx] if color is None else color

            curve = self._peak_plot.plot(self._bin_angles, self._weighted_moments.weighted_average(), pen = pg.mkPen(color=curve_color, width = self._line_width))

            self._weighted_moments.reset()
        
        # only add the legend item for the last curve plotted
        self._legend.addItem(curve, f"module {module_index}")

    def clear_base_peak_curves(self):
        self._peak_plot.clearPlots()
        self._legend.clear()

    def show(self): 
        self._peak_plot.show()

    def hide(self):
        self._peak_plot.hide()

class ErrorPlot:

    line_width = 1 
    _color = (31, 119, 180)
    def __init__(self, graphics_layout : pg.GraphicsLayoutWidget, pos : tuple, error_label : str):

        # history 
        # store the error values of all steps
        self._error_history : list = []
        # symbol brush of each step
        self._symbol_brushes : list = []

        # plotting
        self._error_plot = graphics_layout.addPlot(row=pos[0], col=pos[1])
        self._error_plot.setLabel("bottom", "iteration")
        self._error_plot.setLabel("left", error_label)
        self._error_plot.showGrid(x=True, y=True, alpha=0.3)
        self._error_curve = self._error_plot.plot(
            pen=pg.mkPen(self._color, width=self.line_width), symbol="o", symbolSize=6,
            symbolBrush=self._color,
        )

    def update_error_plot(self, error_value, color=None):
        """appends error_value, its symbol is drawn in color (r, g, b) or the default color"""
        self._error_history.append(abs(error_value))
        self._symbol_brushes.append(pg.mkBrush(self._color if color is None else color))
        self._error_curve.setData(self._error_history, symbolBrush=self._symbol_brushes)

    def clear_error_history(self):
        self._error_history.clear()
        self._symbol_brushes.clear()

class ViewerWindow(QtWidgets.QMainWindow):
    """window plotting the base peak of each frame for every calibration step"""

    # viridis colormap at 0.2 (lilac blue) and 0.7 (green)
    _COLOR_CURRENT_MODULE = (65, 68, 135)
    _COLOR_PREV_MODULE = (122, 209, 81)

    def __init__(self, endpoint):
        super().__init__()

        print("Starting Calibration Viewer for endpoint:", endpoint)

        # calibration step information 
        self._calibration_info_panel : StepInfoPanel = None 

        self._base_peak_plots : BasePeakPlots = None

        self._chi_error_plot : ErrorPlot = None
        self._center_diff_plot : ErrorPlot = None

        self._calibration_done : bool = False

        self._prev_module_index = None
        
        self._mythen_detector : MythenDetector = None
       
        self._setup_main_window(endpoint)

    def _setup_main_window(self, endpoint):
        self.setWindowTitle(f"angcal calibration viewer - {endpoint}")
        self.resize(1300, 750)
        
        central = QtWidgets.QWidget()
        layout = QtWidgets.QHBoxLayout(central)
        self.setCentralWidget(central)

        self._calibration_info_panel = StepInfoPanel()

        layout.addWidget(self._calibration_info_panel)

        self._calibration_info_panel.update_calib_status(f"listening on {endpoint} ...")

        self._plots = pg.GraphicsLayoutWidget()
        layout.addWidget(self._plots, stretch=1)

        # add base peak plot
        self._base_peak_plots = BasePeakPlots(self._plots, pos = (0,0))

        self._chi_error_plot = ErrorPlot(self._plots, pos = (1, 0), error_label="χ similarity")
        self._center_diff_plot = ErrorPlot(self._plots, pos = (2, 0), error_label="center difference [°]")

        self._plots.ci.layout.setRowStretchFactor(0, 3)
        self._plots.ci.layout.setRowStretchFactor(1, 1)
        self._plots.ci.layout.setRowStretchFactor(2, 1)


    @property
    def info_panel(self) -> StepInfoPanel:
        return self._calibration_info_panel

    # --- message handling -------------------------------------------------

    def process_message(self, message):
        """decodes and shows one message (list[bytes]), called by the MessageReceiver"""

        try:
            decoded : SetupMessage | StepMessage | FinishedMessage = decode_message(message)
        except DecodingError as e:
            raise RuntimeError(f"calibration viewer: decoding error: {e}") # abort program 
        
        if isinstance(decoded, SetupMessage):
            self.setup_calibration(decoded)
        elif isinstance(decoded, StepMessage):
            self.process_calibration_step(decoded)
        elif isinstance(decoded, FinishedMessage):
            self.finished(decoded)

    # --- handlers -----------------------------------------------------------

    def setup_calibration(self, decoded: SetupMessage):
        """creates the detector and WeightedAngularHistogram used to redistribute the frames"""
        self._mythen_detector = decoded.mythen_detector
       
        self._base_peak_plots.setup(decoded.mythen_detector, decoded.histogram_meta_data, decoded.bad_channels, decoded.flatfield)

        # update base peak line
        self._base_peak_plots.plot_base_peak_position(decoded.base_peak_angle)

        self._calibration_info_panel.update_calib_details(
            decoded.base_peak_angle, decoded.histogram_meta_data.bin_width, self._mythen_detector.num_modules - 1)
        self._calibration_info_panel.update_calib_status(f"started")

    def process_calibration_step(self, calibration_step: StepMessage):
        """plots the base peak region of each frame with the current BC parameters"""

        # update the detector with the new BC parameters
        self._mythen_detector.BCparameters = calibration_step.bc_parameters

        if calibration_step.module_index != self._prev_module_index: 
            self._chi_error_plot.clear_error_history()
            self._center_diff_plot.clear_error_history()
            self._prev_module_index = calibration_step.module_index

        # remove curves from previous steps
        self._base_peak_plots.clear_base_peak_curves()
        self._base_peak_plots.hide()

        if calibration_step.stage == CalibrationStage.COUPLED_PARAMETERS:
            self._base_peak_plots.plot_base_peak_curves(calibration_step.frames_with_base_peak_overlap, calibration_step.detector_angles_with_base_peak_overlap, calibration_step.module_index) 
            self._chi_error_plot.update_error_plot(calibration_step.chi_similarity)
        else: # OFFSET stage or other stages
            self._base_peak_plots.plot_base_peak_curves(calibration_step.frames_with_base_peak_overlap_prev_module, calibration_step.detector_angles_with_base_peak_overlap_prev_module, calibration_step.module_index - 1, self._COLOR_PREV_MODULE) 
            self._base_peak_plots.plot_base_peak_curves(calibration_step.frames_with_base_peak_overlap, calibration_step.detector_angles_with_base_peak_overlap, calibration_step.module_index, self._COLOR_CURRENT_MODULE) 
            self._chi_error_plot.update_error_plot(calibration_step.chi_similarity, _OFFSET_COLOR)
            self._center_diff_plot.update_error_plot(calibration_step.difference_peak_centers)

        self._base_peak_plots.show()
        
        self._calibration_info_panel.update_calib_step_info(calibration_step)

    def finished(self, decoded : FinishedMessage):
        # keep the values of the last step and only mark the calibration as finished
        self._calibration_info_panel.disable_pause()
        self._calibration_info_panel.update_calib_status("done")
        self._calibration_done = True

class _StatusReporter:
    """reports READY / ERROR to the CalibrationViewer (or stdout if no fd is given)"""

    def __init__(self, fd):
        self._fd = fd

    def _write(self, line):
        if self._fd is None:
            print(line, flush=True)
            return
        try:
            os.write(self._fd, (line.replace("\n", " ") + "\n").encode())
            os.close(self._fd)
        except OSError:
            pass
        self._fd = None

    def ready(self):
        self._write("READY")

    def error(self, message):
        self._write(f"ERROR {message}")


def main(argv=None):
    parser = argparse.ArgumentParser(description="angcal calibration viewer display process")
    parser.add_argument("endpoint", help="ZMQ endpoint to bind to e.g. tcp://127.0.0.1:5555")
    parser.add_argument("--min-display-ms", type=int, default=400,
                        help="minimum time to display each calibration step [ms]")
    parser.add_argument("--status-fd", type=int, default=None,
                        help="file descriptor to report READY / ERROR on") # TODO: maybe better to have in shared memory? 
    args = parser.parse_args(argv)

    # TODO: have option to use it as a standalone 

    status = _StatusReporter(args.status_fd)

    if pg is None:
        status.error(f"could not import pyqtgraph / Qt binding: {_QT_IMPORT_ERROR}")
        return 1

    context = zmq.Context()
    socket = context.socket(zmq.PULL)
    socket.setsockopt(zmq.LINGER, 0)
    # buffer at most one message - the publisher waits until it was shown
    socket.setsockopt(zmq.RCVHWM, 1)
    try:
        socket.bind(args.endpoint)
    except zmq.ZMQError as error:
        socket.close()
        context.term()
        status.error(f"could not bind to {args.endpoint}: {error}")
        return 1

    try:
        pg.setConfigOptions(background="w", foreground="k")
        app = pg.mkQApp("angcal calibration viewer")
        window = ViewerWindow(args.endpoint)
        receiver = MessageReceiver(socket, window.process_message, min_display_ms=args.min_display_ms)
        window.info_panel.pause_button.toggled.connect(receiver.set_paused)
        window.show()
    except Exception as error:
        socket.close()
        context.term()
        status.error(f"could not open window: {error}")
        return 1

    # Ctrl-C in the terminal terminates the process (a python handler would not
    # run while the Qt event loop is idle)
    signal.signal(signal.SIGINT, signal.SIG_DFL)

    receiver.start()
    status.ready()
    try:
        app.exec()
    finally:
        receiver.stop()
        socket.close()
        context.term()
    return 0


if __name__ == "__main__":
    sys.exit(main())
