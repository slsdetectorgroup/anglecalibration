"""
Display process of :py:class:`angcal.CalibrationViewer`.

Started by the C++ ``CalibrationViewer`` as::

    python -m angcal.CalibrationGUI <endpoint> --status-fd <fd>

Binds a ZMQ PULL socket to ``endpoint``, receives the messages sent by a
``CalibrationPublisher`` and plots them with pyqtgraph. Reports ``READY`` (or
``ERROR <message>``) on the file descriptor ``fd`` once the socket is bound.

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
from enum import Enum

from angcal.MessageDecoder import decode_message, DecodingError, SetupMessage, StepMessage, FinishedMessage

import numpy as np

import pyqtgraph as pg
from pyqtgraph.Qt import QtCore, QtWidgets

# message types (MessageType in ZmqStreamingHelpers.hpp) # TODO: maybe bind that 
class MESSAGETYPE(Enum):
    SETUP = 0
    CALIBRATIONSTEP = 1
    FINISHED = 2


# calibration stages (CalibrationStage in CalibrationStep.hpp)
COUPLED_PARAMETERS = 0
OFFSET = 1

# columns of the BC parameters (BCParameters in Parameters.hpp)
_BC_PARAMETER_NAMES = [
    ("angle_center_module_normal", "δ"),
    ("module_center_sample_distance", "L"),
    ("angle_center_beam", "ψ"),
]

# columns of the BC parameters optimized in each stage
_OPTIMIZED_PARAMETERS = {
    COUPLED_PARAMETERS: (0, 1),
    OFFSET: (2,),
}

_STAGE_NAMES = {
    COUPLED_PARAMETERS: "coupled parameters",
    OFFSET: "offset",
}

def _as_float(value):
    """JSON encodes inf/nan as null"""
    return math.nan if value is None else float(value)


def bin_centers(histogram_meta_data, num_bins):
    """
    diffraction angles of the bin centers of the fixed angle width histogram
    (bins are aligned to multiples of the bin width, see WeightedAngularHistogram.cpp)
    """
    bin_width = histogram_meta_data.bin_width
    first_bin = int(histogram_meta_data.angular_range[0] / bin_width)
    return (np.arange(num_bins) + first_bin + 0.5) * bin_width

class MessageReceiver(QtCore.QThread):
    """
    waits for messages of the CalibrationPublisher in a separate thread

    Emits ``message_received`` for every message. The connected slot runs in the
    main thread (Qt widgets must only be accessed from there).
    """

    message_received = QtCore.Signal(object)  # list[bytes] e.g. header and arrays

    _RECEIVE_TIMEOUT_MS = 200  # interval to check for an interruption request

    def __init__(self, socket, parent=None):
        super().__init__(parent)
        self._socket = socket

    def run(self):
        import zmq  # imported by main() before

        self._socket.setsockopt(zmq.RCVTIMEO, self._RECEIVE_TIMEOUT_MS)
        while not self.isInterruptionRequested():
            try:
                message = self._socket.recv_multipart()  # blocks until a message arrives
            except zmq.Again:
                continue
            self.message_received.emit(message)

    def stop(self):
        """stops receiving, the socket can be closed afterwards"""
        self.requestInterruption()
        self.wait()

class ViewerWindow(QtWidgets.QMainWindow):
    """window plotting the base peak of each frame for every calibration step"""

    _COLOR_MODULE = (31, 119, 180)
    _COLOR_PREV_MODULE = (255, 127, 14)

    def __init__(self, endpoint):
        super().__init__()

        print("Starting Calibration Viewer for endpoint:", endpoint)

        self._calibration_done : bool = False

        self._mythen_detector = None
        self._histogram_meta_data = None
        self._weighted_moments = None
        self._x = None

        # chi similarity history of the current module and stage
        self._history_key = None
        self._history = []

        self.setWindowTitle(f"angcal calibration viewer - {endpoint}")
        self.resize(1300, 750)

        central = QtWidgets.QWidget()
        layout = QtWidgets.QHBoxLayout(central)
        self.setCentralWidget(central)

        self._plots = pg.GraphicsLayoutWidget()
        layout.addWidget(self._plots, stretch=1)

        self._peak_plot = self._plots.addPlot(row=0, col=0)
        self._peak_plot.setLabel("bottom", "diffraction angle [°]")
        self._peak_plot.setLabel("left", "photon counts")
        self._peak_plot.showGrid(x=True, y=True, alpha=0.3)
        self._legend = self._peak_plot.addLegend(offset=(10, 10))
        self._base_peak_line = pg.InfiniteLine(
            angle=90, movable=False, pen=pg.mkPen((120, 120, 120), style=QtCore.Qt.PenStyle.DashLine)
        )
        self._base_peak_line.hide()
        self._peak_plot.addItem(self._base_peak_line)

        self._error_plot = self._plots.addPlot(row=1, col=0)
        self._error_plot.setLabel("bottom", "iteration")
        self._error_plot.setLabel("left", "χ similarity")
        self._error_plot.showGrid(x=True, y=True, alpha=0.3)
        self._error_curve = self._error_plot.plot(
            pen=pg.mkPen(self._COLOR_MODULE, width=2), symbol="o", symbolSize=6,
            symbolBrush=self._COLOR_MODULE,
        )
        self._plots.ci.layout.setRowStretchFactor(0, 3)
        self._plots.ci.layout.setRowStretchFactor(1, 1)

        self._info = QtWidgets.QLabel()
        self._info.setTextFormat(QtCore.Qt.TextFormat.RichText)
        self._info.setAlignment(QtCore.Qt.AlignmentFlag.AlignTop | QtCore.Qt.AlignmentFlag.AlignLeft)
        self._info.setMinimumWidth(380)
        self._info.setTextInteractionFlags(QtCore.Qt.TextInteractionFlag.TextSelectableByMouse)
        layout.addWidget(self._info)
        self._set_info(f"waiting for calibration on<br>{endpoint} ...")

        self._curves = {"module": [], "prev_module": []}

    # --- message handling -------------------------------------------------

    def process_message(self, message):
        try:
            decoded : SetupMessage | StepMessage | FinishedMessage = decode_message(message)
        except DecodingError as e:
            raise RuntimeError(f"calibration viewer: decoding error: {e}") # abort program 
        
        if isinstance(decoded, SetupMessage):
            self.setup(decoded)
        elif isinstance(decoded, StepMessage):
            self.plot_step(decoded)
        elif isinstance(decoded, FinishedMessage):
            self.finished(decoded)

    # --- handlers -----------------------------------------------------------

    def setup(self, decoded: SetupMessage):
        """creates the detector and WeightedAngularHistogram used to redistribute the frames"""

        from angcal import WeightedAngularHistogram, CalibrationPhotonCountCorrection

        # TODO: add all of these in init 
        self._mythen_detector = decoded.mythen_detector
        self._histogram_meta_data = decoded.histogram_meta_data
        self._base_peak_angle = decoded.base_peak_angle
       
        # keeps a reference to mythen_detector - BC parameters updated in plot_step
        self._weighted_moments = WeightedAngularHistogram(
            self._mythen_detector, self._histogram_meta_data, decoded.bad_channels
        )

        self._calibration_photon_count_correction = CalibrationPhotonCountCorrection(self._mythen_detector, decoded.flatfield)

        self._x = None

        self._base_peak_line.setValue(self._base_peak_angle)
        self._base_peak_line.show()
        self._peak_plot.setTitle(f"base peak {self._base_peak_angle:.4f}°")

        self._history_key = None
        self._history = []
        self._error_curve.setData([], [])
        for curves in self._curves.values():
            for curve in curves:
                curve.hide()

        self._set_info(
            f"calibration started<br>{self._mythen_detector.num_modules} modules"
        )

    def plot_step(self, decoded: StepMessage):
        """plots the base peak region of each frame with the current BC parameters"""
        if self._weighted_moments is None:
            return  # no setup received yet # TODO: should I throw? - technically wrong order

        step = decoded.calibration_step

        self._mythen_detector.BCparameters = step.bc_parameters

        # for each frame plot the weighted mean of the angular histogram 


        weighted_averages : list = []

        for frame, detector_angle in zip(
            step.frames_with_base_peak_overlap,
            step.detector_angles_with_base_peak_overlap):

            self._weighted_moments.accumulate_frame(
                frame,
                step.module_index,
                detector_angle,
                self._calibration_photon_count_correction
            )

            weighted_averages.append(self._weighted_moments.weighted_average())

        weighted_averages_prev_module = []
        if step.stage == OFFSET and step.module_index > 0:

            for frame, detector_angle in zip(
                step.frames_with_base_peak_overlap_prev_module,
                step.detector_angles_with_base_peak_overlap_prev_module):
            
                self._weighted_moments.accumulate_frame(
                    frame,
                    step.module_index - 1,
                    detector_angle,
                    self._calibration_photon_count_correction
                )

                weighted_averages_prev_module.append(self._weighted_moments.weighted_average())

        self._legend.clear()
        self._update_curves("prev_module", weighted_averages_prev_module, self._COLOR_PREV_MODULE,
                            f"module {step.module_index - 1}")
        self._update_curves("module", weighted_averages, self._COLOR_MODULE, f"module {step.module_index}")

        iterations = [iteration for iteration, _ in self._history]
        errors = [error for _, error in self._history]
        self._error_curve.setData(iterations, errors)
        self._show_step_info(step, step.stage, step.module_index, step.bc_parameters)

    def finished(self, decoded : FinishedMessage):
        bc_parameters = decoded.bc_parameters
        module_index = self._history_key[0] if self._history_key else None
        lines = ["<h3>calibration finished</h3>"]
        if module_index is not None and module_index < len(bc_parameters):
            lines.append(f"<b>final BC parameters of module {module_index}:</b>")
            lines.append(self._parameter_table(bc_parameters[module_index], ()))
        self._set_info("<br>".join(lines))
        self._calibration_done = True

    # --- helpers ------------------------------------------------------------

    def _record_history(self, step):
        key = (int(step["module_index"]), int(step["stage"]))
        if key != self._history_key:
            self._history_key = key
            self._history = []
        self._history.append((int(step["iteration"]), _as_float(step["chi_similarity"])))

    def _update_curves(self, group, means, color, name):
        curves = self._curves[group]
        if means and (self._x is None or len(self._x) != len(means[0])):
            self._x = bin_centers(self._histogram_meta_data, len(means[0]))

        pen = pg.mkPen(color + (170,), width=1)
        while len(curves) < len(means):
            curve = pg.PlotDataItem(connect="finite")
            self._peak_plot.addItem(curve)
            curves.append(curve)

        for index, curve in enumerate(curves):
            if index < len(means):
                curve.setData(self._x, means[index], pen=pen)
                curve.show()
            else:
                curve.hide()

        if means:
            self._legend.addItem(curves[0], f"{name} ({len(means)} frames)")

    def _show_step_info(self, step, stage, module_index, bc_parameters):
        optimized = _OPTIMIZED_PARAMETERS.get(stage, ())
        optimized_names = ", ".join(
            f"{_BC_PARAMETER_NAMES[i][1]} ({_BC_PARAMETER_NAMES[i][0]})" for i in optimized
        )
        rows = [
            ("stage", _STAGE_NAMES.get(stage, str(stage))),
            ("optimizing", optimized_names),
            ("module_index", str(module_index)),
            ("iteration", str(int(step["iteration"]))),
            ("error (χ similarity)", f"{_as_float(step['chi_similarity']):.6g}"),
        ]
        if stage == OFFSET:
            rows.append((
                "difference peak centers",
                f"{_as_float(step['difference_peak_centers']):.6g}°",
            ))

        table = "".join(
            f"<tr><td><b>{label}:</b>&nbsp;</td><td>{value}</td></tr>" for label, value in rows
        )
        parameters = bc_parameters[module_index] if module_index < len(bc_parameters) else None
        html = f"<table>{table}</table><br><b>BC parameters of module {module_index}:</b>"
        if parameters is not None:
            html += self._parameter_table(parameters, optimized)
        self._set_info(html)

    @staticmethod
    def _parameter_table(parameters, optimized):
        rows = []
        for index, (name, symbol) in enumerate(_BC_PARAMETER_NAMES):
            style = ' style="color:#d62728"' if index in optimized else ""
            rows.append(
                f"<tr{style}><td>{symbol}&nbsp;</td><td>{name}&nbsp;</td>"
                f"<td align='right'>{parameters[index]:.10g}</td></tr>"
            )
        return f"<table>{''.join(rows)}</table>"

    def _set_info(self, html):
        self._info.setText(f"<div style='font-family:monospace'>{html}</div>")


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
    parser.add_argument("--status-fd", type=int, default=None,
                        help="file descriptor to report READY / ERROR on") # TODO: maybe better to have in shared memory? 
    args = parser.parse_args(argv)

    # TODO: have option to use it as a standalone 

    status = _StatusReporter(args.status_fd)

    if pg is None:
        status.error(f"could not import pyqtgraph / Qt binding: {_QT_IMPORT_ERROR}")
        return 1
    try:
        import zmq
    except ImportError as error:
        status.error(f"could not import pyzmq: {error}")
        return 1

    context = zmq.Context()
    socket = context.socket(zmq.PULL)
    socket.setsockopt(zmq.LINGER, 0)
    try:
        socket.bind(args.endpoint)
    except zmq.ZMQError as error:
        socket.close()
        context.term()
        status.error(f"could not bind to {args.endpoint}: {error}")
        return 1

    try:
        app = pg.mkQApp("angcal calibration viewer")
        window = ViewerWindow(args.endpoint)
        receiver = MessageReceiver(socket)
        receiver.message_received.connect(window.process_message)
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
