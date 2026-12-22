"""
Decoding of the multipart messages sent by the ``CalibrationPublisher``.

Message format (see CalibrationPublisher.cpp and ZmqStreamingHelpers.hpp):
part 0 is a JSON header ``{"message_type": int, "fields": {...}}``, the
following parts are the raw (C-order) arrays. Arrays are described in the
header by ``{"dtype": str, "shape": [...]}``.

Each message class takes the message as returned by
``socket.recv_multipart()`` and raises ``ValueError`` if it is malformed.
"""

import json
from enum import IntEnum

import numpy as np

from angcal import HistogramMetaData, MythenDetector, CalibrationStage, MessageType

import math


# TODO: check if already defined in aare 
def _as_float(value):
    """JSON encodes inf/nan as null"""
    return math.nan if value is None else float(value)

class DecodingError(Exception):
    pass


def _decode_array(json_field: dict, buffer: bytes) -> np.ndarray:
    """decodes a binary message part described by ``{"dtype", "shape"}``"""
    dtype = np.dtype(json_field["dtype"])
    shape = tuple(int(n) for n in json_field["shape"])
    # copy: writeable and independent of the zmq frame # TODO: does it need to be copyable
    return np.frombuffer(buffer, dtype=dtype).reshape(shape).copy()

class SetupMessage:
    """
    sent once before the calibration starts

    parts: header, disconnected_modules, BCparameters, bad_channels, flatfield
    """

    NUM_PARTS = 5 

    # scalar MythenDetector properties sent in the header that can be set from python
    _DETECTOR_PROPERTIES = (
        "average_distance_sample_pixel",
        "sample_detector_offset",
        "offset",
        "elastic_correction_factor",
        "detector_vertical_axis_offset",
        "sample_x_displacement",
        "sample_y_displacement",
        "dead_time",
    )

    def __init__(self, header, arrays):

        if(len(arrays) < self.NUM_PARTS - 1):
            raise DecodingError(f"expected at least {self.NUM_PARTS - 1} message parts, got {len(arrays)}")

        fields = header["fields"]

        detector_fields = fields["mythen_detector"]
        self.disconnected_modules = _decode_array(
            detector_fields["disconnected_modules"], arrays[0]
        )
        bc_parameters = _decode_array(detector_fields["BCparameters"], arrays[1])

        self.mythen_detector = MythenDetector(bc_parameters)
        for name in self._DETECTOR_PROPERTIES:
            if name in detector_fields:
                setattr(self.mythen_detector, name, float(detector_fields[name]))

        histogram_fields = fields["histogram_meta_data"]
        self.histogram_meta_data = HistogramMetaData(
            tuple(histogram_fields["angular_range"]), float(histogram_fields["bin_width"])
        )

        self.base_peak_angle = float(fields["base_peak_angle"])

        self.bad_channels = _decode_array(fields["bad_channels"], arrays[2])
        self.flatfield = _decode_array(fields["flatfield"], arrays[3])


class StepMessage:
    """
    sent for every calibration step (fields of CalibrationStep in CalibrationStep.hpp)

    parts: header, bc_parameters, frames_with_base_peak_overlap,
    detector_angles_with_base_peak_overlap,
    frames_with_base_peak_overlap_prev_module,
    detector_angles_with_base_peak_overlap_prev_module
    """

    NUM_PARTS = 6

    # TODO: should I add CalibrationStep bound in python? 

    def __init__(self, header, arrays):
        if(len(arrays) < self.NUM_PARTS - 1):
            raise DecodingError(f"expected at least {self.NUM_PARTS - 1} message parts, got {len(arrays)}")
        fields = header["fields"]
        step = fields["calibration_step"]

        self.stage : CalibrationStage = CalibrationStage(int(step["stage"]))
        self.module_index : int = int(step["module_index"])
        self.iteration : int = int(step["iteration"])
        self.chi_similarity : float = _as_float(step["chi_similarity"])  # None if inf/nan
        self.difference_peak_centers : float = _as_float(step["difference_peak_centers"])  # None if inf/nan

        self.bc_parameters = _decode_array(step["bc_parameters"], arrays[0])
        self.frames_with_base_peak_overlap = _decode_array(
            step["frames_with_base_peak_overlap"], arrays[1]
        )
        self.detector_angles_with_base_peak_overlap = _decode_array(
            step["detector_angles_with_base_peak_overlap"], arrays[2]
        )
        self.frames_with_base_peak_overlap_prev_module = _decode_array(
            step["frames_with_base_peak_overlap_prev_module"], arrays[3]
        )
        self.detector_angles_with_base_peak_overlap_prev_module = _decode_array(
            step["detector_angles_with_base_peak_overlap_prev_module"], arrays[4]
        )


class FinishedMessage:
    """
    sent once after the calibration finished

    parts: header, bc_parameters
    """

    NUM_PARTS = 2

    def __init__(self, header, arrays):
        if(len(arrays) < self.NUM_PARTS - 1):
            raise DecodingError(f"expected at least {self.NUM_PARTS - 1} message parts, got {len(arrays)}")
        fields = header["fields"]
        self.bc_parameters = _decode_array(fields["bc_parameters"], arrays[0])


def decode_message(message : list[bytes]) -> SetupMessage | StepMessage | FinishedMessage: 
    header = json.loads(bytes(message[0]))
    try:
        message_type : MessageType = MessageType(int(header["message_type"]))
    except KeyError:
        raise DecodingError("JSON is missing required field: message_type")

    if len(message) < 2: 
        raise DecodingError(f"expected at least 2 message parts, got {len(message)}")
    
    if message_type == MessageType.SETUP:
        try: 
            return SetupMessage(header, message[1:])
        except Exception as e:
            raise DecodingError(f"failed to decode SetupMessage: {e}")
    elif message_type == MessageType.CALIBRATIONSTEP:
        try:
            return StepMessage(header, message[1:])
        except Exception as e:
            raise DecodingError(f"failed to decode StepMessage: {e}")
    elif message_type == MessageType.FINISHED:
        try:
            return FinishedMessage(header, message[1:])
        except Exception as e:
            raise DecodingError(f"failed to decode FinishedMessage: {e}")
    else:
        raise DecodingError(f"unknown message type {message_type}")