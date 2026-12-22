
from angcal import MythenDetector, FlatField, AngleCalibration, HistogramMetaData, convert, EpicsMythenFileReader, MythenFrame, PlotHelper, CalibrationViewer, CalibrationPublisher

from angcal.utils import select_base_peak

from pathlib import Path
import os
import numpy as np 
import matplotlib.pyplot as plt

def env_data_path():
    env_value = os.environ.get("ANGCAL_CALIBRATION_DATA")
    if not env_value:
        raise RuntimeError("Environment variable ANGCAL_CALIBRATION_DATA is not set or is empty")
    
    print("Environment variable ANGCAL_CALIBRATION_DATA: ", env_value)
    return Path(env_value)

my_path = env_data_path()

dgparameters = np.loadtxt(my_path / "angcal_Jul2025_P12_0p0105.csv", delimiter=",", dtype=np.float64, skiprows=1) # initial DG parameters for calibration

# setup mythen detector specifications - stores all relevant parameters of the detector setup
mythen_detector = MythenDetector(dgparameters) 

mythen_detector.elastic_correction_factor =  0.0 
mythen_detector.detector_vertical_axis_offset = 0.0
mythen_detector.offset = 0.0 # additional offset to sample detector offset 

# setup flatfield 
flatfield = FlatField(mythen_detector)

flatfield.normalized_flatfield = np.load(my_path / "Flatfield_EkeV22p0_T11000eV_up_TESTFF1_clean_Jun2025_open_WS.npy")

# setup angle calibration - has everything to do conversion and calibration 
anglecalibration = AngleCalibration(mythen_detector, flatfield)

anglecalibration.bad_channels = np.load(str(my_path / "bc2025_001_RING.npy"))

# setup mythen data file reader to read EPICS mythen hdf5 files
mythenfilereader = EpicsMythenFileReader(str(my_path / "ang1up_22keV_MIX_0p5mm_48M_a_0000.h5"))

# click through frames to select base peak for calibration
# select_base_peak(anglecalibration, mythenfilereader, module_index=0)

anglecalibration.histogram_bin_width = 0.0036  # in degrees (default value) 

anglecalibration.base_peak_ROI_width = 0.18 # in degrees width of base peak ROI 

anglecalibration.base_peak_angle = 19.0678

plotter = PlotHelper(mythen_detector, anglecalibration.angular_range, anglecalibration.histogram_bin_width)

test_header, test_frame = mythenfilereader.read_frame(209)

histogram_meta_data = HistogramMetaData(anglecalibration.angular_range, anglecalibration.histogram_bin_width)

first_header, first_frame = mythenfilereader.read_frame(0)
scale_factor = first_header.incident_intensity #set scale factor to get reasonable scales 

print("type detector angle_ ", type(test_header.detector_angle))
# plot one module for fixed angle width bins
module_redistributed_to_fixed_angle_bins = convert(mythen_detector, histogram_meta_data, test_frame.photon_counts, test_header.detector_angle, test_header.incident_intensity, test_header.exposure_time, anglecalibration.bad_channels, flatfield.normalized_flatfield, scale_factor)

plotter.plot_diffraction_pattern(module_redistributed_to_fixed_angle_bins[:,0].view(), 1, test_header.detector_angle)

# plot base peak for one module
plotter.plot_base_peak(module_redistributed_to_fixed_angle_bins[:,0].view(), anglecalibration.base_peak_angle, anglecalibration.base_peak_ROI_width, 1)

num_files = 1501

mythenfilereader.seek(0) # go to first frame

headers, frames = mythenfilereader.read_n(num_files)

# visualize the calibration process in a separate window (requires pyqtgraph, pyzmq and a Qt binding)
# leaving the with block waits until the window is closed
with CalibrationViewer() as viewer:
    anglecalibration.calibrate(frames, headers["detector_angle"], anglecalibration.base_peak_angle, module_index = 1, publisher=viewer.create_publisher())
    #anglecalibration.calibrate(frames, headers["detector_angle"], anglecalibration.base_peak_angle, publisher=viewer.create_publisher())

#calibration_publisher = CalibrationPublisher("tcp://127.0.0.1:5555")

#anglecalibration.calibrate(frames, headers["detector_angle"], anglecalibration.base_peak_angle, module_index = 1, publisher=calibration_publisher)

#calibrated_parameters = anglecalibration.DGparameters

#np.savetxt(my_path / "angcal_Jul2025_P12_0p0105_calibrated.csv", calibrated_parameters, delimiter=",", header="center, conversion, offset", comments="", fmt="%.6f")


print("calibration is done")





