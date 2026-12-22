Example Usage
=============

.. py:currentmodule:: angcal._angcal


This section provides guidance on how to use the angle calibration library for CPS Mythen detectors in Python.

Setting up Mythen Detector
--------------------------

The main component for creating a flatfield, calibrating the detector or calculating the diffraction pattern is the :py:class:`MythenDetector` class. 

MythenDetector contains all detector specific parameters, such as internal detector parameters like the strip width, the measured dead-time of the detector, as well as the module parameters and methods to calculate the diffraction angle of each strip.  
It also contains all setup-specific and experimental specificparameters, such as the number of modules or the average_distance of the pixel to the sample. 


You need to initialize the :py:class:`MythenDetector` class with the appropriate detector and experimental parameters before performing any calibration or conversion tasks. Refer to :ref:`pymythendetector` for more details on the initialization and API of this class.

.. code-block:: python

    import numpy as np
    from angcal import MythenDetector

    # initial DG parameters of the detector modules
    dg_parameters = np.loadtxt("dg_parameters.csv", delimiter=",", skiprows=1)

    mythen_detector = MythenDetector(dg_parameters)

    # Initialize the MythenDetector with appropriate parameters
    mythen_detector.sample_detector_offset = 1.2 # Offset between sample horizontal plane and detector [degrees] 

    mythen_detector.sample_x_displacement = 1.0 # Displacement of sample in x direction of horizontal sample plane [mm] 

Creating a FlatField
--------------------

The calibration and conversion both perform flatfield correction and thus require a precomputed flatfield. Make sure to compute and provide the flatfield before performing these operations.
The :py:class:`~angcal._angcal.FlatField` class is responsible for storing the flatfield correction factors. It provides methods to create a normalized flatfield from a series of flatfield acquisitions,
e.g. a scan of the detector over a homogeneously illuminated region (fluorescence or amorphous scatterer).

A flatfield is created from multiple acquisitions from a flatfield scan. 
Each photon count of each scan is corrected by the incident intensity and the solid angle of the strip. The multiple scans are then accumulated and normalized such that the mean over all good strips is one. The resulting flatfield can be stored and reused later.

1. **Accumulate** – every acquisition of the flatfield scan is passed to :py:meth:`~angcal._angcal.FlatField.add_flatfield`. The photon counts of each strip are corrected and summed up.
2. **Normalize** – once all acquisitions are added, :py:meth:`~angcal._angcal.FlatField.normalize_flatfield` applies the solid angle correction (same for each scan) and normalizes the accumulated flatfield such that the mean over all good strips is one.

The result is accessible via :py:attr:`~angcal._angcal.FlatField.normalized_flatfield`.

Accumulating acquisitions: ``add_flatfield``
^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^

For each strip of the detector the following steps are applied to the photon counts of a single acquisition:

* **Bad channels** – strips marked in :py:attr:`~angcal._angcal.FlatField.bad_channels` are skipped.
* **Soft window** – the angular boundaries of the strip are computed from the detector angle and the DG parameters stored in the :py:class:`~angcal._angcal.MythenDetector`. Strips lying completely outside of
  :py:attr:`~angcal._angcal.FlatField.soft_window` are skipped. Strips which are only partially inside the soft window are weighted by the fraction of the strip covered by the soft window.
  This excludes the low exposure regions at the edges of the scan.
* **Mighell correction** – a constant of 1 is added to non-zero photon counts.
* **Incident intensity correction** – the photon counts are scaled by ``scale_factor / incident_intensity``. The :py:attr:`~angcal._angcal.FlatField.scale_factor` should be chosen
  such that the scaled values are of a reasonable magnitude, e.g. the incident intensity of the first acquisition.
* **Error propagation** – assuming Poisson statistics, the variance of each strip is accumulated alongside the photon counts.

Normalizing: ``normalize_flatfield``
^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^

* **Solid angle correction** – each good strip is multiplied by ``average_solid_angle / solid_angle`` of the strip, to correct for the different solid angles covered by the strips.
* The standard deviation is computed from the accumulated variance.
* **Normalization** – flatfield values and standard deviations are divided by the mean flatfield value over all good strips, so the normalized flatfield has a mean of one.

Strips that are bad channels or were never inside the soft window keep the value ``-1.0``.

.. note::
    :py:meth:`~angcal._angcal.FlatField.normalize_flatfield` should be called exactly once, after all acquisitions are added.

If a flatfield was already computed and stored (e.g. with ``np.save``), it can be loaded and assigned directly to :py:attr:`~angcal._angcal.FlatField.normalized_flatfield` without recomputing it.

**Example Usage:**

.. code-block:: python

    import numpy as np
    from angcal import FlatField, MythenDetector, EpicsMythenFileReader

    # initial DG parameters of the detector modules
    dg_parameters = np.loadtxt("dg_parameters.csv", delimiter=",", skiprows=1)

    mythen_detector = MythenDetector(dg_parameters)

    flatfield = FlatField(mythen_detector)

    # boolean array of shape (n_channels,), True marks a bad channel
    flatfield.bad_channels = np.load("bad_channels.npy")

    # only consider strips within 3 and 30 degrees
    flatfield.soft_window = (3.0, 30.0)

    file_reader = EpicsMythenFileReader("flatfield_scan_0000.h5")

    # scale incident intensity to reasonable values
    flatfield.scale_factor = file_reader.read_header(0).incident_intensity

    # accumulate all acquisitions of the flatfield scan
    num_frames = file_reader.total_frames()
    for frame_index in range(num_frames):
        header, frame = file_reader.read_frame(frame_index)
        flatfield.add_flatfield(frame.photon_counts, header.incident_intensity, header.detector_angle)

    # apply solid angle correction and normalize
    flatfield.normalize_flatfield()

    # shape (n_channels, 2): column 0 flatfield value, column 1 standard deviation
    normalized_flatfield = flatfield.normalized_flatfield

Calibrating a Mythen Detector
-----------------------------

:py:class:`AngleCalibration` calibrates the module parameters of the Mythen detector, i.e. the parameters used to compute the diffraction angle of each strip.
Internally the calibration is done on the "Best computing" BC parameters. Initial parameters are passed in as "historic detector group" DG parameters when the
:py:class:`~angcal._angcal.MythenDetector` is constructed, and the calibrated result is available as DG parameters, the set :py:func:`~angcal._angcal.convert` expects.
See :ref:`parametersets` for a more detailed description of the different detector parameters and :ref:`parametercalibration` for the theory behind the calibration.

How the calibration works
^^^^^^^^^^^^^^^^^^^^^^^^^

The calibration uses a single peak of a known sample, the **base peak**, measured by many acquisitions taken at slightly shifted detector positions
(e.g. a scan where the detector is rotated around the sample). Ideally the base peak shows up at the same diffraction angle (corrected by the detector position) in every acquisition. Deviations reveal errors in the module parameters.

For each module the calibration runs in two steps:

1. **Coupled parameters** – the module center distance :math:`L_m` and the angle :math:`\delta_m` are optimized so that the base peaks of all
   acquisitions *within one module* overlap as well as possible (minimizing a variance weighted :math:`\chi^2` similarity).
2. **Offset** – the angle :math:`\Psi_m` between the module center and the beam is optimized so that the base peak of module :math:`m` aligns with the
   base peak of the previous module :math:`m-1`. Module 0 serves as the reference and its offset stays fixed.

Only acquisitions whose base peak region of interest ``[base_peak_angle - base_peak_ROI_width, base_peak_angle + base_peak_ROI_width]`` lies fully inside the module are used.

.. note::
    The calibration updates the "best computing" parameters of the :py:class:`~angcal._angcal.MythenDetector` passed to the constructor **in place**. However, the "historic detector group" parameters are not changed. The calibrated DG parameters can be accessed via :py:attr:`~angcal._angcal.AngleCalibration.DGparameters`, which first converts the calibrated "best computing" parameters to DG parameters. These can then be used to construct a new :py:class:`~angcal._angcal.MythenDetector` for conversion.

What you need
^^^^^^^^^^^^^

* **Initial DG parameters** – a reasonable starting guess for every module, e.g. a previous calibration. They are passed to the :py:class:`~angcal._angcal.MythenDetector`.
* **A normalized flatfield** – see :doc:`pyFlatField`.
* **Bad channels** – a boolean ``numpy.ndarray`` of shape ``(n_channels,)`` where ``True`` marks a bad strip. Disconnected modules (all channels bad) cannot be calibrated.
* **A calibration scan** – frames of photon counts of shape ``(n_frames, n_channels)`` and the corresponding detector angles of shape ``(n_frames,)``.
  The frames **must be ordered by detector angle**. The scan has to be wide enough that every module sees the base peak in several acquisitions.
* **A base peak angle** – a well isolated, sharp peak of the sample. Pick one that every module can reach within the detector rotation range,
  for the current Mythen setup at SLS a peak between :math:`6^{\circ}` and :math:`33^{\circ}`.

Tunable settings
^^^^^^^^^^^^^^^^

* :py:attr:`~angcal._angcal.AngleCalibration.base_peak_ROI_width` – half width of the region around the base peak used for the comparison (default ``0.05°``).
  It should cover the whole peak including some background on both sides, but no neighbouring peaks.
* :py:attr:`~angcal._angcal.AngleCalibration.histogram_bin_width` – bin width of the fixed angle width histogram the photon counts are redistributed to (default ``0.0036°``).
* :py:attr:`~angcal._angcal.AngleCalibration.angular_range` – angular range of the histogram (degrees).

First setup the mythen detector and the precomputed flatfield:

.. code-block:: python

    import numpy as np
    from angcal import (MythenDetector, FlatField, AngleCalibration, HistogramMetaData,
                        convert, EpicsMythenFileReader, PlotHelper)

    # initial DG parameters, one row per module: [center, conversion, offset]
    dg_parameters = np.loadtxt("initial_dg_parameters.csv", delimiter=",", skiprows=1)

    # detector setup - holds the module parameters that get calibrated
    mythen_detector = MythenDetector(dg_parameters)

    # normalized flatfield, shape (n_channels, 2)
    flatfield = FlatField(mythen_detector)
    flatfield.normalized_flatfield = np.load("normalized_flatfield.npy")

Create the angle calibration object that keeps track of the calibration process and calibration settings: 


.. code-block:: python

    anglecalibration = AngleCalibration(mythen_detector, flatfield)

    # boolean array of shape (n_channels,), True marks a bad channel
    anglecalibration.bad_channels = np.load("bad_channels.npy")

    # calibration settings
    anglecalibration.histogram_bin_width = 0.0036  # degrees (default)
    anglecalibration.base_peak_ROI_width = 0.18    # degrees, half width of the base peak ROI
    anglecalibration.base_peak_angle = 19.0678     # degrees, center of the selected base peak

Read the calibration scan: 

.. code-block:: python 

    # read the calibration scan (frames ordered by detector angle)
    file_reader = EpicsMythenFileReader("calibration_scan_0000.h5")
    num_frames = file_reader.total_frames()
    headers, frames = file_reader.read_n(num_frames)
    detector_angles = headers["detector_angle"]

Calibrate the detector modules one has the option to calibrate a single specific module by passing the ``module_index`` argument or calibrating all modules at once. 

.. code-block:: python

    # calibrate a single module (useful to check the settings, with plots of the fit)
    anglecalibration.calibrate(frames, detector_angles, anglecalibration.base_peak_angle,
                               module_index=1)

.. note:: 
    Calibrating a single module will always calibrate two modules - as the offset is calibrated relative to the neighboring module.

.. code-block:: python

    # calibrate all modules
    anglecalibration.calibrate(frames, detector_angles, anglecalibration.base_peak_angle)


Live Calibration Viewer
^^^^^^^^^^^^^^^^^^^^^^^

There is an option to visualize the calibration process in real-time using the live calibration viewer. This allows one to monitor the fitting of the base peak and the evolution of the calibration parameters and immediately identify any issues with the calibration.

The Calibration Viewer is composed of two components - streaming over zeromq using the TCP protocol for real-time data transfer from the :py:class:`AngleCalibration` object and a graphical interface for visualizing the calibration process. 

To enable streaming pass a :py:class:`CalibrationPublisher` instance to the :py:meth:`~AngleCalibration.calibrate` function.

.. code-block:: python

    from angle_calibration import CalibrationPublisher

    # create a calibration publisher instance
    calibration_publisher = CalibrationPublisher("localhost", 5555) # connects a zeromq socket on its own machine on port 5555

    # pass the publisher to the angle calibration object
    anglecalibration.calibrate(frames, detector_angles, anglecalibration.base_peak_angle,
                               publisher=calibration_publisher)


The streaming is blocking, meaning that the calibration process will wait for the viewer to process the incoming data before continuing. This can slow down the overall calibration process. 

The graphical interface is implemented in python and needs to run in a separate process from the calibration process.

Run in a different terminal window: 

.. code-block:: bash

    python -m angcal.CalibrationGUI --port 5555

.. Note:: 
    The port specified here should match the port used when creating the :py:class:`CalibrationPublisher` instance.
    The host machine, where the process is running, should also match the host used when creating the :py:class:`CalibrationPublisher` instance.
    One can theoretically run the viewer on a different machine using ``python -m angcal.CalibrationGUI --port 5555 --bind "*"``. This allows the ZeroMQ socket to bind to all available network interfaces on the host machine.


One can also tune the display frequency of the calibration viewer by passing the ``--min-display-ms`` argument followed by the desired minimum display interval in milliseconds. Per default it is set to 400 ms. 

The library also provides a :py:class:`CalibrationViewer` class. It is a utility class that creates the graphical interface in a different process on the same machine and creates the :py:class:`CalibrationPublisher` instance internally, simplifying the setup for real-time calibration visualization. 

.. code-block:: python

    from angle_calibration import CalibrationViewer

    with CalibrationViewer(port = 5555, wait_on_exit=True) as viewer:
        anglecalibration.calibrate(frames, headers["detector_angle"], anglecalibration.base_peak_angle, publisher=viewer.create_publisher())

The argument ``wait_on_exit`` specifies whether the viewer process should wait until the user closes the graphical interface by hand before exiting. If set to ``False``, the viewer process will exit immediately after the calibration process finishes.

.. note:: 
    The :py:class:`CalibrationViewer` relies on POSIX-specific functionality (e.g. fork()), and therefore requires a POSIX-compatible operating system such as Linux or macOS. 

Angular Conversion
-------------------

Utilities to convert raw photon counts from the Mythen detector into a diffraction pattern. As conversion parameters it expects the "historic detector group" DG parameters stored in the :py:class:`~angcal._angcal.MythenDetector`.
See :ref:`parametersets` for a more detailed description of the different detector parameters.

The conversion consists of two building blocks:

* :py:class:`~angcal._angcal.HistogramMetaData` – describes the target histogram of the diffraction pattern (angular range and bin width).
* :py:class:`~angcal._angcal.MythenDetector` – the detector description.
* :py:func:`~angcal._angcal.convert` – corrects the photon counts of one or several frames and redistributes them to the histogram.
* raw acquisition frames – the original photon counts before converting to diffraction patterns. (Generally multiple frames are fused together into one diffraction pattern to improve statistics.)
* bad channels - a boolean mask indicating which strips are considered bad and should be skipped during conversion.
* flatfield – an array containing the flatfield correction for each strip.

Converting frames: ``convert``
^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^

:py:func:`~angcal._angcal.convert` has two overloads:

* **single frame** – ``photon_counts`` of shape ``(n_channels,)`` together with a scalar :py:attr:`~angcal._angcal.EpicsMythenHeader.detector_angle` and :py:attr:`~angcal._angcal.EpicsMythenHeader.incident_intensity`.
* **multiple frames** – ``photon_counts`` of shape ``(n_frames, n_channels)`` together with arrays ``detector_angles`` and ``incident_intensities`` of shape ``(n_frames,)``.

Because of the gaps between the modules, a single frame does not cover the full angular range. Usually several frames are acquired at slightly
shifted detector angles and converted together with the multi-frame overload, which averages all frames into a single diffraction pattern.

For every frame, every connected module and every strip the following steps are applied (see :ref:`theory <pearsonchisquare>` for the formulas):

1. **Bad channels** – strips marked ``True`` in ``bad_channels`` are skipped. Make sure the bad channels of the flatfield (value ``-1.0``) are included in this list.
2. **Disconnected modules** – modules marked as disconnected in the :py:class:`~angcal._angcal.MythenDetector` are skipped.
3. **Strip boundaries** – the left and right boundary angle of the strip are computed from the DG parameters, the :py:attr:`~angcal._angcal.EpicsMythenHeader.detector_angle` of the frame and the
   offsets stored in the :py:class:`~angcal._angcal.MythenDetector`. Strips lying completely outside of :py:attr:`~angcal._angcal.HistogramMetaData.angular_range` are skipped.
4. **Photon count correction** – strips with zero photon counts contribute nothing. All other strips are corrected as follows, while the variance is propagated alongside:

   * **Mighell correction** – a constant of 1 is added to the photon counts.
   * **Rate correction** – the counts are corrected for the dead time of the detector (:py:attr:`~angcal._angcal.MythenDetector.dead_time`) using the :py:attr:`~angcal._angcal.EpicsMythenHeader.exposure_time`.
   * **Incident intensity correction** – the counts are scaled by ``scale_factor / incident_intensity``.
   * **Transverse width (solid angle) correction** – the counts are corrected for the angular height of the strip, which depends on the strip's distance to the sample.
   * **Flatfield correction** – the counts are divided by the normalized flatfield value of the strip, and the flatfield's standard deviation is propagated into the variance.

5. **Redistribution** – the corrected counts of a strip are distributed over all histogram bins the strip covers, scaled by ``bin_width / strip_width``.
   Each contribution is weighted with its inverse variance.
6. **Averaging** – after all frames are processed, every bin holds the inverse-variance weighted mean of all contributions. The error is computed from the
   reduced Pearson :math:`\chi^2` of the contributions, scaled by the inverse of the summed weights.

The result is a ``numpy.ndarray`` of shape ``(num_fixed_angle_width_bins, 2)``:

* column ``0`` – the corrected photon counts per bin,
* column ``1`` – the respective standard deviation.

Bins which were not covered by any good strip keep the value ``-1.0`` and should be masked before plotting or further analysis.

.. note::
    ``exposure_time`` and ``scale_factor`` are the same for all frames. 
    
.. note::
    ``bad_channels`` must have shape ``(n_channels,)`` and ``flatfield`` shape ``(n_channels, 2)``, where ``n_channels`` is the total number of strips
    of the ``MythenDetector``; otherwise a ``RuntimeError`` is raised. For the multi-frame overload, ``photon_counts``, ``detector_angles`` and
    ``incident_intensities`` must have the same number of frames.

**Example Usage:**

Setup the mythen detector: 

.. code-block:: python

    import numpy as np
    import matplotlib.pyplot as plt
    from angcal import MythenDetector, HistogramMetaData, convert, EpicsMythenFileReader

    # (calibrated) DG parameters of the detector modules
    dg_parameters = np.loadtxt("dg_parameters.csv", delimiter=",", skiprows=1)

    mythen_detector = MythenDetector(dg_parameters)
    mythen_detector.elastic_correction_factor = 0.0045
    mythen_detector.detector_vertical_axis_offset = 24.8
    mythen_detector.offset = 0.0  # additional offset to the sample detector offset

Setup the histogram metadata and flatfield, as well as the bad channels mask, for the conversion process.

.. code-block:: python

    # histogram the photon counts are redistributed to
    histogram_meta_data = HistogramMetaData(angular_range=(0.0, 90.5), bin_width=0.0036)

    # normalized flatfield, shape (n_channels, 2), e.g. created with FlatField
    flatfield = np.load("normalized_flatfield.npy")

    # boolean array of shape (n_channels,), True marks a bad channel
    bad_channels = np.load("bad_channels.npy")
    bad_channels |= flatfield[:, 0] == -1.0  # include bad channels of the flatfield

Read the raw acquisition frames from the file:

.. code-block:: python

    file_reader = EpicsMythenFileReader("sample_scan_0000.h5")

    # exposure time and scale factor are shared by all frames
    first_header = file_reader.read_header(0)
    exposure_time = first_header.exposure_time
    scale_factor = first_header.incident_intensity / exposure_time

Convert a single frame to its diffraction pattern: 

.. code-block:: python

    # --- single frame ---
    header, frame = file_reader.read_frame(0)
    photon_counts = frame.photon_counts[0]  # photon_counts has shape (counters, n_channels), use first counter
    single_frame_pattern = convert(mythen_detector, histogram_meta_data,
                                   photon_counts, header.detector_angle, header.incident_intensity,
                                   exposure_time, bad_channels, flatfield, scale_factor)

Fuse multiple frames into a single diffraction pattern:

.. code-block:: python

    # --- multiple frames at different detector angles (fills the module gaps) ---
    file_reader.seek(0)
    headers, frames = file_reader.read_n(4)  # frames: shape (4, n_channels)
    diffraction_pattern = convert(mythen_detector, histogram_meta_data,
                                  frames, headers["detector_angle"], headers["incident_intensity"],
                                  exposure_time, bad_channels, flatfield, scale_factor)


