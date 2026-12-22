WeightedAngularHistogram
========================

The :cpp:class:`WeightedAngularHistogram` class provides functionality to create angular histograms from Mythen detector data by correcting the raw photon counts and redistributing them into angular bins based on the strip coverage.

The class is shared between components e.g. the conversion, calibration and visualisation viewer.

What it does
------------

The histogram covers a fixed angular range split into bins of fixed angle width (see ``HistogramMetaData``).
Frames are added one module at a time with :cpp:func:`WeightedAngularHistogram::accumulate_frame`. For every strip of the module it

1. skips the strip if it is a bad channel or lies outside the angular range,
2. computes the angular boundaries of the strip from the detector angle and the module parameters. The template parameter selects the parameter set: ``DGPARAMETERS`` (default, used for conversion) or ``BCPARAMETERS`` (used during calibration),
3. corrects the raw photon counts of the strip with the passed photon count correction, which returns the corrected counts and their variance,
4. redistributes the corrected counts to all bins the strip overlaps, weighted by the inverse variance and the fraction of the bin covered by the strip.

Each bin stores the weighted moments of order 0-2, i.e. :math:`\sum w_i`, :math:`\sum w_i I_i` and :math:`\sum w_i I_i^2`, and the number of contributions.
From these, :cpp:func:`WeightedAngularHistogram::weighted_average` and :cpp:func:`WeightedAngularHistogram::weighted_average_and_error` compute the weighted mean and its error per bin. Bins without contributions are marked with ``-1.0``.
:cpp:func:`WeightedAngularHistogram::reset` clears the weighted moments for reuse.

Photon count corrections
------------------------

The correction is a functor derived from ``PhotonCountCorrectionBase`` (``PhotonCountCorrection.hpp``) and is called once per strip.
All corrections first apply Mighell's statistics (:math:`I \rightarrow I + 1`) so that the counts can be treated as normally distributed with variance :math:`I + 1`.
The variance is propagated through every step. The individual corrections are described in :ref:`theory <diffractionpattern>`.

**CalibrationPhotonCountCorrection**

Used by ``AngleCalibration`` while optimizing the module parameters. It applies

- *Transverse width correction*: normalizes the counts by the projected transverse width of the strip, i.e. corrects for the solid angle that depends on the strip's distance to the sample. The width is computed from the BC parameters, as these are the ones being optimized.
- *Flatfield correction*: divides by the normalized flatfield to correct for the different efficiency of each strip. Strips with a flatfield value :math:`\le 0.1` get zero weight.

Rate and incident intensity corrections are not needed here: the calibration compares the peak shape of acquisitions. So only the correction factors depending on the strip and module parameters are relevant.

**ConversionPhotonCountCorrection**

Used by ``convert()`` from angular conversion to create the final diffraction pattern. Strips with zero counts are returned unchanged. It applies, in this order

- *Rate correction*: corrects for photons lost during the dead time of the detector at high count rates. Needs the ``exposure_time`` of the acquisition and the detector dead time.
- *Incident intensity correction*: normalizes the counts by the incident intensity :math:`I_0` of the acquisition, so that frames taken with different beam intensity can be combined. ``scale_factor`` scales the result to a reasonable range, e.g. the incident intensity of the first acquisition.
- *Transverse width correction*: as above, but computed from the DG parameters used for the conversion.
- *Flatfield correction*: as above.

``exposure_time`` and ``incident_intensity`` depend on the acquisition and must be set on the functor before each call to ``accumulate_frame``.

.. note::

   The histogram and the correction functors keep non-owning views of the bad channels and the flatfield. These arrays must outlive them.

.. doxygenclass:: angcal::WeightedAngularHistogram
   :members:



