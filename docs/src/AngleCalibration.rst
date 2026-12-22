
AngleCalibration
==================

``AngleCalibration`` calibrates the module parameters of the Mythen detector, i.e. the parameters used to compute the diffraction angle of each strip.
Internally the calibration is done on the "Best computing" BC parameters. Initial parameters are passed in as "historic detector group" DG parameters when the
``MythenDetector`` is constructed, and the calibrated result is available as DG parameters, the set :cpp:func:`angcal::convert` expects.
See :ref:`parametersets` for a more detailed description of the different detector parameters and :ref:`parametercalibration` for the theory behind the calibration.

API:
____

.. doxygenclass:: angcal::AngleCalibration
   :members:
   :undoc-members:
   :private-members:
