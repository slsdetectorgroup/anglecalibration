
.. _pyanglecalibration:

AngleCalibration
=================

``AngleCalibration`` calibrates the module parameters of the Mythen detector, i.e. the parameters used to compute the diffraction angle of each strip.
Internally the calibration is done on the "Best computing" BC parameters. Initial parameters are passed in as "historic detector group" DG parameters when the
``MythenDetector`` is constructed, and the calibrated result is available as DG parameters, the set :py:func:`~angcal._angcal.convert` expects.
See :ref:`parametersets` for a more detailed description of the different detector parameters and :ref:`parametercalibration` for the theory behind the calibration.

API
___

.. py:currentmodule:: angcal

.. autoclass:: angcal._angcal.AngleCalibration
    :special-members: __init__
    :show-inheritance:
    :inherited-members:
    :member-order: groupwise
