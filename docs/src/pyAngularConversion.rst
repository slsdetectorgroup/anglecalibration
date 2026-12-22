
.. _pyangularconversion:

AngularConversion
=================

Utilities to convert raw photon counts from the Mythen detector into a diffraction pattern. As conversion parameters it expects the "historic detector group" DG parameters stored in the ``MythenDetector``.
See :ref:`parametersets` for a more detailed description of the different detector parameters.

.. py:currentmodule:: angcal

.. autoclass:: angcal._angcal.HistogramMetaData
    :special-members: __init__
    :show-inheritance:
    :inherited-members:
    :member-order: groupwise


.. autofunction:: angcal._angcal.convert
