.. _pyOnlineCalibrationViewer: 

Online Calibration Viewer
========================= 


For viewing the calibration process two components are needed: the :py:class:`CalibrationPublisher` streaming the calibration data over zeromq and the :py:class:`CalibrationViewer` spawning the python viewer application in a seperate process. 


.. py:currentmodule:: angcal

.. autoclass:: angcal._angcal.CalibrationPublisher
    :special-members: __init__
    :show-inheritance:
    :inherited-members:
    :member-order: groupwise

.. autoclass:: angcal._angcal.CalibrationViewer
    :special-members: __init__
    :show-inheritance:
    :inherited-members:
    :member-order: groupwise

