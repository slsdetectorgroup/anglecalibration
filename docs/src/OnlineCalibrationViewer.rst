Online Calibration Viewer
========================= 


For viewing the calibration process two components are needed: the :cpp:class:`CalibrationPublisher` streaming the calibration data over zeromq and the :cpp:class:`CalibrationViewer` spawning the python viewer application in a seperate process. 


.. doxygenclass:: angcal::CalibrationPublisher
   :members:
   :undoc-members:
   :private-members:


.. doxygenclass:: angcal::CalibrationViewer
   :members:
   :undoc-members:
   :private-members:
    

