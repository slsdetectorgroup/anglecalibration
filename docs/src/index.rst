Mythen Angular Calibration
===============================
 

Library for angle calibration of CPS Mythen detector. 
It provides code to calibrate the Mythen Detector, convert raw data frames taken by the Mythen detector into a diffracton patterns (conversion) and code to create a FlatField used for conversion and calibration. 
The code also provides a GUI to dispaly the calibration process online. 

For a more detailed theoretical background, please refer to the `theory section <ref:theory>`. For a practial guide on using the library in python please refer to the `example usage section <ref:example usage>`.

.. toctree:: 
    :maxdepth: 1
    :caption: Quick Start

    theory
    installation 
    exampleusage


.. toctree:: 
    :maxdepth: 1
    :caption: Python API 

    pyMythenDetector 
    pyMythenFileReader
    pyFlatField
    pyAngleCalibration
    pyAngularConversion
    pyParameters
    pyPlotHelper
    pyOnlineCalibrationViewer
    pyWeightedAngularHistogram


.. toctree:: 
    :maxdepth: 1 
    :caption: C++ API 

    MythenFileReader
    MythenDetector
    FlatField
    AngleCalibration
    AngularConversion
    Parameters
    OnlineCalibrationViewer
    WeightedAngularHistogram

    