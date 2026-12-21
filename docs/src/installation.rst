.. _installation: 

Installation
============

To install the library you need to fetch it from GitHub and build it locally on your system. 


.. code-block:: bash 

    git clone https://github.com/slsdetectorgroup/anglecalibration.git
    cd angle_calibration

To build the library locally following dependencies are required: 

**Core Dependencies for building:**

- cmake >= 3.14
- C++17 compiler (gcc >= 8)

**Other dependencies:**

    - HDF5 
    - aare (2026.9.3)
    - fmt 

``HDF5`` needs to be installed on the system. ``aare`` can be fetched and built from their respective repositories during the build process. ``aare`` publicly links against the fmt library. It is therefore not necessary to install fmt separately.
If you want to use aare installed on your system pass the option ``-DANGCAL_FETCH_AARE=Off`` to the cmake command.


To build the library locally from source follow the instructions below: 

.. code-block:: bash

    mkdir build
    cd build
    cmake ../ 
    make -j9 

Build and use in your C++ project
-----------------------------------

If you want to include it in your own cmake project do:

.. code-block:: bash

    #in build folder
    cmake ../ -DCMAKE_INSTALL_PREFIX=/where/to/put/angle_calibration
    make -j9 
    make install 

In your own cmake project include: 

.. code-block:: cmake

        find_package(angle_calibration REQUIRED)

And build with: 

.. code-block:: bash

    #in build folder
    cmake .. -DCMAKE_PREFIX_PATH=/where/to/put/angle_calibration


Build python module and use in python project: 
-----------------------------------------------

Building the python module requires the following dependencies: 

**Dependencies:**

- Python >= 3.10
- pybind11 (3.0.4)
- numpy
- matplotlib

``pybind11`` is per default fetched and built from its repository during the build process. If you want to use the system installed version, pass the option ``-DANGCAL_FETCH_PYBIND11=Off`` to the cmake command.

To use the library from python build the python bindings by building with the following option: 

.. code-block:: bash 

    #in build folder
    cmake ../ -DANGCAL_PYTHON_BINDINGS=On 

Append the generated python module to your ``PYTHONPATH``: 
    
.. code-block:: bash 

    export PYTHONPATH=path_to_build_folder:$PYTHONPATH 


Import the module in your python script: 

.. code-block:: python 

    import angcal 


Build the GUI: 
--------------- 

Building the GUI requires the following dependencies for streaming support: 

**Dependencies:** 

- ZMQ 
- nlohmann json (3.11.3)

``aare`` publicly links against ``nlohmann json``. Per default the version provided by ``aare`` is used. ``ZMQ`` can also be fetched and built from its repository during the build process by passing the cmake option 
``-DANGCAL_FETCH_ZMQ=On``. 

To build the GUI pass the following option to the cmake command: 

.. code-block:: bash

    #in build folder
    cmake ../ -DANGCAL_STREAMING=On -DANGCAL_PYTHON_BINDINGS=On
    make -j4

The actual GUI is implemented in python. It requires the following dependencies: 

**Dependencies:**

- PySide6
- pyzmq
- pyqtgraph

Build the tests: 
-----------------

To build the tests build with the following option: 

.. code-block:: bash 

    #in build folder 
    cmake ../ -DANGCAL_TESTS=On 
    make -j4

Run the tests: 

.. code-block:: bash 

    #in build folder
    ./run_tests 

Build the documentation: 
-------------------------

Building the documentation requires doxygen, sphinx and breathe. To build the documentation build with the following option: 

.. code-block:: bash

    #in build folder 
    cmake ../ -DANGCAL_DOCS=On -DANGCAL_PYTHON_BINDINGS=On 
    make -j4
    make docs 

        
