.. _installation:

Installation
============

``angle_calibration`` is a C++17 library with optional Python bindings (``angcal``).
There are no prebuilt packages. You build it from source, in one of two ways:

- **Python only:** build and install the ``angcal`` package with ``pip``. See :ref:`install_pip`.
- **C++ and/or Python development:** build with CMake. See :ref:`install_cmake`.


Prerequisites
-------------

Required:

- CMake >= 3.15
- A C++17 compiler (e.g. gcc >= 8)
- HDF5 with C++ support, installed on the system
  

Install HDF5 with your package manager, for example:

.. code-block:: bash

    sudo apt install libhdf5-dev        # Ubuntu / Debian
    sudo dnf install hdf5-devel         # Red Hat / Fedora
    brew install hdf5                   # macOS
    conda install -c conda-forge hdf5   # conda

During the build, CMake downloads the following dependencies by default, so you do not need to install them:

=====================  ==================  =======================================
Dependency             Needed for          Use a system install instead with
=====================  ==================  =======================================
aare (2026.9.3)        always              ``-DANGCAL_FETCH_AARE=OFF``
fmt                    always              provided by aare
nlohmann_json          streaming           provided by aare
pybind11 (3.0.4)       Python bindings     ``-DANGCAL_FETCH_PYBIND11=OFF``
Catch2                 tests               ``-DANGCAL_FETCH_CATCH=OFF``
ZeroMQ                 calibration viewer  fetched only with ``-DANGCAL_FETCH_ZMQ=ON``
=====================  ==================  =======================================

.. note:: 

    Cmake downloads e.g. fetches the dependencies from GitHub. You need internet access and git installed on your system during the first build.

.. note::

    ZeroMQ is the exception: by default CMake looks for an installed ``libzmq``.
    If none is installed, pass ``-DANGCAL_FETCH_ZMQ=ON``.

All dependencies for development can be installed via the provided conda environment:

.. code-block:: bash

    conda env create -f etc/dev-env.yml
    conda activate angcal


Get the source code
-------------------

.. code-block:: bash

    git clone https://github.com/slsdetectorgroup/anglecalibration.git
    cd anglecalibration


.. _install_pip:

Install the Python package with pip
-----------------------------------

Use this if you only want to use ``angcal`` from Python. It requires Python >= 3.10.
In the repository folder, preferably in a virtual or conda environment, run:

.. code-block:: bash

    pip install .              # library only
    pip install ".[viewer]"    # also installs the dependencies of the calibration viewer

This builds the C++ code with the Python bindings and live viewer streaming
enabled (ZeroMQ is downloaded), so the first install takes a few minutes.
``numpy`` and ``matplotlib`` are installed automatically. Check the installation with:

.. code-block:: bash

    python -c "import angcal" 


.. _install_cmake:

Build with CMake
----------------

Configure and build in a separate ``build`` folder:

.. code-block:: bash

    cmake -S . -B build
    cmake --build build -j 4

If you do not set ``CMAKE_BUILD_TYPE``, it defaults to ``Release``.

Optional features are turned on with CMake options when you configure. You can combine them in one command:

==============================  =======  ================================================
Option                          Default  Description
==============================  =======  ================================================
``ANGCAL_PYTHON_BINDINGS``      OFF      Build the Python module ``angcal``
``ANGCAL_STREAMING``            OFF      Stream the calibration to the live viewer (needs ZeroMQ)
``ANGCAL_FETCH_ZMQ``            OFF      Download and build ZeroMQ instead of using an installed one
``ANGCAL_TESTS``                OFF      Build the C++ tests (``run_tests``)
``ANGCAL_DOCS``                 OFF      Build this documentation
``ANGCAL_VERBOSE``              OFF      Print debug information
==============================  =======  ================================================

For example, to build everything except the documentation:

.. code-block:: bash

    cmake -S . -B build -DANGCAL_VERBOSE=ON 
    cmake --build build -j 4

Build Python bindings from source
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

Additionally requires Python >= 3.10 with ``numpy`` and ``matplotlib``.

.. code-block:: bash

    cmake -S . -B build -DANGCAL_PYTHON_BINDINGS=ON 
    cmake --build build -j 4

The package is created in ``build/angcal``. Add the ``build`` folder (not
``build/angcal``) to your ``PYTHONPATH`` so that Python can find it:

.. code-block:: bash

    export PYTHONPATH=/path/to/anglecalibration/build:$PYTHONPATH
    python -c "import angcal"

Make sure that you run Python with the same interpreter that CMake found when you configured.
CMake prints which one it used.

Build the Live calibration viewer (GUI) from source 
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

The viewer shows the progress of a calibration live. The c++ components handles the streaming to the GUI and requires ``ZeroMQ`` and ``nlohmann_json``.

.. code-block:: bash

    cmake -S . -B build -DANGCAL_PYTHON_BINDINGS=ON -DANGCAL_STREAMING=ON -DANGCAL_FETCH_ZMQ=ON
    cmake --build build -j 4
    pip install PySide6 pyzmq pyqtgraph

The actual GUI/Viewer is implemented in Python and requires: 

- ``PySide6``
- ``pyzmq``
- ``pyqtgraph``

The viewer is a separate process started with the ``python`` command found on your ``PATH``.
``angcal`` must be importable by that interpreter, so set ``PYTHONPATH`` as described
above. In Python, ``angcal.streaming_supported`` tells you whether streaming was compiled in.

.. note:: 
    This CalibrationViewer relies on POSIX-specific functionality (e.g. fork()), and therefore requires a POSIX-compatible operating system such as Linux or macOS. However, one can setup the viewer window without it. 

Build Tests
~~~~~~~~~~~

.. code-block:: bash

    cmake -S . -B build -DANGCAL_TESTS=ON
    cmake --build build -j 4
    ./build/run_tests "~[.files]"

``"~[.files]"`` skips the tests that need measured data. To run those as well, download
the test data (see the README) and point ``ANGCAL_TEST_DATA`` to it.

Build Documentation
~~~~~~~~~~~~~~~~~~~

Requires doxygen, sphinx, breathe and furo (all included in ``etc/dev-env.yml``).
The Python bindings are needed for the Python API pages.

.. code-block:: bash

    cmake -S . -B build -DANGCAL_DOCS=ON -DANGCAL_PYTHON_BINDINGS=ON
    cmake --build build -j 4
    cmake --build build --target docs


Use the library in your own CMake project
-----------------------------------------

Install the library to a folder of your choice:

.. code-block:: bash

    cmake -S . -B build -DCMAKE_INSTALL_PREFIX=/where/to/install/angle_calibration
    cmake --build build -j 4
    cmake --install build

In your project's ``CMakeLists.txt``, find the package and link against the ``angle_calibration`` target:

.. code-block:: cmake

    find_package(angle_calibration REQUIRED)
    target_link_libraries(your_target PRIVATE angle_calibration)

When you configure your project, tell CMake where you installed it:

.. code-block:: bash

    cmake -S . -B build -DCMAKE_PREFIX_PATH=/where/to/install/angle_calibration
