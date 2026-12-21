# AGENT.md

This file provides guidance to coding agents when working with code in this repository.

## Overview

C++17 library (`angle_calibration`, namespace `angcal`) with pybind11 bindings (`angcal`) to calibrate the module geometry of the PSI Mythen strip detector and convert raw photon counts to diffraction patterns. The math is described in `docs/src/theory.rst`.

## Build

Requires HDF5 (system install) and a Python with numpy and matplotlib, even for C++-only builds (`plotting/` links matplotlib-cpp). aare, Catch2, pybind11 and matplotlib-cpp are fetched by CMake.

```bash
cmake -S . -B build -DANGCAL_TESTS=ON -DANGCAL_PYTHON_BINDINGS=ON -DANGCAL_STREAMING=ON
cmake --build build -j 4
```

- `ANGCAL_STREAMING` (default OFF) needs libzmq; add `-DANGCAL_FETCH_ZMQ=ON` to fetch it. Use it whenever building the bindings: `bind_CalibrationViewer.hpp` is compiled unconditionally, but `CalibrationViewer.cpp` only with streaming.
- `ANGCAL_VERBOSE=ON` enables debug logging, `ASAN=ON` the sanitizers.
- Docs: configure with `-DANGCAL_DOCS=ON -DANGCAL_PYTHON_BINDINGS=ON`, then `make docs`. The conda environment is `etc/dev-env.yml`.
- The Python package is assembled in `build/angcal`; use it with `export PYTHONPATH=$PWD/build:$PYTHONPATH`. Python files are copied at configure time and must be listed in `PYTHON_FILES` in `python/CMakeLists.txt`.
- New C++ sources and public headers must be added to the lists in the top-level `CMakeLists.txt`, new C++ tests to `tests/CMakeLists.txt`.

## Test

```bash
./build/run_tests "~[.files]"                  # what CI runs: no external data needed
./build/run_tests "check diffraction angle"    # single test by name
./build/run_tests "[utils]"                    # by tag
python -m pytest python/tests/test_rate_correction.py
```

- Tests that need measured data are tagged `[.files]` and read `ANGCAL_TEST_DATA`.
- Run Python tests per file. `test_conversion.py` and `test_flatfieldcreation.py` are scripts that run at import, and several files use hard-coded local paths. CI does not run Python tests.
- Examples (`build/run_calibration`, `build/run_conversion`, `python/examples/`) read `ANGCAL_CALIBRATION_DATA`, `ANGCAL_CONVERSION_DATA` or `ANGCAL_FLATFIELD_DATA`. The README links the datasets on Zenodo.

## Format

`clang-format -i <files>` (LLVM style, 4 spaces, 80 columns). The CMake targets `check-format`, `format-files` and `clang-tidy` only exist with `-DANGCAL_FETCH_AARE=OFF`.

## Architecture

**Data flow:** `EpicsMythenFileReader` (HDF5) → frames and detector angles → photon count correction → `WeightedAngularHistogram` → either the calibration objective (`AngleCalibration`) or a diffraction pattern (`convert()` in `AngularConversion`).

- `MythenDetector` holds the geometry and is shared by `shared_ptr` between `FlatField`, `AngleCalibration` and the histogram. Calibration modifies it in place.
- `WeightedAngularHistogram::accumulate_frame` is the shared core: it corrects each strip and redistributes it to fixed angle width bins as weighted moments of order 0-2. The template parameter selects BC or DG parameters.
- Corrections are CRTP functors in `PhotonCountCorrection.hpp`, built from the functions in `PhotonCountProcessing.hpp`. Calibration uses fewer corrections than conversion (no rate or incident intensity correction).
- `AngleCalibration::calibrate` goes module by module: it first optimizes the coupled parameters (L, δ) on the module alone, then the offset ψ against the previous module. Module 0 has no offset optimization. The objective is a chi similarity over the base peak ROI; derivatives are finite differences (`Optimization.hpp`).

### Parameter sets

`Parameters.hpp` defines DG (historic file format), EE (simple geometry) and BC (used for optimization), with conversions between them.

- `MythenDetector` stores BC and DG separately, and its setters do not sync them. Calibration updates BC only, while `convert()` uses DG. `AngleCalibration::get_DGparameters()` converts BC to DG and writes the result into the detector, so call it before converting with calibrated parameters.
- A negative sign on the conversion (DG) or module distance (BC/EE) marks a flipped module with reversed strip order.

### Conventions

- Angles are in degrees, distances in mm. Each module has 1280 strips; global strip index = `module_index * 1280 + strip_index`.
- `-1.0` means "no data" in flatfields, histograms and diffraction patterns.
- Flatfields have shape `(num_strips, 2)`: value and error. `bad_channels` is true for bad strips; a module with only bad strips is "disconnected" and skipped.
- Frames passed to `calibrate` must be sorted by detector angle.
- `NDView` is non-owning (aare). The histogram and correction functors keep views of the bad channels and flatfield, which must outlive them.

### Live calibration viewer

`calibrate` takes an optional `CalibrationPublisher*`, which streams setup, step and finished messages over ZMQ PUSH. `CalibrationViewer` (C++) spawns `python -m angcal.CalibrationGUI`, which binds the PULL socket, decodes with `MessageDecoder.py` and plots with pyqtgraph. The interpreter is `python` from `PATH` and inherits the environment, so `angcal` must be importable there (e.g. via `PYTHONPATH`).

- Wire format: part 0 is a JSON header `{"message_type", "fields"}`, followed by raw C-order arrays in a fixed order. When changing a message, update `ZmqStreamingHelpers.hpp`, `CalibrationPublisher.cpp` and `MessageDecoder.py` together.
- Without streaming, `CalibrationPublisherDummy.cpp` is compiled instead and its constructors throw. Python code can check `angcal.streaming_supported`.


### Coding Guidelines

If utility functions are already implemented try to use the aare ones - dont reimplement. 