cmake_minimum_required(VERSION 3.15)

project(angle_calibration 
DESCRIPTION "angle calibration library for PSI mythen detector"
LANGUAGES  CXX)

# Read VERSION file into project version
set(VERSION_FILE "${CMAKE_CURRENT_SOURCE_DIR}/VERSION")
file(READ "${VERSION_FILE}" VERSION_CONTENT)
string(STRIP "${VERSION_CONTENT}" PROJECT_VERSION_STRING)
set(PROJECT_VERSION ${PROJECT_VERSION_STRING})
message(STATUS "PROJECT_VERSION = ${PROJECT_VERSION}")

set(CMAKE_CXX_STANDARD 17)
set(CMAKE_CXX_STANDARD_REQUIRED ON)
set(CMAKE_CXX_EXTENSIONS OFF)

#Set default build type if none was specified
if (NOT CMAKE_BUILD_TYPE AND NOT CMAKE_CONFIGURATION_TYPES)
  message(STATUS "No build type selected, default to Release")
  set(CMAKE_BUILD_TYPE "Release" CACHE STRING "Build type (default Release)" FORCE)
endif()

#maybe add c++ 17 compiler tests
#set_std_fs_lib()

# Set lower / upper case project names
string(TOUPPER "${PROJECT_NAME}" PROJECT_NAME_UPPER)
string(TOLOWER "${PROJECT_NAME}" PROJECT_NAME_LOWER)

set(CMAKE_MODULE_PATH "${CMAKE_CURRENT_SOURCE_DIR}/cmake" ${CMAKE_MODULE_PATH})

# Set targets export name 
set(TARGETS_EXPORT_NAME "${PROJECT_NAME_LOWER}-targets")

include(FetchContent)

option(ANGCAL_PYTHON_BINDINGS "Build python bindings" OFF)
option(ANGCAL_TESTS "Build tests" OFF)
option(ANGCAL_DOCS "Build documentation" OFF)
option(ANGCAL_VERBOSE "print debug info" OFF)
option(ANGCAL_INSTALL_PYTHONEXT "Install the python extension in the install tree under CMAKE_INSTALL_PREFIX/angle_calibration/" OFF)
option(ASAN "Enable AddressSanitizer" OFF)
option(ANGCAL_FETCH_HDF5 "Use FetchContent to download hdf5-devel" OFF)
option(ANGCAL_FETCH_AARE "Use FetchContent to download aare from github" ON)
option(ANGCAL_FETCH_CATCH "Use FetchContent to download catch2" ON)
option(ANGCAL_FETCH_PYBIND11 "Use FetchContent to download pybind11" ON)
option(ANGCAL_STREAMING "Stream the calibration process over ZeroMQ to the CalibrationViewer (requires libzmq)" OFF)
option(ANGCAL_FETCH_ZMQ "Use FetchContent to download libzmq from github, otherwise use the system/conda installation (only used with ANGCAL_STREAMING)" OFF)

if(ANGCAL_FETCH_AARE)
    FetchContent_Declare(aare GIT_REPOSITORY https://github.com/slsdetectorgroup/aare
    GIT_TAG main) #how to use newest version #change to main
    FetchContent_MakeAvailable(aare)
    install(
        TARGETS aare_core
        EXPORT ${TARGETS_EXPORT_NAME}
    )
    install(TARGETS aare_compiler_flags
    EXPORT ${TARGETS_EXPORT_NAME}
    ) #mmh is this the way to go I think I will define the same compiler options twice now? can directly use aare_compiler_flags instead of compiler_flags
    message(STATUS "target: aare")
else()
    #set(AARE_INSTALL_PATH "/usr/local/aare" CACHE PATH "Installation directory for AARE")
    list(APPEND CMAKE_PREFIX_PATH ${AARE_INSTALL_PATH}) 
    message(STATUS "looking for aare in: ${CMAKE_PREFIX_PATH}")
    find_package(aare REQUIRED) 

    if(TARGET aare_core)
        message(STATUS "found aare_core target")
    else()
        message(FATAL_ERROR "aare_core target was not found!")
    endif()
    #message(STATUS "found aare: ${AARE_INCLUDE_DIRS}")

endif()

# fmt and nlohmann_json are usually provided by aare, only look for them if not
if(NOT TARGET fmt::fmt)
    find_package(fmt REQUIRED)
endif()

if(ANGCAL_STREAMING AND NOT TARGET nlohmann_json::nlohmann_json)
    find_package(nlohmann_json 3.11 REQUIRED)
endif()

if(ANGCAL_FETCH_HDF5)
    message(FATAL_ERROR "Fetching HDF5 via FetchContent is not supported here. Please install it via your system. 
    For Ubuntu: sudo apt install libhdf5-dev
    For Red Hat: sudo dnf install hdf5-devel
    For MacOS: brew install hdf5")
else()
    find_package(HDF5 QUIET COMPONENTS CXX REQUIRED)
    if (HDF5_FOUND)
        message(STATUS "Found HDF5: ${HDF5_INCLUDE_DIRS}")
    else()
        message(FATAL_ERROR "HDF5 was NOT found! Please install it via your system  
            For Ubuntu: sudo apt install libhdf5-dev
            For Red Hat: sudo dnf install hdf5-devel
            For MacOS: brew install hdf5")
    endif()
endif()

# ZeroMQ - used to stream the calibration process to the CalibrationViewer
set(ANGCAL_ZMQ_TARGET "")
set(ANGCAL_ZMQ_FIND_DEPENDENCY "")
set(ANGCAL_ZMQ_FETCHED OFF)
if(NOT ANGCAL_STREAMING)
    message(STATUS "Streaming of calibration process disabled (ANGCAL_STREAMING=OFF)")
elseif(TARGET libzmq-static)
    # already provided, e.g. by a parent project
    message(STATUS "Using already available ZeroMQ target libzmq-static")
    set(ANGCAL_ZMQ_TARGET libzmq-static)
elseif(TARGET libzmq)
    message(STATUS "Using already available ZeroMQ target libzmq")
    set(ANGCAL_ZMQ_TARGET libzmq)
elseif(ANGCAL_FETCH_ZMQ)
    FetchContent_Declare(
        libzmq
        GIT_REPOSITORY https://github.com/zeromq/libzmq.git
        GIT_TAG v4.3.5
        GIT_SHALLOW TRUE
    )
    # build only the static library
    set(BUILD_TESTS OFF CACHE BOOL "Switch off libzmq test build")
    set(BUILD_SHARED OFF CACHE BOOL "Switch off libzmq shared libs")
    set(WITH_PERF_TOOL OFF CACHE BOOL "")
    set(ENABLE_CPACK OFF CACHE BOOL "")
    set(ENABLE_CLANG OFF CACHE BOOL "")
    set(ENABLE_CURVE OFF CACHE BOOL "")
    set(ENABLE_DRAFTS OFF CACHE BOOL "")

    # Populate + add_subdirectory(EXCLUDE_FROM_ALL) to keep libzmq's own install rules out
    cmake_policy(PUSH)
    if(POLICY CMP0169)
        cmake_policy(SET CMP0169 OLD)
    endif()
    FetchContent_GetProperties(libzmq)
    if(NOT libzmq_POPULATED)
        FetchContent_Populate(libzmq)
        # libzmq 4.3.5 requires cmake 2.8.12 which is rejected by CMake >= 4
        set(CMAKE_POLICY_VERSION_MINIMUM 3.5)
        add_subdirectory(${libzmq_SOURCE_DIR} ${libzmq_BINARY_DIR} EXCLUDE_FROM_ALL)
        unset(CMAKE_POLICY_VERSION_MINIMUM)
    endif()
    cmake_policy(POP)

    message(STATUS "Fetched ZeroMQ v4.3.5")
    set(ANGCAL_ZMQ_TARGET libzmq-static)
    set(ANGCAL_ZMQ_FETCHED ON)
else()
    find_package(ZeroMQ 4 CONFIG QUIET)
    if(TARGET libzmq)
        message(STATUS "Found ZeroMQ: ${ZeroMQ_DIR}")
        set(ANGCAL_ZMQ_TARGET libzmq)
        set(ANGCAL_ZMQ_FIND_DEPENDENCY "find_dependency(ZeroMQ 4 CONFIG)")
    else()
        find_package(PkgConfig QUIET)
        if(PkgConfig_FOUND)
            pkg_check_modules(ZMQ QUIET IMPORTED_TARGET libzmq)
        endif()
        if(TARGET PkgConfig::ZMQ)
            message(STATUS "Found ZeroMQ (pkg-config): ${ZMQ_VERSION}")
            set(ANGCAL_ZMQ_TARGET PkgConfig::ZMQ)
            set(ANGCAL_ZMQ_FIND_DEPENDENCY "find_dependency(PkgConfig)\npkg_check_modules(ZMQ REQUIRED IMPORTED_TARGET libzmq)")
        else()
            message(FATAL_ERROR "ZeroMQ was NOT found! Please install it via your system or set ANGCAL_FETCH_ZMQ=ON
            For Ubuntu: sudo apt install libzmq3-dev
            For Red Hat: sudo dnf install zeromq-devel
            For MacOS: brew install zeromq
            For conda: conda install -c conda-forge zeromq")
        endif()
    endif()
endif()

add_library(compiler_flags INTERFACE) #INTERFACE 
target_compile_features(compiler_flags INTERFACE cxx_std_17)



if(MSVC) #Microsoft compiler
    target_compile_options(
        compiler_flags 
        INTERFACE
        /w # disable warnings
    ) #why no warnings?
else() #gcc clang compiler options
    target_compile_options(
        compiler_flags 
        INTERFACE 
            -Wall 
            -Wextra 
            -pedantic 
            -Wshadow 
            -Wold-style-cast
            -Wnon-virtual-dtor
            -Woverloaded-virtual
            -Wdouble-promotion
            -Wformat=2
            -Wredundant-decls
            -Wvla
            -Wdouble-promotion
            -Werror=return-type #important can cause segfault in optimzed build 
    )
endif()

if(CMAKE_BUILD_TYPE STREQUAL "Release")
    message(STATUS "Release build")
    if(MSVC)
        target_compile_options(compiler_flags INTERFACE /O2)
    else()
        target_compile_options(compiler_flags INTERFACE -O3)
    endif()
else()
    message(STATUS "Debug build")
    if(MSVC)
        target_compile_options(
            compiler_flags 
            INTERFACE 
                /Od 
                /Zi 
                /MDd
                /D_ITERATOR_DEBUG_LEVEL=2
        )
        target_link_options(
            compiler_flags
            INTERFACE
                /DEBUG:FULL
        )
    endif()
endif()

if(ASAN)
    message(STATUS "AddressSanitizer enabled")
    target_compile_options(
        compiler_flags 
        INTERFACE 
            -fsanitize=address,undefined,pointer-compare 
            -fno-omit-frame-pointer
            -g
    )
    target_link_options(compiler_flags 
    INTERFACE 
        -fsanitize=address,,undefined,pointer-compare 
            -fno-omit-frame-pointer
            -g
    )
endif()

set(PUBLICHEADERS
    ${CMAKE_CURRENT_SOURCE_DIR}/include/AngleCalibration.hpp
    ${CMAKE_CURRENT_SOURCE_DIR}/include/AngularConversion.hpp
    ${CMAKE_CURRENT_SOURCE_DIR}/include/CustomFiles.hpp
    ${CMAKE_CURRENT_SOURCE_DIR}/include/Flatfield.hpp
    ${CMAKE_CURRENT_SOURCE_DIR}/include/helpers/FileInterface.hpp
    ${CMAKE_CURRENT_SOURCE_DIR}/include/helpers/custom_errors.hpp
    ${CMAKE_CURRENT_SOURCE_DIR}/include/helpers/Hdf5FileReader.hpp
    ${CMAKE_CURRENT_SOURCE_DIR}/include/helpers/LogFile.hpp
    ${CMAKE_CURRENT_SOURCE_DIR}/include/helpers/ErrorPropagation.hpp
    ${CMAKE_CURRENT_SOURCE_DIR}/include/logger.hpp
    ${CMAKE_CURRENT_SOURCE_DIR}/include/MythenFileReader.hpp
    ${CMAKE_CURRENT_SOURCE_DIR}/include/Parameters.hpp
    ${CMAKE_CURRENT_SOURCE_DIR}/include/MythenDetector.hpp
    ${CMAKE_CURRENT_SOURCE_DIR}/include/PhotonCountProcessing.hpp
    ${CMAKE_CURRENT_SOURCE_DIR}/include/PhotonCountCorrection.hpp
    ${CMAKE_CURRENT_SOURCE_DIR}/include/WeightedAngularHistogram.hpp
    ${CMAKE_CURRENT_SOURCE_DIR}/include/GUI/CalibrationPublisher.hpp
    ${CMAKE_CURRENT_SOURCE_DIR}/include/GUI/CalibrationStep.hpp
    ${CMAKE_CURRENT_SOURCE_DIR}/include/HistogramMetaData.hpp
) 

set(SourceFiles 
    ${CMAKE_CURRENT_SOURCE_DIR}/src/AngleCalibration.cpp
    ${CMAKE_CURRENT_SOURCE_DIR}/src/AngularConversion.cpp
    ${CMAKE_CURRENT_SOURCE_DIR}/src/FlatField.cpp
    ${CMAKE_CURRENT_SOURCE_DIR}/src/Parameters.cpp
    ${CMAKE_CURRENT_SOURCE_DIR}/src/MythenDetector.cpp
    ${CMAKE_CURRENT_SOURCE_DIR}/src/MythenFileReader.cpp
    ${CMAKE_CURRENT_SOURCE_DIR}/src/WeightedAngularHistogram.cpp 
)

if(ANGCAL_STREAMING)
    list(APPEND PUBLICHEADERS ${CMAKE_CURRENT_SOURCE_DIR}/include/GUI/ZmqStreamingHelpers.hpp)
    list(APPEND PUBLICHEADERS ${CMAKE_CURRENT_SOURCE_DIR}/include/GUI/CalibrationViewer.hpp)
    list(APPEND SourceFiles ${CMAKE_CURRENT_SOURCE_DIR}/src/GUI/CalibrationPublisher.cpp)
    list(APPEND SourceFiles ${CMAKE_CURRENT_SOURCE_DIR}/src/GUI/CalibrationViewer.cpp)
else()
    # no-op publisher without ZeroMQ dependency
    list(APPEND SourceFiles ${CMAKE_CURRENT_SOURCE_DIR}/src/GUI/CalibrationPublisherDummy.cpp)
endif()

add_library(angle_calibration STATIC ${SourceFiles})  

target_include_directories(angle_calibration PUBLIC "$<BUILD_INTERFACE:${CMAKE_CURRENT_SOURCE_DIR}/include>" 
    "$<INSTALL_INTERFACE:${CMAKE_INSTALL_INCLUDEDIR}>")

target_link_libraries(angle_calibration PUBLIC aare_core HDF5::HDF5 fmt::fmt PRIVATE compiler_flags ${ANGCAL_ZMQ_TARGET})
if(ANGCAL_STREAMING)
    # nlohmann/json is included in the public header ZmqStreamingHelpers.hpp
    target_link_libraries(angle_calibration PUBLIC nlohmann_json::nlohmann_json)
endif()

get_property(allTargets DIRECTORY ${CMAKE_CURRENT_SOURCE_DIR} PROPERTY BUILDSYSTEM_TARGETS)
message(STATUS "Available targets: ${allTargets}")

get_target_property(LIBS angle_calibration INTERFACE_LINK_LIBRARIES)
message(STATUS "angle_calibration link libraries: ${LIBS}")

if(ANGCAL_PYTHON_BINDINGS)
    add_subdirectory(python)
endif()


add_subdirectory(examples)

if(ANGCAL_TESTS)
    enable_testing()
    add_subdirectory(tests)
endif()

if(ANGCAL_PYTHON_BINDINGS)
    set_property(TARGET angle_calibration PROPERTY POSITION_INDEPENDENT_CODE ON) 
endif()

if(ANGCAL_DOCS)
    add_subdirectory(docs)
endif()

if(ANGCAL_VERBOSE)
    target_compile_definitions(angle_calibration PUBLIC ANGCAL_VERBOSE)
    target_compile_definitions(angle_calibration PUBLIC ANGCAL_LOG_LEVEL=angcal::logDEBUG)
else()
    target_compile_definitions(angle_calibration PUBLIC ANGCAL_LOG_LEVEL=angcal::logINFO)
endif()


set_target_properties(angle_calibration PROPERTIES
    PUBLIC_HEADER "${PUBLICHEADERS}" 
)

#only build library if not added in other cmake with add_subdirectory 
if (CMAKE_CURRENT_SOURCE_DIR STREQUAL CMAKE_SOURCE_DIR)
if(ANGCAL_STREAMING AND ANGCAL_FETCH_ZMQ)
    # static libzmq built through aare has to be part of the export set
    install(TARGETS libzmq-static EXPORT "${TARGETS_EXPORT_NAME}"
            ARCHIVE DESTINATION ${CMAKE_INSTALL_LIBDIR})
endif()
install(TARGETS angle_calibration compiler_flags EXPORT "${TARGETS_EXPORT_NAME}" 
        LIBRARY DESTINATION ${CMAKE_INSTALL_LIBDIR}
        ARCHIVE DESTINATION ${CMAKE_INSTALL_LIBDIR}
        PUBLIC_HEADER DESTINATION ${CMAKE_INSTALL_INCLUDEDIR}/angle_calibration)
        set(CMAKE_INSTALL_DIR "share/cmake/${PROJECT_NAME}")
        set(PROJECT_LIBRARIES angle_calibration compiler_flags )
        include(cmake/package_config.cmake)
endif()

if(NOT ANGCAL_FETCH_AARE)
add_custom_target(
    check-format
    COMMAND find \( -name "*.cpp" -o -name "*.hpp" \) -not -path "./build/*" | xargs -I {} -n 1 -P 10 bash -c  "clang-format -Werror -style=\"file:.clang-format\" {} | diff {} -"
    WORKING_DIRECTORY ${CMAKE_CURRENT_SOURCE_DIR}
    COMMENT "Checking code formatting with clang-format"
    VERBATIM
    
)

add_custom_target(
    format-files
    COMMAND find \( -name "*.cpp" -o -name "*.hpp" \) -not -path "./build/*" | xargs -I {} -n 1 -P 10 bash -c "clang-format -i -style=\"file:.clang-format\" {}"
    WORKING_DIRECTORY ${CMAKE_CURRENT_SOURCE_DIR}
    COMMENT "Formatting with clang-format"
    VERBATIM
)

add_custom_target(
    clang-tidy
    COMMAND find \( -path "./src/*" -a -not -path "./src/python/*" -a \( -name "*.cpp"   -not -name "*.test.cpp" \)  \)    -not -name "CircularFifo.hpp" -not -name "ProducerConsumerQueue.hpp" -not -name "VariableSizeClusterFinder.hpp" | xargs -I {} -n 1 -P 10 bash -c "${CLANG_TIDY_COMMAND} --config-file=.clang-tidy -p build {}"
    WORKING_DIRECTORY ${CMAKE_CURRENT_SOURCE_DIR}
    COMMENT "linting with clang-tidy"
    VERBATIM
)
endif()


