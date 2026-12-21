#pragma once

#include "Parameters.hpp"
#include "aare/NDView.hpp"

#include <cstddef>
#include <cstdint>
#include <optional>
#include <vector>

namespace angcal {

/**
 * @brief optimization stage of the angle calibration
 */
enum class CalibrationStage : uint8_t {
    /// @brief optimization of module center distance L and angle delta
    COUPLED_PARAMETERS = 0,
    /// @brief optimization of angle between module center and beam (psi)
    OFFSET = 1
};

/**
 * @brief state of one step of the angle calibration, streamed to an observer
 * (e.g. the python CalibrationViewer) to visualize the calibration process
 */
struct CalibrationStep {
    /// @brief optimization stage of the step
    CalibrationStage stage{CalibrationStage::COUPLED_PARAMETERS};

    /// @brief index of the module being calibrated
    size_t module_index{};

    /// @brief iteration of the optimization
    size_t iteration{};

    /// @brief chi similarity criterion of the current BC parameters
    double chi_similarity{};

    /// @brief difference between the base peak centers of the module and the
    /// previous module [degrees] (only set in the offset stage)
    double difference_peak_centers{}; // TODO: maybe shouldnt be a std::optional

    /// @brief current BC parameters of the detector
    BCParameters bc_parameters{};

    /// @brief frames with base peak overlap
    aare::NDView<uint32_t, 2> frames_with_base_peak_overlap{};

    /// @brief detector angles of the frames with base peak overlap [degrees]
    aare::NDView<double, 1> detector_angles_with_base_peak_overlap{};

    /// @brief frames with base peak overlap of the contributing modules (one
    /// module in coupled parameters stage, previous module and module in
    /// offset stage)
    aare::NDView<uint32_t, 2> frames_with_base_peak_overlap_prev_module{};

    /// @brief detector angles of the frames with base peak overlap [degrees]
    aare::NDView<double, 1>
        detector_angles_with_base_peak_overlap_prev_module{};
};

} // namespace angcal
