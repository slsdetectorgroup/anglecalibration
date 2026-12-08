// Dummy implementation of CalibrationPublisher used if angle_calibration is
// built without streaming support (ANGCAL_STREAMING=OFF). Does not depend on
// ZeroMQ and does nothing.

#include "CalibrationPublisher.hpp"

namespace angcal {

CalibrationPublisher::CalibrationPublisher() {
    throw std::logic_error(
        "CalibrationPublisher is not available because streaming "
        "support is disabled. Enable with -DANGCAL_STREAMING=ON");
};

CalibrationPublisher::CalibrationPublisher(
    const std::string &endpoint, [[maybe_unused]] const int send_timeout_ms)
    : m_endpoint(endpoint) {

    throw std::logic_error(
        "CalibrationPublisher is not available because streaming "
        "support is disabled. Enable with -DANGCAL_STREAMING=ON");
}

CalibrationPublisher::~CalibrationPublisher() = default;

void CalibrationPublisher::send_setup(
    [[maybe_unused]] const MythenDetector &mythen_detector,
    [[maybe_unused]] const HistogramMetaData &histogram_meta_data,
    [[maybe_unused]] const double base_peak_angle,
    [[maybe_unused]] NDView<const bool, 1> bad_channels,
    [[maybe_unused]] NDView<const double, 2> flatfield) {}

void CalibrationPublisher::send_step(
    [[maybe_unused]] const CalibrationStep &step) {}

void CalibrationPublisher::send_finished(
    [[maybe_unused]] const BCParameters &bc_parameters) {}

} // namespace angcal
