#include "CalibrationPublisher.hpp"
#include "ZmqStreamingHelpers.hpp"
#include "aare/Dtype.hpp"
#include "aare/defs.hpp"
#include "logger.hpp"

#include <fmt/format.h>
#include <fmt/ranges.h>

#include <algorithm>
#include <cerrno>
#include <cmath>
#include <cstring>
#include <stdexcept>
#include <zmq.h>

namespace angcal {

/// @brief maximum number of queued messages before send blocks
constexpr int send_high_water_mark = 64; // TODO: should be member functions?

/// @brief time pending messages are kept after closing the socket [ms]
constexpr int linger_ms = 2000;

CalibrationPublisher::CalibrationPublisher() : m_active(false){};

CalibrationPublisher::CalibrationPublisher(const std::string &endpoint,
                                           const int send_timeout_ms)
    : m_endpoint(endpoint), m_active(true) {

    m_context = zmq_ctx_new();
    if (m_context == nullptr) {
        throw std::runtime_error(LOCATION +
                                 fmt::format("could not create ZMQ context: {}",
                                             zmq_strerror(zmq_errno())));
    }

    m_socket = zmq_socket(m_context, ZMQ_PUSH);
    if (m_socket == nullptr) {
        const std::string error = zmq_strerror(zmq_errno());
        zmq_ctx_term(m_context);
        throw std::runtime_error(
            LOCATION + fmt::format("could not create ZMQ socket: {}", error));
    }

    zmq_setsockopt(m_socket, ZMQ_SNDHWM, &send_high_water_mark,
                   sizeof(send_high_water_mark));
    zmq_setsockopt(m_socket, ZMQ_SNDTIMEO, &send_timeout_ms,
                   sizeof(send_timeout_ms));
    zmq_setsockopt(m_socket, ZMQ_LINGER, &linger_ms, sizeof(linger_ms));

    if (zmq_connect(m_socket, endpoint.c_str()) != 0) {
        const std::string error = zmq_strerror(zmq_errno());
        zmq_close(m_socket);
        zmq_ctx_term(m_context);
        throw std::runtime_error(
            LOCATION +
            fmt::format("could not connect to {}: {}", endpoint, error));
    }

    LOG(TLogLevel::logDEBUG)
        << fmt::format("streaming calibration process to {}", endpoint);
}

CalibrationPublisher::~CalibrationPublisher() {
    // waits at most linger_ms for pending messages to be delivered
    zmq_close(m_socket);
    zmq_ctx_term(m_context);
}

// TODO: check NDViews type - special type_trait
template <typename... NDViews>
void CalibrationPublisher::send_message(const std::string_view json_header,
                                        NDViews... arrays) {
    if (!m_active) {
        return;
    }

    const int flags = sizeof...(arrays) == 0
                          ? 0
                          : ZMQ_SNDMORE; // TODO: should this be one message or
                                         // the arrays are seperate messages?

    // only the first part of a multipart message can block
    if (zmq_send(m_socket, json_header.data(), json_header.size(), flags) < 0) {
        m_active = false;
        LOG(TLogLevel::logWARNING) << fmt::format(
            "could not send calibration state to {} ({}) - observer not "
            "responding, streaming is disabled",
            m_endpoint, zmq_strerror(zmq_errno()));
        return;
    }

    // comma fold is evaluated left to right - the last array ends the message
    size_t remaining = sizeof...(arrays);

    const bool all_sent =
        ((zmq_send(m_socket, arrays.data(), arrays.total_bytes(),
                   --remaining > 0 ? ZMQ_SNDMORE : 0) >= 0) &&
         ...);

    if (!all_sent) {
        m_active = false;
        LOG(TLogLevel::logWARNING) << fmt::format(
            "could not send calibration state to {} ({}) - observer not "
            "responding, streaming is disabled",
            m_endpoint, zmq_strerror(zmq_errno()));
        return;
    }

    // TODO: handle error
}

void CalibrationPublisher::send_setup(
    const MythenDetector &mythen_detector,
    const HistogramMetaData &histogram_meta_data, const double base_peak_angle,
    NDView<const bool, 1> bad_channels, NDView<const double, 2> flatfield) {

    if (!m_active) {
        return;
    }

    MessageHeader setup_header(MessageType::SETUP);

    setup_header.add_field("mythen_detector", mythen_detector);
    setup_header.add_field("histogram_meta_data", histogram_meta_data);
    setup_header.add_field("base_peak_angle", base_peak_angle);
    setup_header.add_field("bad_channels", bad_channels);
    setup_header.add_field("flatfield", flatfield);

    // TODO: arrays completely seperate from fields
    send_message(setup_header.json_object.dump(),
                 mythen_detector.disconnected_modules(),
                 mythen_detector.get_BCparameters().parameters.view(),
                 bad_channels, flatfield);
}

void CalibrationPublisher::send_step(const CalibrationStep &step) {

    if (!m_active) {
        return;
    }

    MessageHeader step_header(MessageType::CALIBRATIONSTEP);

    step_header.add_field("calibration_step", step);

    // TODO: also sending stuff not needed for the observer e.g. coupled
    // parameters
    send_message(step_header.json_object.dump(),
                 step.bc_parameters.parameters.view(),
                 step.frames_with_base_peak_overlap,
                 step.detector_angles_with_base_peak_overlap,
                 step.frames_with_base_peak_overlap_prev_module,
                 step.detector_angles_with_base_peak_overlap_prev_module);
}

void CalibrationPublisher::send_finished(const BCParameters &bc_parameters) {

    if (!m_active) {
        return;
    }

    MessageHeader finished_header(MessageType::FINISHED);
    finished_header.add_field("bc_parameters", bc_parameters.parameters.view());
    send_message(finished_header.json_object.dump(),
                 bc_parameters.parameters.view());
}

} // namespace angcal
