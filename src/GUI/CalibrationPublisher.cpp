#include "GUI/CalibrationPublisher.hpp"
#include "GUI/ZmqStreamingHelpers.hpp"
#include "aare/Dtype.hpp"
#include "aare/defs.hpp"
#include "logger.hpp"

#include <fmt/format.h>
#include <fmt/ranges.h>

#include <algorithm>
#include <cerrno>
#include <chrono>
#include <cmath>
#include <cstring>
#include <stdexcept>
#include <thread>
#include <zmq.h>

namespace angcal {

CalibrationPublisher::CalibrationPublisher(const std::string &host,
                                           const uint16_t port)
    : m_host(host), m_port(port),
      m_endpoint(fmt::format("tcp://{}:{}", host, port)) {

    /// @brief maximum number of queued messages before send blocks - keeps the
    /// calibration in step with the observer
    constexpr int send_high_water_mark = 1;

    /// @brief time pending messages are kept after closing the socket [ms]
    constexpr int linger_ms = 2000;

    /// @brief connection events of the PUSH socket that are monitored
    constexpr int monitored_events = ZMQ_EVENT_DISCONNECTED;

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
    zmq_setsockopt(m_socket, ZMQ_LINGER, &linger_ms, sizeof(linger_ms));

    // the monitor reports when the observer disconnects, a blocked send
    // would otherwise wait forever
    const std::string monitor_endpoint = fmt::format(
        "inproc://angcal-publisher-monitor-{}", static_cast<void *>(this));
    m_monitor = zmq_socket(m_context, ZMQ_PAIR);
    if (m_monitor == nullptr ||
        zmq_socket_monitor(m_socket, monitor_endpoint.c_str(),
                           monitored_events) != 0 ||
        zmq_connect(m_monitor, monitor_endpoint.c_str()) != 0) {
        const std::string error = zmq_strerror(zmq_errno());
        if (m_monitor != nullptr) {
            zmq_close(m_monitor);
        }
        zmq_close(m_socket);
        zmq_ctx_term(m_context);
        throw std::runtime_error(
            LOCATION + fmt::format("could not monitor ZMQ socket: {}", error));
    }

    // ZMQ resolves hostnames on connect
    if (zmq_connect(m_socket, m_endpoint.c_str()) != 0) {
        const std::string error = zmq_strerror(zmq_errno());
        zmq_socket_monitor(m_socket, nullptr, 0);
        zmq_close(m_monitor);
        zmq_close(m_socket);
        zmq_ctx_term(m_context);
        throw std::runtime_error(
            LOCATION +
            fmt::format("could not connect to {}: {}", m_endpoint, error));
    }

    LOG(TLogLevel::logDEBUG)
        << fmt::format("streaming calibration process to {}", m_endpoint);

    m_active = true;
}

CalibrationPublisher::~CalibrationPublisher() {
    if (m_context == nullptr) {
        return; // default constructed
    }
    zmq_socket_monitor(m_socket, nullptr, 0);
    zmq_close(m_monitor);
    // waits at most linger_ms for pending messages to be delivered (0 if
    // the observer disconnected)
    zmq_close(m_socket);
    zmq_ctx_term(m_context);
}

void CalibrationPublisher::deactivate(const std::string &reason) {
    m_active = false;
    // nobody receives the pending messages - do not wait for them on close
    const int no_linger = 0;
    zmq_setsockopt(m_socket, ZMQ_LINGER, &no_linger, sizeof(no_linger));
    LOG(TLogLevel::logWARNING) << fmt::format(
        "calibration streaming to {} disabled: {} - calibration continues",
        m_endpoint, reason);
}

bool CalibrationPublisher::observer_disconnected() {
    bool disconnected = false;
    // each event is a two part message: (uint16 event, uint32 value), address
    while (true) {
        zmq_msg_t event_part;
        zmq_msg_init(&event_part);
        if (zmq_msg_recv(&event_part, m_monitor, ZMQ_DONTWAIT) < 0) {
            zmq_msg_close(&event_part);
            break; // no more pending events
        }
        uint16_t event = 0;
        if (zmq_msg_size(&event_part) >= sizeof(event)) {
            std::memcpy(&event, zmq_msg_data(&event_part), sizeof(event));
        }
        zmq_msg_close(&event_part);

        zmq_msg_t address_part;
        zmq_msg_init(&address_part);
        zmq_msg_recv(&address_part, m_monitor, 0);
        zmq_msg_close(&address_part);

        if (event == ZMQ_EVENT_DISCONNECTED) {
            disconnected = true;
        }
    }
    return disconnected;
}

bool CalibrationPublisher::wait_until_writable() {
    zmq_pollitem_t items[] = {{m_socket, 0, ZMQ_POLLOUT, 0},
                              {m_monitor, 0, ZMQ_POLLIN, 0}};
    while (true) {
        // a disconnect is reported even if the socket is still writable
        // (messages would only be queued for a reconnect)
        if (observer_disconnected()) {
            deactivate("observer disconnected");
            return false;
        }
        if (zmq_poll(items, 2, -1) < 0) {
            if (zmq_errno() == EINTR) {
                deactivate("interrupted by a signal");
            } else {
                deactivate(zmq_strerror(zmq_errno()));
            }
            return false;
        }
        if ((items[0].revents & ZMQ_POLLOUT) != 0 &&
            (items[1].revents & ZMQ_POLLIN) == 0) {
            return true;
        }
    }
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

    // only the first part of a multipart message can block: wait until the
    // observer took the previous message (or disconnected)
    while (true) {
        if (!wait_until_writable()) {
            return;
        }
        if (zmq_send(m_socket, json_header.data(), json_header.size(),
                     flags | ZMQ_DONTWAIT) >= 0) {
            break;
        }
        if (zmq_errno() != EAGAIN) {
            deactivate(fmt::format("could not send message ({})",
                                   zmq_strerror(zmq_errno())));
            return;
        }
    }

    // comma fold is evaluated left to right - the last array ends the message
    size_t remaining = sizeof...(arrays);

    const bool all_sent =
        ((zmq_send(m_socket, arrays.data(), arrays.total_bytes(),
                   --remaining > 0 ? ZMQ_SNDMORE : 0) >= 0) &&
         ...);

    if (!all_sent) {
        deactivate(fmt::format("could not send message ({})",
                               zmq_strerror(zmq_errno())));
    }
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
