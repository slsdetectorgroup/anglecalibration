#pragma once

#include "CalibrationStep.hpp"
#include "HistogramMetaData.hpp"
#include "MythenDetector.hpp"
#include "aare/NDView.hpp"

#include <string>
#include <string_view>
#include <vector>

namespace angcal {

using namespace aare;

/**
 * @brief streams the state of the angle calibration over ZeroMQ to an observer
 * e.g. the python CalibrationViewer (angcal.CalibrationViewer)
 *
 * Connects a ZMQ PUSH socket to the endpoint the observer binds to. Every
 * message is a multipart message:
 *  - part 0: message type ("setup", "step" or "finished")
 *  - part 1: JSON header with scalar values and a list "arrays" describing the
 *    binary parts as {"name", "dtype" (numpy dtype string), "shape"}
 *  - part 2...: raw array data (C-order) in the order given by "arrays"
 *
 * Only handles the communication - no plotting.
 */
class CalibrationPublisher {
  public:
    /**
     * @brief default constructor, does not connect to any endpoint
     */
    explicit CalibrationPublisher();

    /**
     * @brief connects to the observer
     * @param endpoint ZMQ endpoint the observer binds to e.g.
     * "tcp://127.0.0.1:5555"
     *
     * Sends block until the observer has taken the previous message, so the
     * calibration runs at the pace of the observer and no message is lost.
     * If the observer disconnects (e.g. the window is closed), streaming is
     * disabled and the calibration continues without it.
     */
    explicit CalibrationPublisher(const std::string &endpoint);

    ~CalibrationPublisher();

    CalibrationPublisher(const CalibrationPublisher &) = delete;
    CalibrationPublisher &operator=(const CalibrationPublisher &) = delete;
    CalibrationPublisher(CalibrationPublisher &&) = delete;
    CalibrationPublisher &operator=(CalibrationPublisher &&) = delete;

    /// @brief endpoint the publisher is connected to
    const std::string &endpoint() const { return m_endpoint; }

    /// @brief false if streaming was disabled after a failed send
    bool is_active() const { return m_active; }

    /**
     * @brief sends the detector specifications and histogram meta data used
     * to setup the observer (sent at the start of every calibration)
     * @param mythen_detector detector specifications and current BC parameters
     * @param histogram_meta_data fixed angle width histogram of the base peak
     * ROI
     * @param base_peak_angle angle of base peak [degrees]
     * @param bad_channels bad channels of detector (num_strips)
     * @param flatfield normalized flatfield (num_strips, 2)
     */
    void send_setup(const MythenDetector &mythen_detector,
                    const HistogramMetaData &histogram_meta_data,
                    double base_peak_angle, NDView<const bool, 1> bad_channels,
                    NDView<const double, 2> flatfield);

    /**
     * @brief sends one calibration step. For each module only the frames
     * given by BasePeakFrames::frame_indices and only the channels of the
     * module are sent.
     */
    void send_step(const CalibrationStep &step);

    /**
     * @brief signals the end of a calibration
     * @param bc_parameters calibrated BC parameters
     */
    void send_finished(const BCParameters &bc_parameters);

    /// @brief description of a binary message part
    struct ArrayPart {
        std::string name;
        std::string dtype;
        std::vector<ssize_t> shape;
        const void *data;
        size_t num_bytes;
    };

  private:
    template <typename... NDViews>
    void send_message(const std::string_view json_header, NDViews... arrays);

    /**
     * @brief blocks until the socket can take the next message
     * @return false if the observer disconnected or the wait was interrupted
     * by a signal
     */
    bool wait_until_writable();

    /// @brief reads all pending monitor events, true if the observer
    /// disconnected
    bool observer_disconnected();

    /// @brief disables streaming, pending messages are dropped on close
    void deactivate(const std::string &reason);

    std::string m_endpoint{
        "tcp://127.0.0.1:5555"}; // TODO: maybe should be a struct
    // TODO: actually only set the port use localhost
    bool m_active{false};
    void *m_context{nullptr};
    void *m_socket{nullptr};
    /// @brief PAIR socket receiving the connection events of m_socket
    void *m_monitor{nullptr};
};

} // namespace angcal
