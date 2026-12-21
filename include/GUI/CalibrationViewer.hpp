#pragma once

#include "CalibrationPublisher.hpp"

#include <cstdint>
#include <memory>
#include <string>
#include <sys/types.h>

namespace angcal {

/**
 * @brief launches the display window visualizing the angle calibration in a
 * separate python process (python -m angcal.CalibrationGUI)
 *
 * The display process binds a ZMQ PULL socket to the given host and port and
 * receives the messages sent by a CalibrationPublisher connected to the same
 * host and port (see create_publisher()). The data does not pass through this
 * class
 * - it only manages the lifetime of the display process.
 *
 * @code
 * CalibrationViewer viewer; // throws if the display process exits early
 * auto publisher = viewer.create_publisher();
 * anglecalibration.calibrate(frames, detector_angles, base_peak_angle,
 *                            publisher.get());
 * // destructor waits until the window is closed
 * @endcode
 */
class CalibrationViewer {
  public:
    /**
     * @brief spawns the display process and checks that it does not exit
     * during startup
     * @param host IP address or hostname the display process binds to (a
     * hostname is resolved by the display process)
     * @param port port the display process binds to
     * @param wait_on_exit if true the destructor waits until the user closes
     * the window, otherwise the display process is terminated
     * @param startup_check_ms time the display process is watched for an
     * early exit [ms] (the reason is printed to stderr by the process)
     * @throws std::runtime_error if the display process could not be started
     * or exited within startup_check_ms (e.g. port already in use, host
     * cannot be resolved, missing python packages)
     */
    explicit CalibrationViewer(const std::string &host = "localhost",
                               uint16_t port = 5555, bool wait_on_exit = true,
                               int startup_check_ms = 2000);

    /**
     * @brief waits until the window is closed if wait_on_exit is true,
     * otherwise terminates the display process
     */
    ~CalibrationViewer();

    CalibrationViewer(const CalibrationViewer &) = delete;
    CalibrationViewer &operator=(const CalibrationViewer &) = delete;
    CalibrationViewer(CalibrationViewer &&) = delete;
    CalibrationViewer &operator=(CalibrationViewer &&) = delete;

    /// @brief IP address or hostname the display process is bound to
    const std::string &host() const { return m_host; }

    /// @brief port the display process is bound to
    uint16_t port() const { return m_port; }

    /// @brief whether the destructor waits for the window to be closed
    bool wait_on_exit() const { return m_wait_on_exit; }
    void wait_on_exit(const bool value) { m_wait_on_exit = value; }

    /// @brief process id of the display process
    pid_t pid() const { return m_pid; }
    // TODO: make this cross platform compatible

    /// @brief true if the display process is still running
    bool is_running();

    /**
     * @brief checks once without blocking whether the display process has
     * exited
     * @return true if the display process has exited
     */
    bool poll();

    /// @brief blocks until the display window is closed
    void wait();

    /**
     * @brief terminates the display process (SIGTERM, SIGKILL if it does not
     * exit within grace_period_ms)
     */
    void close(int grace_period_ms = 2000);

    /**
     * @brief creates a CalibrationPublisher connected to the display process
     */
    std::unique_ptr<CalibrationPublisher> create_publisher() const;

  private:
    void spawn(int startup_check_ms);

    std::string m_host;
    uint16_t m_port;
    bool m_wait_on_exit{true};
    pid_t m_pid{-1};
    bool m_exited{true};
};

} // namespace angcal
