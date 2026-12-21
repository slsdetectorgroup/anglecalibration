#include "GUI/CalibrationViewer.hpp"
#include "logger.hpp"

#include <fmt/format.h>

#include <cerrno>
#include <chrono>
#include <cstdlib>
#include <cstring>
#include <stdexcept>
#include <thread>
#include <vector>

#include <signal.h>
#include <spawn.h>
#include <sys/wait.h>
#include <unistd.h>

extern char **environ;

namespace angcal {

namespace {

std::string exit_status_to_string(const int status) {
    if (WIFEXITED(status)) {
        return fmt::format("exit code {}", WEXITSTATUS(status));
    }
    if (WIFSIGNALED(status)) {
        return fmt::format("killed by signal {}", WTERMSIG(status));
    }
    return "unknown exit status";
}

std::vector<char *> to_c_array(std::vector<std::string> &strings) {
    std::vector<char *> c_array;
    c_array.reserve(strings.size() + 1);
    for (auto &string : strings) {
        c_array.push_back(string.data());
    }
    c_array.push_back(nullptr);
    return c_array;
}

} // namespace

CalibrationViewer::CalibrationViewer(const std::string &host,
                                     const uint16_t port,
                                     const bool wait_on_exit,
                                     const int startup_check_ms)
    : m_host(host), m_port(port), m_wait_on_exit(wait_on_exit) {
    spawn(startup_check_ms);
}

CalibrationViewer::~CalibrationViewer() {
    try {
        if (m_wait_on_exit) {
            wait();
        } else {
            close();
        }
    } catch (...) {
        // destructor must not throw
    }
}

void CalibrationViewer::spawn(const int startup_check_ms) {

    /// @brief python module run by the display process
    constexpr const char *viewer_module = "angcal.CalibrationGUI";

    const std::string python_executable = "python";

    std::vector<std::string> arguments{python_executable,
                                       "-m",
                                       viewer_module,
                                       "--host",
                                       m_host,
                                       "--port",
                                       std::to_string(m_port)};
    auto argv = to_c_array(arguments);

    // fork + exec, inherits environment, stdout and stderr of the parent
    const int spawn_error = posix_spawnp(
        &m_pid, python_executable.c_str(), nullptr, nullptr, argv.data(),
        environ); // inherit environment, stdout and stderr of the parent

    if (spawn_error != 0) {
        throw std::runtime_error(
            LOCATION + fmt::format("could not start display process '{}': {}",
                                   python_executable,
                                   std::strerror(spawn_error)));
    }
    m_exited = false;

    // catch early failures (missing packages, endpoint in use) - the reason
    // is printed to stderr by the display process
    const auto deadline = std::chrono::steady_clock::now() +
                          std::chrono::milliseconds(startup_check_ms);
    while (std::chrono::steady_clock::now() < deadline) {
        int status = 0;
        const pid_t result =
            waitpid(m_pid, &status, WNOHANG); // check if the process has exited
                                              // without blocking (parent)
        if (result == m_pid) {
            m_exited = true;
            throw std::runtime_error(
                LOCATION +
                fmt::format("calibration viewer on {}:{} exited ({}) - check "
                            "that '{} -m {}' runs (requires angcal, "
                            "pyqtgraph, pyzmq and a Qt binding)",
                            m_host, m_port, exit_status_to_string(status),
                            python_executable, viewer_module));
        }
        std::this_thread::sleep_for(std::chrono::milliseconds(20));
    }

    LOG(TLogLevel::logDEBUG) << fmt::format(
        "calibration viewer (pid {}) started on {}:{}", m_pid, m_host, m_port);
}

bool CalibrationViewer::poll() {
    if (m_exited) {
        return true;
    }
    int status = 0;
    const pid_t result = waitpid(m_pid, &status, WNOHANG);
    if (result == m_pid || (result < 0 && errno == ECHILD)) {
        m_exited = true;
    }
    return m_exited;
}

bool CalibrationViewer::is_running() { return !poll(); }

void CalibrationViewer::wait() {
    if (m_exited) {
        return;
    }
    int status = 0;
    pid_t result = 0;
    do {
        result = waitpid(m_pid, &status, 0);
    } while (result < 0 && errno == EINTR);

    // ECHILD: already reaped elsewhere (e.g. SIGCHLD set to SIG_IGN)
    if (result > 0 || errno == ECHILD) {
        m_exited = true;
    } else {
        throw std::runtime_error(
            LOCATION + fmt::format("waitpid failed: {}", std::strerror(errno)));
    }
}

void CalibrationViewer::close(const int grace_period_ms) {
    if (poll()) {
        return;
    }
    kill(m_pid, SIGTERM);

    const auto deadline = std::chrono::steady_clock::now() +
                          std::chrono::milliseconds(grace_period_ms);
    while (std::chrono::steady_clock::now() < deadline) {
        if (poll()) {
            return;
        }
        std::this_thread::sleep_for(std::chrono::milliseconds(10));
    }

    if (!poll()) {
        kill(m_pid, SIGKILL);
        wait();
    }
}

std::unique_ptr<CalibrationPublisher>
CalibrationViewer::create_publisher() const {
    return std::make_unique<CalibrationPublisher>(m_host, m_port);
}

} // namespace angcal
