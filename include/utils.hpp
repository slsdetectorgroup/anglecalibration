#pragma once
#include "AngleCalibration.hpp"
#include "AngularConversion.hpp"
#include "MythenDetector.hpp"
#include "logger.hpp"

namespace angcal {

inline std::pair<double, double>
get_detector_range(EpicsMythenFileReader &mythen_file_reader) {

    // Files are ordered by angle already
    double min_detector_angle = mythen_file_reader.read_detector_angle(0);
    double max_detector_angle = mythen_file_reader.read_detector_angle(
        mythen_file_reader.total_frames() - 1);

    return std::make_pair(max_detector_angle, min_detector_angle);
}

inline void get_angle_range_of_module(EpicsMythenFileReader &mythen_file_reader,
                                      const MythenDetector &mythen_detector,
                                      const size_t module_index) {

    constexpr size_t last_strip = MythenDetector::strips_per_module() - 1;

    double detector_angle = mythen_file_reader.read_detector_angle(0);
    double max_left_module_angle =
        mythen_detector.diffraction_angle_from_DG_parameters(
            module_index, detector_angle, 0, 0.0);
    double max_right_module_angle =
        mythen_detector.diffraction_angle_from_DG_parameters(
            module_index, detector_angle, last_strip, +1.0);

    double min_left_module_angle = max_left_module_angle;
    double min_right_module_angle = max_right_module_angle;

    for (size_t frame = 0; frame < mythen_file_reader.total_frames(); ++frame) {
        detector_angle = mythen_file_reader.read_detector_angle(frame);
        double left_module_angle =
            mythen_detector.diffraction_angle_from_DG_parameters(
                module_index, detector_angle, 0, 0.0);
        double right_module_angle =
            mythen_detector.diffraction_angle_from_DG_parameters(
                module_index, detector_angle, last_strip, +1.0);

        if (left_module_angle < min_left_module_angle &&
            right_module_angle < min_right_module_angle) {
            min_left_module_angle = left_module_angle;
            min_right_module_angle = right_module_angle;
        }
        if (left_module_angle > max_left_module_angle &&
            right_module_angle > max_right_module_angle) {
            max_left_module_angle = left_module_angle;
            max_right_module_angle = right_module_angle;
        }
    }

    LOG(TLogLevel::logINFO) << fmt::format(
        "minimum module ROI [degrees]: {},{}, maximum module ROI [degrees]: "
        "{},{} for module "
        "{}",
        min_left_module_angle, min_right_module_angle, max_left_module_angle,
        max_right_module_angle, module_index);
}

inline void get_module_angle_ranges(EpicsMythenFileReader &mythen_file_reader,
                                    const MythenDetector &mythen_detector) {

    for (size_t module_idx = 0; module_idx < mythen_detector.num_modules();
         ++module_idx) {
        get_angle_range_of_module(mythen_file_reader, mythen_detector,
                                  module_idx);
    }
}

/**
 * @brief reads a comma separated file into a 2D buffer (rows x cols)
 * e.g. DG parameters with header "center,conversion,offset" and one row per
 * module
 * @param filename path to csv file
 * @param buffer view of buffer to fill, shape must match the csv data
 * @param skip_header if true the first line is skipped
 */
inline void read_csv(const std::filesystem::path &filename,
                     aare::NDView<double, 2> buffer,
                     const bool skip_header = true) {

    std::ifstream file(filename);
    if (!file.is_open()) {
        throw std::runtime_error("Could not open file: " + filename.string());
    }

    std::string line;
    if (skip_header) {
        std::getline(file, line);
    }

    ssize_t row = 0;
    while (std::getline(file, line)) {
        if (line.empty() || line == "\r")
            continue;

        if (row >= buffer.shape(0)) {
            throw std::runtime_error("More rows in " + filename.string() +
                                     " than expected (" +
                                     std::to_string(buffer.shape(0)) + ")");
        }

        std::stringstream line_stream(line);
        std::string value;
        ssize_t col = 0;

        while (std::getline(line_stream, value, ',')) {
            if (col >= buffer.shape(1)) {
                throw std::runtime_error(
                    "More columns in row " + std::to_string(row) + " of " +
                    filename.string() + " than expected (" +
                    std::to_string(buffer.shape(1)) + ")");
            }
            buffer(row, col) = std::stod(value);
            ++col;
        }

        if (col != buffer.shape(1)) {
            throw std::runtime_error(
                "Expected " + std::to_string(buffer.shape(1)) +
                " columns in row " + std::to_string(row) + " of " +
                filename.string() + " but got " + std::to_string(col));
        }
        ++row;
    }

    if (row != buffer.shape(0)) {
        throw std::runtime_error("Expected " + std::to_string(buffer.shape(0)) +
                                 " rows in " + filename.string() + " but got " +
                                 std::to_string(row));
    }
}

/**
 * @brief reads a comma separated file into a newly allocated 2D array
 * (rows x NumCols), the number of rows is determined from the file
 * @tparam T type of the values in the csv file
 * @tparam NumCols number of expected columns per row
 * @param filename path to csv file
 * @param skip_header if true the first line is skipped
 * @return array of shape (num_rows, NumCols)
 */
template <typename T, ssize_t NumCols>
NDArray<T, 2> read_csv(const std::filesystem::path &filename,
                       const bool skip_header = true) {
    static_assert(NumCols > 0, "NumCols must be positive");

    std::ifstream file(filename);
    if (!file.is_open()) {
        throw std::runtime_error("Could not open file: " + filename.string());
    }

    std::string line;
    if (skip_header) {
        std::getline(file, line);
    }

    std::vector<T> values;
    ssize_t row = 0;
    while (std::getline(file, line)) {
        if (line.empty() || line == "\r")
            continue;

        std::stringstream line_stream(line);
        std::string value;
        ssize_t col = 0;

        while (std::getline(line_stream, value, ',')) {
            if (col >= NumCols) {
                throw std::runtime_error(
                    "More columns in row " + std::to_string(row) + " of " +
                    filename.string() + " than expected (" +
                    std::to_string(NumCols) + ")");
            }
            if constexpr (std::is_floating_point_v<T>) {
                values.push_back(static_cast<T>(std::stod(value)));
            } else if constexpr (std::is_integral_v<T>) {
                values.push_back(static_cast<T>(std::stoll(value)));
            } else {
                std::stringstream value_stream(value);
                T parsed_value;
                if (!(value_stream >> parsed_value)) {
                    throw std::runtime_error("Could not parse value '" + value +
                                             "' in row " + std::to_string(row) +
                                             " of " + filename.string());
                }
                values.push_back(parsed_value);
            }
            ++col;
        }

        if (col != NumCols) {
            throw std::runtime_error("Expected " + std::to_string(NumCols) +
                                     " columns in row " + std::to_string(row) +
                                     " of " + filename.string() + " but got " +
                                     std::to_string(col));
        }
        ++row;
    }

    NDArray<T, 2> array(std::array<ssize_t, 2>{row, NumCols});
    std::copy(values.begin(), values.end(), array.begin());

    return array;
}

/**
 * @brief reads flatfield file (columns: strip_index, flatfield, error, ...)
 * @return array of shape (num_strips, 2) with flatfield value and error per
 * strip
 */
inline NDArray<double, 2> read_flatfield(const std::filesystem::path &filename,
                                         const ssize_t num_modules) {

    if (!std::filesystem::exists(filename)) {
        throw std::runtime_error(
            fmt::format("File {} does not exist\n", filename.string()));
    }

    const ssize_t num_strips =
        num_modules * MythenDetector::strips_per_module();

    NDArray<double, 2> flatfield({num_strips, 2}, 0.0);

    std::ifstream file(filename);

    if (!file.is_open()) {
        throw std::runtime_error("Could not open file: " + filename.string());
    }

    ssize_t strip_index;
    double flatfield_value, flatfield_error, val_1, val_2;
    std::string line;

    std::getline(file, line); // skip header
    while (file >> strip_index >> flatfield_value >> flatfield_error >> val_1 >>
           val_2) {
        if (strip_index < 0 || strip_index >= num_strips) {
            throw std::runtime_error(
                fmt::format("strip index {} in {} out of range (num strips {})",
                            strip_index, filename.string(), num_strips));
        }
        flatfield(strip_index, 0) = flatfield_value;
        flatfield(strip_index, 1) = flatfield_error;
    }

    return flatfield;
}

inline NDArray<bool, 1> read_bad_channels(const std::filesystem::path &filename,
                                          const ssize_t num_strips) {

    if (!std::filesystem::exists(filename)) {
        throw std::runtime_error(
            fmt::format("File {} does not exist\n", filename.string()));
    }

    NDArray<bool, 1> bad_channels({num_strips}, false);

    std::ifstream file(filename);

    if (!file.is_open()) {
        throw std::runtime_error("Could not open file: " + filename.string());
    }

    std::string line;

    size_t index = 0;
    try {
        while (std::getline(file, line)) {

            std::size_t pos = line.find("-");

            if (pos == std::string::npos) {
                index = std::stoi(line);
                if (index >= static_cast<size_t>(num_strips)) {
                    throw std::runtime_error(
                        fmt::format("strip index {} in {} out of range (num "
                                    "strips {})",
                                    index, filename.string(), num_strips));
                }
                bad_channels[index] = true;
            } else {
                size_t line_size = line.size();
                size_t start_index = std::stoi(line.substr(0, pos));
                size_t end_index =
                    std::stoi(line.substr(pos + 1, line_size - pos));
                if (start_index >= static_cast<size_t>(num_strips) ||
                    end_index >= static_cast<size_t>(num_strips) ||
                    start_index > end_index) {
                    throw std::runtime_error(fmt::format(
                        "strip index range {}-{} in {} out of range "
                        "(num strips {})",
                        start_index, end_index, filename.string(), num_strips));
                }
                for (size_t i = start_index; i <= end_index; ++i) {
                    bad_channels[i] = true;
                }
            }
        }
    } catch (const std::exception &e) {
        file.close();
        LOG(TLogLevel::logERROR) << e.what();
        throw std::runtime_error(
            fmt::format("Error reading bad channels from file {} at line: {}",
                        filename.string(), line));
    }

    file.close();

    return bad_channels;
}

} // namespace angcal