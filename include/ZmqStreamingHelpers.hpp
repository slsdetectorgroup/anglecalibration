#include "WeightedMoments.hpp"
#include "aare/Dtype.hpp"
#include "aare/NDArray.hpp"
#include "aare/NDView.hpp"
#include <nlohmann/json.hpp>

using json = nlohmann::ordered_json;
using namespace aare;

namespace angcal {

/// @brief numpy dtype string of T (aare::Dtype does not support bool)
template <typename T> inline std::string numpy_dtype() {
    if constexpr (std::is_same_v<std::remove_cv_t<T>, bool>) {
        return "|b1";
    } else {
        return Dtype(typeid(T)).to_string();
    }
}

/// arrays are sent as separate binary message parts, the header only holds
/// their dtype and shape
template <typename T, ssize_t Ndim>
inline json to_json(const NDView<T, Ndim> value) {

    return json::object(
        {{"dtype", numpy_dtype<T>()}, {"shape", value.shape()}});
}

template <typename T> inline json json_value(const T &value) {
    return json(value);
}

// TODO: should these be defined in here or where they are needed?
inline json to_json(const HistogramMetaData &value) {
    json json_object;
    json_object["angular_range"] = json_value(value.angular_range);
    json_object["bin_width"] = json_value(value.bin_width);
    return json_object;
}

inline json to_json(const MythenDetector &value) {
    return json{
        {"num_modules", json_value(value.num_modules())},
        {"average_distance_sample_pixel",
         json_value(value.average_distance_sample_pixel())},
        {"average_solid_angle", json_value(value.average_solid_angle())},
        {"sample_detector_offset", json_value(value.sample_detector_offset())},
        {"offset", json_value(value.offset())},
        {"elastic_correction_factor",
         json_value(value.elastic_correction_factor())},
        {"detector_vertical_axis_offset",
         json_value(value.detector_vertical_axis_offset())},
        {"sample_x_displacement", json_value(value.sample_x_displacement())},
        {"sample_y_displacement", json_value(value.sample_y_displacement())},
        {"dead_time", json_value(value.dead_time())},
        {"disconnected_modules", to_json(value.disconnected_modules())},
        {"BCparameters", to_json(value.get_BCparameters().parameters.view())}};
}

// {"disconnected_modules" : {"dtype" : array_type, "shape" : shape}}

inline json to_json(const CalibrationStep &value) {
    return json{
        {"stage", json_value(value.stage)},
        {"module_index", json_value(value.module_index)},
        {"iteration", json_value(value.iteration)},
        {"chi_similarity", json_value(value.chi_similarity)},
        {"difference_peak_centers", json_value(value.difference_peak_centers)},
        {"bc_parameters", to_json(value.bc_parameters.parameters.view())},
        {"frames_with_base_peak_overlap",
         to_json(value.frames_with_base_peak_overlap)},
        {"detector_angles_with_base_peak_overlap",
         to_json(value.detector_angles_with_base_peak_overlap)},
        {"frames_with_base_peak_overlap_prev_module",
         to_json(value.frames_with_base_peak_overlap_prev_module)},
        {"detector_angles_with_base_peak_overlap_prev_module",
         to_json(value.detector_angles_with_base_peak_overlap_prev_module)}};
}

// TODO: needs a tostring? for MessageType to convert enum to string for JSON
// and a string_to
enum MessageType : uint8_t { SETUP, CALIBRATIONSTEP, FINISHED };

struct MessageHeader {

    MessageType m_message_type;
    json json_object;

    MessageHeader(const MessageType &type) : m_message_type(type) {
        json_object["message_type"] = static_cast<uint8_t>(m_message_type);
        json_object["fields"] =
            json::object(); // maps field name to its value (arrays: dtype and
                            // shape of the binary message part)
    }

    // do i need to check infinity or NaN for floating point values?
    template <typename T,
              std::enable_if_t<std::is_arithmetic_v<T>, bool> = true>
    void add_field(const std::string &name, const T &value) {
        json_object["fields"][name] = value;
    }

    template <typename T, ssize_t Ndim>
    void add_field(const std::string &name, const NDView<T, Ndim> value) {
        json_object["fields"][name] = to_json(value);
    }

    template <typename Struct,
              std::enable_if_t<std::is_class_v<Struct>, bool> = true>
    void add_field(const std::string &name, const Struct &value) {
        // TODO: check if Struct has a to_json() method and handle accordingly -
        // evaluated at compile time anyway?
        json_object["fields"][name] = to_json(value);
    }
};

} // namespace angcal