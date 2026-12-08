#include "WeightedMoments.hpp"
#include "aare/Dtype.hpp"
#include "aare/NDArray.hpp"
#include "aare/NDView.hpp"
#include <nlohmann/json.hpp>

using json = nlohmann::ordered_json;
using namespace aare;

namespace angcal {

template <typename T, ssize_t Ndim>
inline json to_json(const NDView<T, Ndim> value) {

    return json::object(
        {{"type", Dtype(typeid(T)).to_string()}, {"shape", value.shape()}});
}

template <typename T> inline json typed_value(const T &value) {
    return json::object({{"type", typeid(T).name()}, {"value", value}});
}

template <typename T, ssize_t Ndim>
inline json typed_value(const NDView<T, Ndim> &value) {
    return json::object({{"type", "NDArray"}, {"value", to_json(value)}});
}

// TODO: should these be defined in here or where they are needed?
inline json to_json(const HistogramMetaData &value) {
    json json_object;
    json_object["angular_range"] = typed_value(value.angular_range);
    json_object["bin_width"] = typed_value(value.bin_width);
    return json_object;
}

inline json to_json(const MythenDetector &value) {
    return json{
        {"num_modules", typed_value(value.num_modules())},
        {"average_distance_sample_pixel",
         typed_value(value.average_distance_sample_pixel())},
        {"average_solid_angle", typed_value(value.average_solid_angle())},
        {"sample_detector_offset", typed_value(value.sample_detector_offset())},
        {"offset", typed_value(value.offset())},
        {"elastic_correction_factor",
         typed_value(value.elastic_correction_factor())},
        {"detector_vertical_axis_offset",
         typed_value(value.detector_vertical_axis_offset())},
        {"sample_x_displacement", typed_value(value.sample_x_displacement())},
        {"sample_y_displacement", typed_value(value.sample_y_displacement())},
        {"dead_time", typed_value(value.dead_time())},
        {"disconnected_modules", typed_value(value.disconnected_modules())},
        {"BCparameters",
         typed_value(value.get_BCparameters().parameters.view())}};
}

inline json to_json(const CalibrationStep &value) {
    return json{
        {"stage", typed_value(value.stage)},
        {"module_index", typed_value(value.module_index)},
        {"iteration", typed_value(value.iteration)},
        {"chi_similarity", typed_value(value.chi_similarity)},
        {"difference_peak_centers", typed_value(value.difference_peak_centers)},
        {"bc_parameters", typed_value(value.bc_parameters.parameters.view())},
        {"frames_with_base_peak_overlap",
         typed_value(value.frames_with_base_peak_overlap)},
        {"detector_angles_with_base_peak_overlap",
         typed_value(value.detector_angles_with_base_peak_overlap)},
        {"frames_with_base_peak_overlap_prev_module",
         typed_value(value.frames_with_base_peak_overlap_prev_module)},
        {"detector_angles_with_base_peak_overlap_prev_module",
         typed_value(
             value.detector_angles_with_base_peak_overlap_prev_module)}};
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
            json::array(); // array to hold descriptions of binary message parts
    }

    // do i need to check infinity or NaN for floating point values?
    template <typename T,
              std::enable_if_t<std::is_arithmetic_v<T>, bool> = true>
    void add_field(const std::string &name, const T &value) {
        json_object["fields"].push_back(
            {{"name", name}, {"type", typeid(T).name()}, {"value", value}});
    }

    template <typename T, ssize_t Ndim>
    void add_field(const std::string &name, const NDView<T, Ndim> value) {
        json_object["fields"].push_back(
            {{"name", name}, {"type", "NDArray"}, {"value", to_json(value)}});
    }

    template <typename Struct,
              std::enable_if_t<std::is_class_v<Struct>, bool> = true>
    void add_field(const std::string &name, const Struct &value) {
        // TODO: check if Struct has a to_json() method and handle accordingly -
        // evaluated at compile time anyway?
        json_object["fields"].push_back({{"name", name},
                                         {"type", typeid(Struct).name()},
                                         {"value", to_json(value)}});
    }
};

} // namespace angcal