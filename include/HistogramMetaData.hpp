#pragma once

#include <cmath>
#include <tuple>

namespace angcal {

/**
 * @brief describes the fixed angle width histogram the photon counts are
 * redistributed to
 */
struct HistogramMetaData {

    HistogramMetaData(std::tuple<double, double> angular_range_ = {-180.0,
                                                                   180.0},
                      double bin_width_ = 0.0036)
        : angular_range{angular_range_}, bin_width{bin_width_} {};

    /// @brief (min_angle, max_angle) angular range for conversion [degrees]
    std::tuple<double, double> angular_range{-180.0, 180.0};

    /// @brief bin width of fixed angle width histogram [degrees]
    double bin_width{0.0036};

    /// @brief number of bins in fixed angle width histogram
    ssize_t num_fixed_angle_width_bins() const {
        return static_cast<ssize_t>(
            std::ceil(std::get<1>(angular_range) / bin_width) -
            std::floor(std::get<0>(angular_range) /
                       bin_width)); // TODO: in num_bins_in_base_peak its + 1
    }
};
} // namespace angcal