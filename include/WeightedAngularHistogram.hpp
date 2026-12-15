#pragma once
#include "HistogramMetaData.hpp"
#include "MythenDetector.hpp"
#include "PhotonCountCorrection.hpp"
#include "aare/NDArray.hpp"
#include "aare/NDView.hpp"
#include "logger.hpp"
#include <memory>

namespace angcal {

using namespace aare;

enum MythenParameters : uint8_t { BCPARAMETERS = 0, DGPARAMETERS = 1 };

// should not be used as a standalone class

/**
 * @brief class for computing weighted moments of photon counts redistributed to
 * a fixed angle width histogram used for conversion and error calculation
 * weighted_moments weighted photon counts of order 0-2 eg. order k:
 * sum of photon_count_i^k*weight_i counts for fixed angle width bin and the
 */
class WeightedAngularHistogram {
  public:
    /**
     * @brief constructor for WeightedAngularHistogram
     * @param det shared pointer to the MythenDetector
     * @param hist histogram metadata for fixed angle width histogram
     * @param bad_channels view of bad channels for the detector
     */
    WeightedAngularHistogram(std::shared_ptr<MythenDetector> det,
                             const HistogramMetaData &hist,
                             NDView<const bool, 1> bad_channels);

    /**
     * @brief accumulate a single frame of photon counts into the fixed angle
     * width histogram and update the weighted moments
     * @param photon_counts photon counts for a single frame
     * @param module_index index of the detector module
     * @param detector_angle angle of the detector
     * @param photon_correction correction function for photon counts
     * @param args additional arguments for the correction function
     * @tparam Func type of the correction function
     * @tparam Args types of the additional arguments
     * @tparam MP mythen detector model parameter type (default: DGPARAMETERS)
     */
    template <MythenParameters MP = MythenParameters::DGPARAMETERS,
              typename PhotonCountCorrection,
              typename = std::enable_if_t<std::is_base_of_v<
                  PhotonCountCorrectionBase<PhotonCountCorrection>,
                  PhotonCountCorrection>>> // (counts, global_strip) -> {value,
                                           // variance}
    void accumulate_frame(NDView<const uint32_t, 1> photon_counts,
                          const size_t module_index,
                          const double detector_angle,
                          const PhotonCountCorrection &photon_correction);

    WeightedAngularHistogram &operator+=(const WeightedAngularHistogram &other);

    /**
     * @brief resets the weighted moments and number of contributions to initial
     * state Sets all entries in m_weighted_moments to -1.0 and
     * m_num_contributions to -1.0
     */
    void reset();

    // NDArray<double, 2> mean_and_error() const; // (num_bins, 2)
    // double chi_similarity() const;

    NDView<const double, 2> weighted_moments() const {
        return m_weighted_moments.view();
    }

    NDView<const size_t, 1> num_contributions() const {
        return m_num_contributions.view();
    };

    /**
     * @brief computes the weighted average for each fixed angle bin
     * @return NDArray of size (num_bins) containing the weighted average
     * (-1.0 for bins without contributions)
     */
    NDArray<double, 1> weighted_average() const;

    /**
     * @brief computes the weighted average and error for each fixed angle bin
     * @return NDArray of size (num_bins, 2) containing the weighted average and
     * error
     * (-1.0 for bins without contributions)
     */
    NDArray<double, 2> weighted_average_and_error() const;

    /**
     * @brief computes the weighted average for a specific fixed angle bin
     * @param bin_index index of the fixed angle bin
     * @return weighted average for the bin (-1.0 if no contributions)
     */
    inline double weighted_average(const size_t bin_index) const {

        if (m_weighted_moments(bin_index, 1) > -1.0 &&
            m_num_contributions(bin_index) > 0) {
            return m_weighted_moments(bin_index, 0) <
                           std::numeric_limits<double>::epsilon()
                       ? 0.0
                       : m_weighted_moments(bin_index, 1) /
                             m_weighted_moments(bin_index, 0); // weighted mean
        }
        return -1.0;
    }

    /**
     * @brief computes the squared error for a specific fixed angle bin
     * @param bin_index index of the fixed angle bin
     * @return squared error for the bin (0.0 if no contributions)
     */
    inline double error(const size_t bin_index) const {
        // TODO: error calculation for now just zero
        double inverse_weights = m_weighted_moments(bin_index, 0) <
                                         std::numeric_limits<double>::epsilon()
                                     ? 0.0
                                     : 1. / m_weighted_moments(bin_index, 0);

        double goodness_of_fit =
            m_num_contributions(bin_index) == 1
                ? 0.0
                : (m_weighted_moments(bin_index, 2) -
                   m_weighted_moments(bin_index, 1) *
                       m_weighted_moments(bin_index, 1) * inverse_weights) /
                      (m_num_contributions(bin_index) -
                       1); // calculates chi value for optimal

        return goodness_of_fit * inverse_weights; // scale by variance
    }

  private:
    /**
     * @brief redistributes photon counts around designated region to
     * fixed angle width bins
     * @param left_strip_boundary_angle left boundary of strip [degrees]
     * @param right_strip_boundary_angle right boundary of strip [degrees]
     * @param corrected_photon_count corrected photon count for the strip
     * @param inverse_corrected_photon_count_variance inverse of the variance
     * associated with the corrected photon count
     */
    void redistribute(double left_strip_boundary_angle,
                      double right_strip_boundary_angle,
                      double corrected_photon_count,
                      double inverse_corrected_photon_count_variance);

    /// @brief detector specifications for mythen detector
    std::shared_ptr<MythenDetector> m_mythen_det;

    /// @brief histogram metadata for fixed angle width histogram
    HistogramMetaData m_hist;

    /// @brief sum of weighted moments for each fixed angle bin
    /// (sum(statistical_weight), sum(photon_count * statistical_weight),
    /// sum(photon_count^2 * statistical_weight))
    NDArray<double, 2> m_weighted_moments; // (num_bins, 3)

    /// @brief number of sample (frame) contributions to each bin
    NDArray<size_t, 1> m_num_contributions;

    /// @brief bad channels for the detector
    /// (1 if the channel is bad, 0 otherwise)
    /// Note: this is a non owning view
    NDView<const bool, 1> m_bad_channels;
};

template <MythenParameters MP, typename PhotonCountCorrection, typename>
void WeightedAngularHistogram::accumulate_frame(
    NDView<const uint32_t, 1> photon_counts, const size_t module_index,
    const double detector_angle,
    const PhotonCountCorrection &photon_correction) {

    const auto [min_angle, max_angle] = m_hist.angular_range;

    double left_strip_boundary_angle;
    double right_strip_boundary_angle;

    // iterate over all strips of module
    for (ssize_t strip_index = 0;
         strip_index < MythenDetector::strips_per_module(); ++strip_index) {

        size_t global_strip_index =
            module_index * MythenDetector::strips_per_module() + strip_index;

        if (m_bad_channels(global_strip_index)) {
            continue; // skip bad channels
        }

        if constexpr (MP == MythenParameters::DGPARAMETERS) {

            left_strip_boundary_angle =
                m_mythen_det->diffraction_angle_from_DG_parameters(
                    module_index, detector_angle, strip_index,
                    0.0); // left strip boundary in angles [degrees]

            right_strip_boundary_angle =
                m_mythen_det->diffraction_angle_from_DG_parameters(
                    module_index, detector_angle, strip_index,
                    +1.0); // right strip boundary in angles [degrees]
        } else if constexpr (MP == MythenParameters::BCPARAMETERS) {
            left_strip_boundary_angle =
                m_mythen_det->diffraction_angle_from_BC_parameters(
                    module_index, detector_angle, strip_index,
                    0.0); // left strip boundary in angles [degrees]

            right_strip_boundary_angle =
                m_mythen_det->diffraction_angle_from_BC_parameters(
                    module_index, detector_angle, strip_index,
                    +1.0); // right strip boundary in angles [degrees]
        }

        // skip strip if not in ROI
        if (left_strip_boundary_angle > max_angle ||
            right_strip_boundary_angle < min_angle) {
            LOG(TLogLevel::logDEBUG1) << fmt::format(
                "strip {} of module {} covers an angle of [{}, {}] and is "
                "outside "
                "of the given angular range of [{}, "
                "{}] and will be skipped",
                strip_index, module_index, left_strip_boundary_angle,
                right_strip_boundary_angle, min_angle, max_angle);
            continue;
        }

        // get photon counts corrected by the provided photon_correction
        // function and propagate error
        auto [corrected_photon_counts, corrected_photon_counts_variance] =
            photon_correction(photon_counts(global_strip_index),
                              global_strip_index);

        double inverse_corrected_photon_counts_variance =
            corrected_photon_counts_variance <
                    std::numeric_limits<double>::epsilon()
                ? 0.0
                : 1.0 / corrected_photon_counts_variance;

        redistribute(left_strip_boundary_angle, right_strip_boundary_angle,
                     corrected_photon_counts,
                     inverse_corrected_photon_counts_variance);
    }
}

} // namespace angcal
