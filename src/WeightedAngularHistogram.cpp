#include "WeightedAngularHistogram.hpp"
#include <algorithm>

namespace angcal {

using namespace aare;

WeightedAngularHistogram::WeightedAngularHistogram(
    std::shared_ptr<MythenDetector> mythen_det, const HistogramMetaData &hist,
    NDView<const bool, 1> bad_channels)
    : m_mythen_det(std::move(mythen_det)), m_hist(hist),
      m_bad_channels(bad_channels) {

    m_weighted_moments =
        NDArray<double, 2>({m_hist.num_fixed_angle_width_bins(), 3}, -1.0);

    m_num_contributions =
        NDArray<size_t, 1>({m_hist.num_fixed_angle_width_bins()}, 0);
}

void WeightedAngularHistogram::reset() {
    m_weighted_moments = -1.0;
    m_num_contributions = 0;
}

NDArray<double, 1> WeightedAngularHistogram::weighted_average() const {

    ssize_t new_num_bins = m_hist.num_fixed_angle_width_bins();

    NDArray<double, 1> fixed_angle_width_bins_photon_counts(
        std::array<ssize_t, 1>{new_num_bins},
        -1.0); // first dimension photon counts

    // divide by statistial weight
    for (ssize_t i = 0; i < m_weighted_moments.shape(0); ++i) {

        fixed_angle_width_bins_photon_counts(i) = weighted_average(i);
    }

    return fixed_angle_width_bins_photon_counts;
}

NDArray<double, 2>
WeightedAngularHistogram::weighted_average_and_error() const {
    ssize_t new_num_bins = m_hist.num_fixed_angle_width_bins();

    NDArray<double, 2> fixed_angle_width_bins_photon_counts(
        std::array<ssize_t, 2>{new_num_bins, 2},
        -1.0); // first dimension photon counts, second dimension error

    // divide by statistial weight
    for (ssize_t i = 0; i < m_weighted_moments.shape(0); ++i) {

        fixed_angle_width_bins_photon_counts(i, 0) = weighted_average(i);

        fixed_angle_width_bins_photon_counts(i, 1) =
            std::sqrt(error(i)); // scale by variance
    }

    return fixed_angle_width_bins_photon_counts;
}

void WeightedAngularHistogram::redistribute(
    double left_strip_boundary_angle, double right_strip_boundary_angle,
    double corrected_photon_count,
    double inverse_corrected_photon_count_variance) {

    double strip_width_angle =
        std::abs(right_strip_boundary_angle -
                 left_strip_boundary_angle); // strip width in angles

    // redistribute to fixed angle width bins
    double photon_counts_per_bin =
        corrected_photon_count * m_hist.bin_width / strip_width_angle;

    double inverse_photon_counts_variance_per_bin =
        inverse_corrected_photon_count_variance *
        std::pow(strip_width_angle / m_hist.bin_width,
                 2); // Var(aX) = a^2 Var(X)

    if (photon_counts_per_bin < std::numeric_limits<double>::epsilon() ||
        inverse_photon_counts_variance_per_bin <
            std::numeric_limits<double>::epsilon()) {

        // bad_channels(global_strip_index) =
        // true; // mark channel as bad if no
        return;
    }

    ssize_t left_bin_index_covered_by_strip = static_cast<ssize_t>((
        std::max(std::get<0>(m_hist.angular_range), left_strip_boundary_angle) /
        m_hist.bin_width));
    ssize_t right_bin_index_covered_by_strip =
        static_cast<ssize_t>((std::min(std::get<1>(m_hist.angular_range),
                                       right_strip_boundary_angle) /
                              m_hist.bin_width));

    size_t proper_bin_index =
        0; // the computed bin indices dont start at zero but are relative
           // to detector angle and strip index

    for (ssize_t bin_index = left_bin_index_covered_by_strip;
         bin_index <= right_bin_index_covered_by_strip; ++bin_index) {

        // some strips dont cover an entire bin or extend over multiple bins

        double bin_coverage = std::abs(
            std::min(right_strip_boundary_angle,
                     (bin_index + 1) * m_hist.bin_width) -
            std::max(left_strip_boundary_angle, (bin_index)*m_hist.bin_width));

        double bin_coverage_factor =
            bin_coverage / m_hist.bin_width; // how much of the strip
                                             // is covered by the bin
        // convert to bin index
        proper_bin_index =
            bin_index -
            static_cast<ssize_t>(std::get<0>(m_hist.angular_range) /
                                 m_hist.bin_width); // bin index starts at zero

        double statistical_weight =
            bin_coverage_factor * inverse_photon_counts_variance_per_bin;

        // set to zero if actually covered by beam
        if (m_weighted_moments(proper_bin_index, 0) == -1.0) {
            m_weighted_moments(proper_bin_index, 0) = 0.0;
            m_weighted_moments(proper_bin_index, 1) = 0.0;
            m_weighted_moments(proper_bin_index, 2) = 0.0;
        }

        m_weighted_moments(proper_bin_index, 0) += statistical_weight;
        m_weighted_moments(proper_bin_index, 1) +=
            statistical_weight * photon_counts_per_bin;
        m_weighted_moments(proper_bin_index, 2) +=
            statistical_weight * std::pow(photon_counts_per_bin, 2);

        m_num_contributions(proper_bin_index) +=
            statistical_weight > 0.0 ? 1.0 : 0.0; // count number of photons
                                                  // contributing to bin
    }
}

} // namespace angcal