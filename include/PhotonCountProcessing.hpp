#pragma once
#include "aare/NDView.hpp"
#include "helpers/ErrorPropagation.hpp"

#include <cmath>

namespace angcal {

using namespace aare;

/**
 * @brief calculate the rate corrected photon counts taking into account the
 * dead time
 * @param photon_count photon counts
 * @param photon_count_error error of photon counts (generally variance
 * error is used)
 * @param exposure_time exposure time of acquisition [s]
 * @param dead_time dead time of the detector [s]
 * @return pair {corrected photon counts, propagated_error}
 */
inline std::pair<double, double>
rate_correction(const double photon_count, const double photon_count_error,
                const double exposure_time, const double dead_time) {

    if (exposure_time == 0) {
        throw std::runtime_error(LOCATION +
                                 "Exposure time is zero - cannot perform rate "
                                 "correction!");
    }

    const double maximum_count_rate =
        std::exp(-1); // theoretical maximum count rate for
                      // dead_time*measured_photon_counts_per_second

    double photon_counts_per_second = photon_count / exposure_time;

    photon_counts_per_second = std::min(
        maximum_count_rate,
        photon_counts_per_second *
            dead_time); // multiply with dead time - for numerical algorithm

    double error_photon_counts_per_second =
        photon_count_error * std::pow(dead_time / exposure_time, 2);

    // -actual_count_rate*dead_time = W -> -dead_time*measured_count_rate =
    // We^{W} -> W: Lambert W function

    // numerical calculation of inverse of Lambart W - function
    // actually calculate dead_time*count_rate =
    // dead_time*actual_count_rate*exp(-dead_time*actual_count_rate)
    double W_prev_iter = photon_counts_per_second; // initial guess
    double W_next_iter{};
    double propagated_error = error_photon_counts_per_second;
    bool method_converged = false;
    while (!method_converged) {
        W_next_iter = photon_counts_per_second * std::exp(W_prev_iter);
        method_converged = std::abs(1 - W_next_iter / W_prev_iter) <
                           10 * std::numeric_limits<double>::epsilon();
        W_prev_iter = W_next_iter;
        propagated_error =
            error_propagation(std::exp(W_prev_iter),
                              photon_counts_per_second * std::exp(W_prev_iter),
                              error_photon_counts_per_second, propagated_error);
    }

    double actual_count_rate = W_prev_iter; // actual count rate * dead_time

    double rate_correction_factor =
        actual_count_rate / photon_counts_per_second;

    double rate_corrected_photon_counts = photon_count * rate_correction_factor;

    // double rate_corrected_photon_counts_error =
    // error_propagation(rate_correction_factor, photon_count,
    // photon_count_error, error_rate_correction_factor);

    double rate_corrected_photon_counts_error =
        photon_count_error *
        std::pow(rate_correction_factor, 2); // TODO: In Antonios code like this

    return std::pair<double, double>{rate_corrected_photon_counts,
                                     rate_corrected_photon_counts_error};
}

/** @brief calculate the incident intensity corrected photon counts
 * @param photon_counts photon counts
 * @param photon_count_error error of photon counts (generally variance
 * error is used)
 * @param incident_intensity incident intensity
 * @param scale_factor scale factor to scale everything to a reasonable scale
 * @return pair {corrected photon counts, propagated_error}
 */
inline std::pair<double, double> incident_intensity_correction(
    const double photon_counts, const double photon_count_error,
    const uint64_t incident_intensity, const double scale_factor) {

    if (incident_intensity == 0) {
        throw std::runtime_error(LOCATION +
                                 "Incident intensity is zero - cannot perform "
                                 "incident intensity correction");
    }

    double I0_correction_factor = scale_factor / incident_intensity;

    double I0_corrected_photon_counts = photon_counts * I0_correction_factor;
    double I0_corrected_photon_counts_error =
        photon_count_error * std::pow(I0_correction_factor, 2);

    return std::pair<double, double>{I0_corrected_photon_counts,
                                     I0_corrected_photon_counts_error};
}

inline std::pair<double, double>
transverse_width_correction(const double photon_counts,
                            const double photon_counts_error,
                            const double transverse_width) {

    const double transverse_width_correction_factor = 1.0 / transverse_width;

    double transverse_width_normalized_photon_counts =
        photon_counts * transverse_width_correction_factor;
    double transverse_width_normalized_photon_counts_error =
        photon_counts_error * std::pow(transverse_width_correction_factor, 2);

    return std::pair(transverse_width_normalized_photon_counts,
                     transverse_width_normalized_photon_counts_error);
}

/**
 * @brief calculated the flatfield corrected photon counts and the error
 * @param photon_counts photon counts
 * @param photon_counts_error error of photon counts (generally variance
 * error is used)
 * @param flatfield_value flatfield value
 * @param flatfield_error error of flatfield value
 * @return pair {corrected photon counts, propagated_error}
 */
inline std::pair<double, double> flatfield_correction(
    const double photon_counts, const double photon_counts_error,
    const double flatfield_value, const double flatfield_error) {

    if (flatfield_value <=
        0.1) { // std::numeric_limits<double>::epsilon() in Antonios code 0.1

        return std::pair(0.0, 0.0);
    }

    // flatfield normalization
    const double flatfield_normalized_photon_counts =
        photon_counts / flatfield_value;

    const double normalized_flatfield_variance = std::pow(flatfield_error, 2);

    const double flatfield_normalized_photon_counts_error = error_propagation(
        1. / flatfield_value,
        -1.0 * photon_counts / std::pow(flatfield_value, 2),
        photon_counts_error,
        normalized_flatfield_variance); // Variance // TODO: change should be
                                        // squared per default always talk about
                                        // variance error

    return std::pair(flatfield_normalized_photon_counts,
                     flatfield_normalized_photon_counts_error);
}

} // namespace angcal
