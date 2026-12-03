#include "AngularConversion.hpp"
#include "PhotonCountCorrection.hpp"
#include "PhotonCountProcessing.hpp"
#include "WeightedMoments.hpp"
#include "logger.hpp"

#include <limits>
#include <stdexcept>

namespace angcal {

namespace {

void check_calibration_inputs(const MythenDetector &mythen_detector,
                              const NDView<const bool, 1> bad_channels,
                              const NDView<const double, 2> flatfield) {
    if (bad_channels.shape(0) != mythen_detector.num_strips()) {
        throw std::runtime_error(fmt::format(
            "bad_channels must have {} entries (one per strip), got {}",
            mythen_detector.num_strips(), bad_channels.shape(0)));
    }
    if (flatfield.shape(0) != mythen_detector.num_strips() ||
        flatfield.shape(1) != 2) {
        throw std::runtime_error(
            fmt::format("flatfield must have shape ({}, 2), got ({}, {})",
                        mythen_detector.num_strips(), flatfield.shape(0),
                        flatfield.shape(1)));
    }
}

} // namespace

NDArray<double, 2> convert(MythenDetector &mythen_detector,
                           const HistogramMetaData &histogram_meta_data,
                           const NDView<uint32_t, 2> photon_counts,
                           const NDView<double, 1> detector_angles,
                           const NDView<uint64_t, 1> incident_intensities,
                           const double exposure_time,
                           const NDView<const bool, 1> bad_channels,
                           const NDView<const double, 2> flatfield,
                           const double scale_factor) {

    if (photon_counts.shape(0) != detector_angles.shape(0) ||
        photon_counts.shape(0) != incident_intensities.shape(0)) {
        throw std::runtime_error(
            "Input arrays must have the same number of frames");
    }

    check_calibration_inputs(mythen_detector, bad_channels, flatfield);

    std::shared_ptr<MythenDetector> mythen_detector_ptr(
        &mythen_detector, [](MythenDetector *) {});

    WeightedMoments weighted_moments(mythen_detector_ptr, histogram_meta_data,
                                     bad_channels);

    ConversionPhotonCountCorrection photon_count_correction(mythen_detector_ptr,
                                                            flatfield);
    photon_count_correction.exposure_time = exposure_time;
    photon_count_correction.scale_factor = scale_factor;

    for (ssize_t frame_index = 0; frame_index < photon_counts.shape(0);
         ++frame_index) {

        auto frame_photon_counts = photon_counts.sub_view(frame_index);
        for (size_t module_index = 0;
             module_index < mythen_detector.num_modules(); ++module_index) {

            if (mythen_detector.disconnected_modules()(module_index)) {
                continue;
            }

            photon_count_correction.incident_intensity =
                incident_intensities(frame_index);

            weighted_moments.accumulate_frame(frame_photon_counts, module_index,
                                              detector_angles(frame_index),
                                              photon_count_correction);
        }
    }

    return computeErrorandMean(weighted_moments.weighted_moments(),
                               weighted_moments.num_contributions());
}

NDArray<double, 2>
convert(MythenDetector &mythen_detector,
        const HistogramMetaData &histogram_meta_data,
        const NDView<uint32_t, 1> photon_counts, const double detector_angle,
        const uint64_t incident_intensity, const double exposure_time,
        const NDView<const bool, 1> bad_channels,
        const NDView<const double, 2> flatfield, const double scale_factor) {

    check_calibration_inputs(mythen_detector, bad_channels, flatfield);

    std::shared_ptr<MythenDetector> mythen_detector_ptr(
        &mythen_detector, [](MythenDetector *) {});

    WeightedMoments weighted_moments(mythen_detector_ptr, histogram_meta_data,
                                     bad_channels);

    ConversionPhotonCountCorrection photon_count_correction(mythen_detector_ptr,
                                                            flatfield);
    photon_count_correction.exposure_time = exposure_time;
    photon_count_correction.scale_factor = scale_factor;
    photon_count_correction.incident_intensity = incident_intensity;

    for (size_t module_index = 0; module_index < mythen_detector.num_modules();
         ++module_index) {

        if (mythen_detector.disconnected_modules()(module_index)) {
            continue;
        }

        weighted_moments.accumulate_frame(photon_counts, module_index,
                                          detector_angle,
                                          photon_count_correction);
    }

    return computeErrorandMean(weighted_moments.weighted_moments(),
                               weighted_moments.num_contributions());
}

NDArray<double, 2>
computeErrorandMean(const NDView<const double, 2> weighted_moments,
                    const NDView<const size_t, 1> num_contributing_photons) {

    const ssize_t new_num_bins = weighted_moments.shape(0);

    NDArray<double, 2> fixed_angle_width_bins_photon_counts(
        std::array<ssize_t, 2>{new_num_bins, 2},
        -1.0); // first dimension photon counts, second dimension error

    // divide by statistial weight
    for (ssize_t i = 0; i < weighted_moments.shape(0); ++i) {

        if (weighted_moments(i, 1) > -1.0 && num_contributing_photons(i) > 0) {
            fixed_angle_width_bins_photon_counts(i, 0) =
                weighted_moments(i, 0) < std::numeric_limits<double>::epsilon()
                    ? 0.0
                    : weighted_moments(i, 1) /
                          weighted_moments(i, 0); // weighted mean

            double inverse_weights = 1. / weighted_moments(i, 0);

            double goodness_of_fit =
                num_contributing_photons(i) == 1
                    ? 0.0
                    : (weighted_moments(i, 2) - weighted_moments(i, 1) *
                                                    weighted_moments(i, 1) *
                                                    inverse_weights) /
                          (num_contributing_photons(i) -
                           1); // calculates chi value for optimal

            fixed_angle_width_bins_photon_counts(i, 1) = std::sqrt(
                goodness_of_fit * inverse_weights); // scale by variance
        }
    }

    return fixed_angle_width_bins_photon_counts;
}

} // namespace angcal
