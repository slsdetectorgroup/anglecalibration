#pragma once

#include "MythenDetector.hpp"
#include "PhotonCountProcessing.hpp"
#include "aare/NDView.hpp"

#include <cstdint>
#include <limits>
#include <memory>
#include <utility>

namespace angcal {

using namespace aare;

/**
 * @brief base callable for correcting the photon counts of a single strip
 * before they are redistributed to the fixed angle width histogram (see
 * WeightedAngularHistogram::accumulate_frame)
 * derived structs implement the actual correction
 * chain in operator()
 * Note: non owning - mythen_detector and flatfield have to outlive the object
 */
template <typename Derived> struct PhotonCountCorrectionBase {

  public:
    /**
     * @brief corrects the photon counts of a single strip
     * @param photon_count measured photon counts of strip
     * @param global_strip_index global strip index of detector
     * @return pair {corrected photon counts, propagated variance}
     */
    std::pair<double, double>
    operator()(const uint32_t photon_count,
               const size_t global_strip_index) const {
        return static_cast<Derived &>(*this)(photon_count, global_strip_index);
    };

  protected:
    /**
     * @param mythen_detector_ detector geometry and specifications
     * @param flatfield_ normalized flatfield (num_strips, 2) first column
     * flatfield value, second column its standard deviation
     */
    PhotonCountCorrectionBase(
        const std::shared_ptr<MythenDetector> &mythen_detector_,
        NDView<const double, 2> flatfield_)
        : mythen_detector(mythen_detector_), flatfield(flatfield_) {}

    ~PhotonCountCorrectionBase() = default;
    /// @brief detector geometry and specifications
    std::shared_ptr<MythenDetector> mythen_detector;

    /// @brief normalized flatfield (num_strips, 2)
    NDView<const double, 2> flatfield;
};

/**
 * @brief photon count correction used during angle calibration
 * (mighells statistics, transverse width, flatfield)
 */
struct CalibrationPhotonCountCorrection
    : PhotonCountCorrectionBase<CalibrationPhotonCountCorrection> {

    using PhotonCountCorrectionBase::PhotonCountCorrectionBase;

    CalibrationPhotonCountCorrection(
        const std::shared_ptr<MythenDetector> &mythen_detector_,
        NDView<const double, 2> flatfield_)
        : PhotonCountCorrectionBase<CalibrationPhotonCountCorrection>(
              mythen_detector_, flatfield_) {}

    std::pair<double, double>
    operator()(const uint32_t photon_count,
               const size_t global_strip_index) const {

        const double photon_counts =
            static_cast<double>(photon_count) + 1.0; // mighells statistics

        const size_t module_index =
            global_strip_index / MythenDetector::strips_per_module();
        const size_t strip_index =
            global_strip_index % MythenDetector::strips_per_module();

        const double transverse_width =
            mythen_detector->transverse_width(module_index, strip_index, true);

        auto [transverse_width_corrected_photon_counts,
              transverse_width_corrected_photon_counts_variance] =
            transverse_width_correction(photon_counts, photon_counts,
                                        transverse_width);

        // make sure to include bad channels of flatfield into bad channel list
        return flatfield_correction(
            transverse_width_corrected_photon_counts,
            transverse_width_corrected_photon_counts_variance,
            flatfield(global_strip_index, 0), flatfield(global_strip_index, 1));
    }
};

/**
 * @brief photon count correction used during angular conversion
 * (mighells statistics, rate, incident intensity, transverse width,
 * flatfield)
 * exposure_time and incident_intensity are acquisition dependent and have to
 * be set for every frame
 */
struct ConversionPhotonCountCorrection
    : PhotonCountCorrectionBase<ConversionPhotonCountCorrection> {

    /**
     * @param mythen_detector_ detector geometry and specifications
     * @param flatfield_ normalized flatfield (num_strips, 2)
     * @param scale_factor_ scale factor to scale incident intensity to a
     * reasonable scale e.g. incident intensity of first acquisition
     */
    ConversionPhotonCountCorrection(
        const std::shared_ptr<MythenDetector> &mythen_detector_,
        NDView<const double, 2> flatfield_, const double scale_factor_ = 1.0)
        : PhotonCountCorrectionBase<ConversionPhotonCountCorrection>(
              mythen_detector_, flatfield_),
          scale_factor(scale_factor_) {}

    std::pair<double, double>
    operator()(const uint32_t photon_count,
               const size_t global_strip_index) const {

        if (photon_count == 0) {
            return {0.0, 0.0}; // sanity check
        }

        const double photon_counts =
            static_cast<double>(photon_count) + 1.0; // mighells statistics

        auto [rate_corrected_photon_counts,
              rate_corrected_photon_counts_variance] =
            rate_correction(photon_counts, photon_counts, exposure_time,
                            mythen_detector->dead_time());

        auto [incident_intensity_corrected_photon_counts,
              incident_intensity_corrected_photon_counts_variance] =
            incident_intensity_correction(rate_corrected_photon_counts,
                                          rate_corrected_photon_counts_variance,
                                          incident_intensity, scale_factor);

        const size_t module_index =
            global_strip_index / MythenDetector::strips_per_module();
        const size_t strip_index =
            global_strip_index % MythenDetector::strips_per_module();

        const double transverse_width =
            mythen_detector->transverse_width(module_index, strip_index, false);

        auto [transverse_width_corrected_photon_counts,
              transverse_width_corrected_photon_counts_variance] =
            transverse_width_correction(
                incident_intensity_corrected_photon_counts,
                incident_intensity_corrected_photon_counts_variance,
                transverse_width);

        auto [flatfield_normalized_photon_counts,
              flatfield_normalized_photon_counts_variance] =
            flatfield_correction(
                transverse_width_corrected_photon_counts,
                transverse_width_corrected_photon_counts_variance,
                flatfield(global_strip_index, 0),
                flatfield(global_strip_index,
                          1)); // make sure to include bad chanenls of
                               // flatfield into bad channel list

        return std::pair<double, double>{
            flatfield_normalized_photon_counts,
            flatfield_normalized_photon_counts_variance};
    }

    /// @brief scale factor for incident intensity correction
    double scale_factor{1.0};

    /// @brief exposure time of current acquisition [s]
    double exposure_time{};

    /// @brief incident intensity of current acquisition
    uint64_t incident_intensity{};
};

} // namespace angcal
