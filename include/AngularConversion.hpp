#pragma once

#include <cmath>

#include "MythenDetector.hpp"
#include "WeightedAngularHistogram.hpp"
#include "aare/NDArray.hpp"

namespace angcal {

using namespace aare;

/**
 * @brief convert frames of photon counts to a diffraction pattern
 * @param mythen_detector detector geometry and specifications
 * @param histogram_meta_data angular range and bin width of fixed angle width
 * histogram
 * @param photon_counts photon counts of each frame (num_frames, num_strips)
 * @param detector_angles detector angle of each frame [degrees]
 * @param incident_intensities incident intensity of each frame
 * @param exposure_time exposure time of the frames [s]
 * @param bad_channels bad channels of detector (num_strips,)
 * @param flatfield normalized flatfield (num_strips, 2)
 * @param scale_factor scale factor to scale everything to a reasonable scale
 * e.g. incident intensity of first acquisition (default: 1.0)
 * @note the photon counts are corrected for flatfield, rate and incident
 * intensity and solid angle, redistributed to fixed angle width bins and
 * averaged
 * @return returns resulting diffraction pattern given in the range
 * [min_angle, max_angle] (values of -1.0 denote bins with insufficient
 * coverage or which are denoted by a bad channel) (first dimension
 * corresponds to redistributed photon counts, second dimension corresponds
 * to std of redistributed photon counts)
 */
NDArray<double, 2> convert(MythenDetector &mythen_detector,
                           const HistogramMetaData &histogram_meta_data,
                           const NDView<uint32_t, 2> photon_counts,
                           const NDView<double, 1> detector_angles,
                           const NDView<uint64_t, 1> incident_intensities,
                           const double exposure_time,
                           const NDView<const bool, 1> bad_channels,
                           const NDView<const double, 2> flatfield,
                           const double scale_factor = 1.0);

/**
 * @brief convert a single frame of photon counts to a diffraction pattern
 * @see convert
 */
NDArray<double, 2> convert(MythenDetector &mythen_detector,
                           const HistogramMetaData &histogram_meta_data,
                           const NDView<uint32_t, 1> photon_counts,
                           const double detector_angle,
                           const uint64_t incident_intensity,
                           const double exposure_time,
                           const NDView<const bool, 1> bad_channels,
                           const NDView<const double, 2> flatfield,
                           const double scale_factor = 1.0);

} // namespace angcal
