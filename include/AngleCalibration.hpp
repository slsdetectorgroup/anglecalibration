#pragma once
#include <algorithm>
#include <cmath>
#include <cstdint>

#include <chrono>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <memory>
#include <optional>
#include <sstream>
#include <string>
#include <thread>
#include <vector>

#include "CalibrationPublisher.hpp"
#include "CalibrationStep.hpp"

#include "FlatField.hpp"
#include "MythenDetector.hpp"
#include "MythenFileReader.hpp"
#include "Parameters.hpp"
#include "WeightedMoments.hpp"
#include "aare/NDArray.hpp"

// #include "helpers/LogFiles.hpp"
#include "helpers/custom_errors.hpp"

using namespace aare;

namespace angcal {

class AngleCalibration {

  public:
    /**
     * @brief Constructor for AngleCalibration class
     * @param mythen_detector_ ptr to MythenDetector storing all mythen specific
     parameters and methods to calculate diffraction angles
     * @param flat_field_ ptr to FlatField class storing inverse normalized flat
     field
     */
    AngleCalibration(std::shared_ptr<MythenDetector> mythen_detector_,
                     std::shared_ptr<FlatField> flat_field_);

    /** @brief set the histogram bin width [degrees]
     * default '0.0036°'
     */
    void set_histogram_bin_width(double bin_width = 0.0036);

    /**
     * @brief get histogram bin width [degrees]
     */
    double get_histogram_bin_width() const;

    /** @brief number of bins of fixed angle width bin histogram */
    ssize_t num_fixed_angle_width_bins() const;

    /** @brief number of bins covered by base peak region of interest
     * default '101' bins
     */
    ssize_t get_base_peak_ROI_num_bins() const;

    /** @brief set base peak region of interest
     * @param base_peak_roi_ width of base peak ROI [degrees] e.g. [base_peak -
     * base_peak_ROI, base_peak + base_peak_ROI] given in angles defaults to
     * '0.05°'
     * */
    void set_base_peak_ROI_width(const double base_peak_roi_ = 0.05);

    /** @brief half odf the width of base peak region of interest
     * @return width of base peak ROI [degrees] e.g. [base_peak - base_peak_ROI,
     * base_peak + base_peak_ROI] given in angles [degrees]
     * */
    double get_base_peak_ROI_width() const;

    /// @brief get base peak angle
    /// @return angle of base peak [degrees]
    double get_base_peak_angle() const;

    /// @brief set base peak angle
    /// @param base_peak_angle_ angle of base peak [degrees]
    void set_base_peak_angle(const double base_peak_angle_);

    /// @brief get detector geometry used for angular conversion
    /// @return shared pointer to MythenDetector
    const std::shared_ptr<MythenDetector> get_mythen_detector() const {
        return m_mythen_detector;
    }

    NDView<bool, 1> get_bad_channels();

    /**
     * @brief set bad channels
     * @param bad_channels_ boolean NDView of size of total number of
     * strips/channels in detector, stores 'TRUE' if strip is a bad channel
     * otherwise 'FALSE'
     */
    void set_bad_channels(const NDView<bool, 1> bad_channels_);

    /**
     * @brief get the current DG parameters
     */
    const DGParameters &get_DGparameters() const;

    /**
     * @brief get the current BC parameters
     */
    const BCParameters &get_BCparameters() const;

    /**
     * @brief calibrates the BC (best computing) parameters for all modules
     * @param frames 2D NDView of frames (rows: acquisitions, cols: channels) -
     * need to be sorted by detector angle
     * @param detector_angles 1D NDView of monitor positions for acquisitions
     * @param base_peak_angle angle of the selcted base peak [degrees]
     * @param publisher optional publisher streaming the calibration process
     * to an observer (detector specifications and histogram meta data at the
     * start, the state of every optimization step afterwards). nullptr
     * disables streaming.
     */
    void calibrate(const NDView<uint32_t, 2> frames,
                   const NDView<double, 1> detector_angles,
                   const double base_peak_angle,
                   CalibrationPublisher *publisher = nullptr);

    /**
     * @brief calibrates the BC (best computing) parameters for one module
     * @param frames 2D NDView of frames (rows: acquisitions, cols: channels) -
     * need to be sorted by detector angle
     * @param detector_angles 1D NDView of monitor positions for the
     * acquisitions
     * @param base_peak_angle_ angle of the selected base peak given in degrees
     * @param module_index index of module to be calibrated
     * @param publisher optional publisher streaming the calibration process
     * to an observer. nullptr disables streaming.
     */
    void calibrate(const NDView<uint32_t, 2> frames,
                   const NDView<double, 1> detector_angles,
                   const double base_peak_angle_, const size_t module_index,
                   CalibrationPublisher *publisher = nullptr);

    /** @brief check if base peak ROI is contained within module region
     * @param module_index index of module
     * @param detector_angle: detector position (offset of first strip from
     * default detector position) [degrees]
     * @return true if [base_peak - base_peak_ROI, base_peak + base_peak_ROI]
     * is fully contained within the module region
     */
    bool base_peak_is_in_module(const size_t module_index,
                                const double detector_angle) const;

    /**
     * @brief check if a module only has bad channels
     */
    bool module_is_disconnected(const size_t module_index) const;

    /**
     * @brief sets the angular range for the diffraction pattern e.g.
     * diffraction pattern calculated for [min_angle, max_angle]
     * @param min_angle minimum angle [degrees]
     * @param max_angle maximum angle [degrees]
     */
    void set_angular_range(const double min_angle, const double max_angle);

    /**
     * @brief gets the angular range for the diffraction pattern e.g.
     * diffraction pattern calculated for [min_angle, max_angle]
     * @return pair of (min_angle, max_angle) [degrees]
     */
    std::pair<double, double> get_angular_range() const;

  private:
    /**
     * @brief calculates the frames for which the base peak ROI is covered by
     * the respective module region
     * @param frames 2D NDView of frames (rows: acquisitions, cols: channels) -
     * need to be sorted by detector angle
     * @param detector_angles 1D NDView of monitor positions for acquisition
     * @param module_index index of module
     */
    std::tuple<NDView<uint32_t, 2>, NDView<double, 1>>
    get_frames_with_base_peak_overlap(const NDView<uint32_t, 2> frames,
                                      const NDView<double, 1> detector_angles,
                                      const size_t module_index) const;

    /**
     * @brief redistributes photon counts to fixed angle width bins around base
     * peak for all acquisitions in passed frames and calculates the similarity
     * between the found base peaks regions
     * @param module_index index of module
     * @param frames_with_base_peak_overlap vector of frames from acquisitions
     * for which the base peak ROI is covered by the respective module region
     * @param detector_angles_with_base_peak_overlap 1D NDView of monitor
     * positions for acquisitions
     * @return similarity of peaks
     */
    double calculate_similarity_of_peaks_between_acquisitions(
        const size_t module_index,
        const NDView<uint32_t, 2> frames_with_base_peak_overlap,
        const NDView<double, 1> detector_angles_with_base_peak_overlap);

    /**
     * @brief redistributes photon counts to fixed angle width bins around base
     * peak for all acquisitions in passed frames and calculates the similarity
     * between the found base peaks regions of two modules
     * @param module_index index of module
     * @param frames_with_base_peak_overlap_module vector of frames from
     * acquisitions for which the base peak ROI is covered by the respective
     * module region
     * @param detector_angles_with_base_peak_overlap_module 1D NDView of monitor
     * positions for acquisitions for the module
     * @param frames_with_base_peak_overlap_prev_module vector of frames from
     * acquisitions for which the base peak ROI is covered by the respective
     * previous module region
     * @param detector_angles_with_base_peak_overlap_prev_module 1D NDView of
     * monitor positions for acquisitions for the previous module
     * @return similarity of peaks
     */
    double calculate_similarity_of_peaks_between_modules(
        const size_t module_index,
        const NDView<uint32_t, 2> frames_with_base_peak_overlap_module,
        const NDView<double, 1> detector_angles_with_base_peak_overlap_module,
        const NDView<uint32_t, 2> frames_with_base_peak_overlap_prev_module,
        const NDView<double, 1>
            detector_angles_with_base_peak_overlap_prev_module);

    /**
     * @brief calibrates distance to module center and angle of module center
     * and normal (L and delta) for a specific module
     * @param module_index index of module to be calibrated
     * @param frames_width_base_peak_overlap frames with base peak overlap for
     * the module
     * @param detector_angles 1D NDView of monitor positions for acquisitions
     * @param publisher optional publisher streaming the calibration steps
     */
    void calibrate_coupled_parameters(
        const size_t module_index,
        const NDView<uint32_t, 2> frames_width_base_peak_overlap,
        const NDView<double, 1> detector_angles,
        CalibrationPublisher *publisher = nullptr);

    /**
     * @brief calibrates the angle between center of module and beam (phi) for a
     * specific module
     * @param module_index index of module to be calibrated
     * @param frames_with_base_peak_overlap frames with base peak overlap module
     * to be calibrated
     * @param detector_angles_with_base_peak_overlap 1D NDView of monitor
     * positions for acquisitions
     * @param frames_with_base_peak_overlap_prev_module frames with base peak
     * overlap prev module
     * @param detector_angles_with_base_peak_overlap_prev_module 1D NDView of
     * monitor positions for acquisitions for the previous module
     * @param publisher optional publisher streaming the calibration steps
     */
    void calibrate_offset(
        const size_t module_index,
        const NDView<uint32_t, 2> frames_with_base_peak_overlap,
        const NDView<double, 1> detector_angles_with_base_peak_overlap,
        const NDView<uint32_t, 2> frames_with_base_peak_overlap_prev_module,
        const NDView<double, 1>
            detector_angles_with_base_peak_overlap_prev_module,
        CalibrationPublisher *publisher = nullptr);

    /**
     * @brief calculates the average angle of the base peak center over several
     * acquisitions for a given module index
     * @param module_index index of module to calculate base peak center for
     * @param frames_with_base_peak_overlap frames with base peak overlap for
     * the given module index
     * @param detector_angles_with_base_peak_overlap 1D NDView of monitor
     * positions for acquisitions
     * @return average angle of base peak center [degrees]
     */
    double center_base_peak(
        const size_t module_index,
        const NDView<uint32_t, 2> frames_with_base_peak_overlap,
        const NDView<double, 1> detector_angles_with_base_peak_overlap);

    /**
     * @brief compares multiple base peak ROIS from different acquisitions and
     * calculate error based on goodness_of_fit and weighted
     * average
     * @param weighted_sums weighted photon counts of order 0-2 eg. order k: sum
     * of photon_count_i^k*weight_i
     * @param num_contributing_photons number of photons contributing to the
     * fixed angle width bin
     * @return similarity criterion
     */
    double chi_similarity_criterion(
        NDView<const double, 2> weighted_sums,
        NDView<const size_t, 1> num_contributing_photons) const;

    /**
     * @brief optimizes module center distance L and angle center module
     * normal delta of BC parameters of given module based on chi similarity
     * criterion
     * @param module_index index of module to be calibrated
     * @param frames_with_base_peak_overlap vector of frames from
     * acquisitions for which the base peak ROI is covered by the respective
     * module region
     * @param detector_angles_with_base_peak_overlap 1D NDView of monitor
     * positions for acquisitions
     * @param delta_parameter1 parameter step for parameter module center
     * distance L (default '0.5')
     * @param delta_parameter2 parameter step for parameter angle between
     * center of module and module normal (delta) (default '1.0e-6')
     * @param publisher optional publisher streaming every optimization step
     * (nullptr disables streaming)
     */
    void optimize_coupled_parameters(
        const size_t module_index,
        const NDView<uint32_t, 2> frames_with_base_peak_overlap,
        const NDView<double, 1> detector_angles_with_base_peak_overlap,
        const double delta_parameter1 = 0.5,
        const double delta_parameter2 = 1.0e-6,
        CalibrationPublisher *publisher = nullptr);

    /**
     * @brief optimizes angle between center of module and beam (\f$\psi\f$)
     * of BC parameters of given module based on chi similarity criterion and
     * center of base peak
     * @param module_index index of module to be calibrated
     * @param frames_with_base_peak_overlap vector of frames with base peak
     * overlap for module
     * @param detector_angles_with_base_peak_overlap 1D NDView of monitor
     * positions for acquisitions for the module
     * @param frames_with_base_peak_overlap_prev_module vector of frames with
     * base peak overlap for previous module
     * @param detector_angles_with_base_peak_overlap_prev_module 1D NDView of
     * monitor positions for acquisitions for the previous module
     * @param delta_parameter parameter step for angle between center of module
     * and beam (default '0.005')
     * @param publisher optional publisher streaming every optimization step
     * (nullptr disables streaming)
     */
    void optimize_offset_parameter(
        const size_t module_index,
        const NDView<uint32_t, 2> frames_with_base_peak_overlap,
        const NDView<double, 1> detector_angles_with_base_peak_overlap,
        const NDView<uint32_t, 2> frames_with_base_peak_overlap_prev_module,
        const NDView<double, 1>
            detector_angles_with_base_peak_overlap_prev_module,
        double delta_parameter = 0.005,
        CalibrationPublisher *publisher = nullptr);

    /// @brief sends detector specifications and histogram meta data to the
    /// observer
    void publish_setup(CalibrationPublisher &publisher) const;

  private:
    /// @brief Array of size strips/channels in detector, stores 'TRUE' if strip
    /// is a bad channel otherwise 'FALSE'
    NDArray<bool, 1> bad_channels{};

    /**
     * detector geometry
     */
    std::shared_ptr<MythenDetector> m_mythen_detector{};

    std::shared_ptr<FlatField> flat_field{};

    /**
     * bin width of fixed angle bin histogram [degrees]
     */
    double histogram_bin_width = 0.0036;

    /**
     * half the width of region of interest of base peak e.g.
     * [base_peak_angle - base_peak_roi, base_peak_angle +
     * base_peak_roi] [degrees]
     */
    double base_peak_roi_width = 0.05;

    /**
     * center of base peak to use for calibration [degrees]
     */
    double base_peak_angle{};

    /// @brief  @brief minimum angle for angular conversion [degrees]
    double m_min_angle = -180.0;

    /// @brief  maximum angle for angular conversion [degrees]
    double m_max_angle = 180.0;
};

} // namespace angcal
