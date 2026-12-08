#include "AngleCalibration.hpp"
#include "Optimization.hpp"
#include "helpers/ErrorPropagation.hpp"
// #include "helpers/LogFiles.hpp"
#include "PhotonCountProcessing.hpp"
#include "logger.hpp"

#include <csignal>
#include <cstdlib>
#include <filesystem>
#include <stdexcept>

namespace angcal {

AngleCalibration::AngleCalibration(
    std::shared_ptr<MythenDetector> mythen_detector_,
    std::shared_ptr<FlatField> flat_field_)
    : m_mythen_detector(mythen_detector_), flat_field(flat_field_) {

    bad_channels = NDArray<bool, 1>(std::array<ssize_t, 1>{static_cast<ssize_t>(
                                        m_mythen_detector->num_strips())},
                                    false);
}

void AngleCalibration::set_histogram_bin_width(double bin_width) {
    histogram_bin_width = bin_width;
}

double AngleCalibration::get_histogram_bin_width() const {
    return histogram_bin_width;
}

ssize_t AngleCalibration::get_base_peak_ROI_num_bins() const {

    return static_cast<ssize_t>((base_peak_angle + base_peak_roi_width) /
                                histogram_bin_width) -
           static_cast<ssize_t>((base_peak_angle - base_peak_roi_width) /
                                histogram_bin_width) +
           1;
}

void AngleCalibration::set_base_peak_ROI_width(
    const double base_peak_roi_width_) {
    base_peak_roi_width = base_peak_roi_width_;
}

double AngleCalibration::get_base_peak_ROI_width() const {
    return base_peak_roi_width;
}

double AngleCalibration::get_base_peak_angle() const { return base_peak_angle; }

void AngleCalibration::set_base_peak_angle(const double base_peak_angle_) {
    base_peak_angle = base_peak_angle_;
}

ssize_t AngleCalibration::num_fixed_angle_width_bins() const {
    ssize_t num_fixed_angle_width_bins =
        std::ceil(m_max_angle / histogram_bin_width) -
        std::floor(m_min_angle / histogram_bin_width);
    return num_fixed_angle_width_bins;
}

const DGParameters &AngleCalibration::get_DGparameters() const {
    m_mythen_detector->get_BCparameters().convert_to_DGParameters(
        m_mythen_detector->get_DGparameters());
    return m_mythen_detector->get_DGparameters();
}

const BCParameters &AngleCalibration::get_BCparameters() const {
    return m_mythen_detector->get_BCparameters();
}

void AngleCalibration::set_angular_range(const double min_angle,
                                         const double max_angle) {
    m_min_angle = min_angle;
    m_max_angle = max_angle;
}

std::pair<double, double> AngleCalibration::get_angular_range() const {
    return {m_min_angle, m_max_angle};
}

void AngleCalibration::publish_setup(CalibrationPublisher &publisher) const {
    publisher.send_setup(
        *m_mythen_detector,
        HistogramMetaData{{base_peak_angle - base_peak_roi_width,
                           base_peak_angle + base_peak_roi_width},
                          histogram_bin_width},
        base_peak_angle, bad_channels.view(),
        flat_field->get_normalized_flatfield_view());
}

bool AngleCalibration::module_is_disconnected(const size_t module_index) const {
    return m_mythen_detector->disconnected_modules()(module_index);
}

NDView<bool, 1> AngleCalibration::get_bad_channels() {
    return bad_channels.view();
}

void AngleCalibration::set_bad_channels(const NDView<bool, 1> bad_channels_) {
    bad_channels = bad_channels_;

    // update unconnected module
    for (size_t module_index = 0;
         module_index < m_mythen_detector->num_modules(); ++module_index) {
        if (std::all_of(
                bad_channels.begin() +
                    module_index * m_mythen_detector->strips_per_module(),
                bad_channels.begin() +
                    (module_index + 1) * m_mythen_detector->strips_per_module(),
                [](const auto &elem) { return elem; })) {
            m_mythen_detector->disconnected_modules()(module_index) = true;
        }
    }
}

double AngleCalibration::chi_similarity_criterion(
    NDView<const double, 2> weighted_sums,
    NDView<const size_t, 1> num_contributing_photons) const {

    double similarity_criterion = 0;

    for (ssize_t bin_index = 0; bin_index < weighted_sums.shape(0);
         ++bin_index) {

        double weighted_average =
            weighted_sums(bin_index, 0) < std::numeric_limits<double>::epsilon()
                ? 0.0
                : 1. / weighted_sums(bin_index, 0);

        double goodness_of_fit =
            num_contributing_photons(bin_index) == 1
                ? 0.0
                : (weighted_sums(bin_index, 2) -
                   weighted_sums(bin_index, 1) * weighted_sums(bin_index, 1) *
                       weighted_average) /
                      (num_contributing_photons(bin_index) -
                       1); // calculates chi value for optimal
                           // parameter a over all runs chi_bin

        similarity_criterion +=
            goodness_of_fit * weighted_average; // scale by variance
    }

    return similarity_criterion; // TODO: do we have to didvide by num bins? -
                                 // probably?
}

// TODO maybe inline this
bool AngleCalibration::base_peak_is_in_module(
    const size_t module_index, const double detector_angle) const {

    double left_module_boundary_angle =
        m_mythen_detector->diffraction_angle_from_BC_parameters(
            module_index, detector_angle, 0);
    double right_module_boundary_angle =
        m_mythen_detector->diffraction_angle_from_BC_parameters(
            module_index, detector_angle,
            MythenDetector::strips_per_module() - 1);

    LOG(TLogLevel::logDEBUG2) << fmt::format(
        "module_boundaries_in_angle for module {} [{}, {}]\n", module_index,
        left_module_boundary_angle, right_module_boundary_angle);

    // TODO check bounds with base_peak_hwid - TODO: I changed it such that it
    // needs to be fully in module - otherwise similarity criterion gets
    // distorted
    return (base_peak_angle + base_peak_roi_width <
                right_module_boundary_angle &&
            left_module_boundary_angle < base_peak_angle - base_peak_roi_width);
}

std::tuple<NDView<uint32_t, 2>, NDView<double, 1>>
AngleCalibration::get_frames_with_base_peak_overlap(
    const NDView<uint32_t, 2> frames, const NDView<double, 1> detector_angles,
    const size_t module_index) const {

    size_t first_frame_index_bp_overlap =
        frames.shape(0); // initialize to max value
    size_t last_frame_index_bp_overlap = 0;

    const double potential_change_in_diffraction_angle = base_peak_roi_width;

    for (size_t i = 0; i < static_cast<size_t>(detector_angles.size()); ++i) {
        double detector_angle = detector_angles[i];
        if (base_peak_is_in_module(module_index,
                                   detector_angle -
                                       potential_change_in_diffraction_angle) ||
            base_peak_is_in_module(module_index,
                                   detector_angle +
                                       potential_change_in_diffraction_angle) ||
            base_peak_is_in_module(module_index, detector_angle)) {

            first_frame_index_bp_overlap =
                std::min(first_frame_index_bp_overlap, i);
            last_frame_index_bp_overlap =
                std::max(last_frame_index_bp_overlap, i);
        }
    }

    auto frames_bp_overlap = frames.sub_view(first_frame_index_bp_overlap,
                                             last_frame_index_bp_overlap + 1);

    auto detector_angles_bp_overlap = detector_angles.sub_view(
        first_frame_index_bp_overlap, last_frame_index_bp_overlap + 1);

    return std::make_tuple(frames_bp_overlap, detector_angles_bp_overlap);
}

double AngleCalibration::center_base_peak(
    const size_t module_index,
    const NDView<uint32_t, 2> frames_with_base_peak_overlap,
    const NDView<double, 1> detector_angles_with_base_peak_overlap) {

    if (m_mythen_detector->disconnected_modules()(module_index)) {
        throw std::runtime_error(
            LOCATION + "Module is disconnected - cannot calculate center base "
                       "peak in module");
    }

    WeightedMoments weighted_moments(
        m_mythen_detector,
        HistogramMetaData{{base_peak_angle - base_peak_roi_width,
                           base_peak_angle + base_peak_roi_width},
                          histogram_bin_width},
        bad_channels.view());

    CalibrationPhotonCountCorrection photon_count_correction(
        m_mythen_detector, flat_field->get_normalized_flatfield_view());

    size_t num_runs = 0;

    double average_peak_center{};

    for (ssize_t frame_index = 0;
         frame_index < frames_with_base_peak_overlap.shape(0); ++frame_index) {

        double sum_intensities_in_ROI = 0.0;
        double weighted_sum = 0.0;

        // base peak angle is in module
        if (base_peak_is_in_module(
                module_index,
                detector_angles_with_base_peak_overlap[frame_index])) {

            weighted_moments.accumulate_frame<MythenParameters::BCPARAMETERS>(
                frames_with_base_peak_overlap.sub_view(frame_index),
                module_index,
                detector_angles_with_base_peak_overlap[frame_index],
                photon_count_correction);

            auto weighted_sums = weighted_moments.weighted_moments();

            for (ssize_t i = 0; i < weighted_sums.shape(0); ++i) {
                if (weighted_sums(i, 0) == -1.0) {
                    continue;
                } else {
                    double
                        photon_counts_redistributed_to_fixed_angle_width_bin =
                            weighted_sums(i, 0) <
                                    std::numeric_limits<double>::epsilon()
                                ? 0.0
                                : weighted_sums(i, 1) /
                                      weighted_sums(i, 0); // y_k
                    sum_intensities_in_ROI +=
                        photon_counts_redistributed_to_fixed_angle_width_bin;
                    weighted_sum +=
                        i *
                        photon_counts_redistributed_to_fixed_angle_width_bin;
                }
            }

            // centerof mass - peak center converted to angles
            average_peak_center +=
                weighted_sum / sum_intensities_in_ROI * histogram_bin_width -
                base_peak_roi_width + base_peak_angle;

            ++num_runs;
        }
    }
    if (num_runs == 0) {
        throw NoBasePeakOverLapError();
    }

    return average_peak_center / num_runs;
}

void AngleCalibration::optimize_offset_parameter(
    const size_t module_index, const NDView<uint32_t, 2> frames_bp_overlap,
    const NDView<double, 1> detector_angles_bp_overlap,
    const NDView<uint32_t, 2> frames_bp_overlap_prev_module,
    const NDView<double, 1> detector_angles_bp_overlap_prev_module,
    double delta_parameter, CalibrationPublisher *publisher) {

    CalibrationStep calib_step;
    calib_step.stage = CalibrationStage::OFFSET;
    calib_step.module_index = module_index;
    calib_step.frames_with_base_peak_overlap = frames_bp_overlap;
    calib_step.detector_angles_with_base_peak_overlap =
        detector_angles_bp_overlap;
    calib_step.frames_with_base_peak_overlap_prev_module =
        frames_bp_overlap_prev_module;
    calib_step.detector_angles_with_base_peak_overlap_prev_module =
        detector_angles_bp_overlap_prev_module;

    // old reference parameters: // parameters can only change +,-
    // base_peak_roi_width
    double old_reference_left_strip_boundary_angle =
        m_mythen_detector->diffraction_angle_from_BC_parameters(module_index,
                                                                0.0, 0.0, 0.0);

    LOG(TLogLevel::logDEBUG) << fmt::format(
        "initial parameter: {}",
        m_mythen_detector->get_BCparameters().angle_center_beam(module_index));

    auto objective_function = [this, &module_index, &frames_bp_overlap,
                               &frames_bp_overlap_prev_module,
                               &detector_angles_bp_overlap,
                               &detector_angles_bp_overlap_prev_module,
                               &old_reference_left_strip_boundary_angle](
                                  const double x) {
        const double prev_value =
            m_mythen_detector->get_BCparameters().angle_center_beam(
                module_index);
        m_mythen_detector->get_BCparameters().angle_center_beam(module_index) =
            x;
        double similarity_of_peaks{};

        double new_reference_left_strip_boundary_angle =
            m_mythen_detector->diffraction_angle_from_BC_parameters(
                module_index, 0.0, 0.0, 0.0);

        if (std::abs(new_reference_left_strip_boundary_angle -
                     old_reference_left_strip_boundary_angle) >
            base_peak_roi_width) {
            similarity_of_peaks = std::numeric_limits<double>::infinity();
        } else {

            try {
                similarity_of_peaks =
                    calculate_similarity_of_peaks_between_modules(
                        module_index, frames_bp_overlap,
                        detector_angles_bp_overlap,
                        frames_bp_overlap_prev_module,
                        detector_angles_bp_overlap_prev_module);
            } catch (const NoBasePeakOverLapError &e) {
                similarity_of_peaks = std::numeric_limits<
                    double>::infinity(); // if there is no overlap of base
                                         // peaks return infinity for
                                         // similarity of peaks
                                         // - this should lead to a shift
                                         // back into direction of overlap
                                         // in line search
            }
        }
        m_mythen_detector->get_BCparameters().angle_center_beam(module_index) =
            prev_value; // revert shift
        return similarity_of_peaks;
    };

    const double peak_center_reference_module =
        center_base_peak(module_index - 1, frames_bp_overlap_prev_module,
                         detector_angles_bp_overlap_prev_module);

    auto difference_peak_centers = [this, &module_index, &frames_bp_overlap,
                                    &detector_angles_bp_overlap,
                                    &detector_angles_bp_overlap_prev_module,
                                    &peak_center_reference_module](
                                       const double x) {
        const double prev_value =
            m_mythen_detector->get_BCparameters().angle_center_beam(
                module_index);
        m_mythen_detector->get_BCparameters().angle_center_beam(module_index) =
            x;

        double peak_center_current_module = center_base_peak(
            module_index, frames_bp_overlap, detector_angles_bp_overlap);

        m_mythen_detector->get_BCparameters().angle_center_beam(module_index) =
            prev_value; // revert shift

        return peak_center_current_module - peak_center_reference_module;
    };

    double previous_similarity_of_peaks =
        calculate_similarity_of_peaks_between_modules(
            module_index, frames_bp_overlap, detector_angles_bp_overlap,
            frames_bp_overlap_prev_module,
            detector_angles_bp_overlap_prev_module);

    LOG(TLogLevel::logDEBUG) << fmt::format("initial similarity of peaks: {}",
                                            previous_similarity_of_peaks);

    double next_similarity_of_peaks{};

    // define search direction
    double diff_peak_centers = difference_peak_centers(
        m_mythen_detector->get_BCparameters().angle_center_beam(module_index));

    if (publisher) {
        calib_step.iteration = 0;
        calib_step.chi_similarity = previous_similarity_of_peaks;
        calib_step.difference_peak_centers = diff_peak_centers;
        calib_step.bc_parameters = m_mythen_detector->get_BCparameters();
        publisher->send_step(calib_step);
    }

    double previous_difference_in_peaks = diff_peak_centers;

    double next_difference_in_peaks{};

    double relative_change_difference_in_peaks{};

    size_t iteration_index = 0;

    if (diff_peak_centers < 0.0) {
        // line search in positive direction
        LOG(TLogLevel::logDEBUG) << "moving peak to the right: ";

        next_difference_in_peaks = difference_peak_centers(
            m_mythen_detector->get_BCparameters().angle_center_beam(
                module_index) +
            delta_parameter);

        // reduce step size if overshoot reference peak
        while (next_difference_in_peaks > 0.0) {
            LOG(TLogLevel::logDEBUG) << fmt::format("reducing step size");

            delta_parameter *= 0.5; // reduce step size
            next_difference_in_peaks = difference_peak_centers(
                m_mythen_detector->get_BCparameters().angle_center_beam(
                    module_index) +
                delta_parameter);

            relative_change_difference_in_peaks =
                std::abs(std::abs(next_difference_in_peaks) -
                         std::abs(previous_difference_in_peaks)) /
                (std::abs(previous_difference_in_peaks) +
                 std::numeric_limits<double>::epsilon());
        }

        next_similarity_of_peaks = objective_function(
            m_mythen_detector->get_BCparameters().angle_center_beam(
                module_index) +
            delta_parameter);

        relative_change_difference_in_peaks =
            std::abs(next_difference_in_peaks - previous_difference_in_peaks) /
            (std::abs(previous_difference_in_peaks) +
             std::numeric_limits<double>::epsilon());

        while (next_similarity_of_peaks < previous_similarity_of_peaks ||
               ((std::abs(next_difference_in_peaks) <
                 std::abs(previous_difference_in_peaks)) &&
                (relative_change_difference_in_peaks > 1e-4) &&
                (std::abs(next_difference_in_peaks) > 1e-10))) {
            m_mythen_detector->get_BCparameters().angle_center_beam(
                module_index) += delta_parameter;

            LOG(TLogLevel::logDEBUG)
                << fmt::format("Iteration {} with peak similarity of {}, "
                               "difference in peak centers: {}",
                               iteration_index, next_similarity_of_peaks,
                               next_difference_in_peaks);

            ++iteration_index;

            if (publisher) {
                calib_step.iteration = iteration_index;
                calib_step.chi_similarity = next_similarity_of_peaks;
                calib_step.difference_peak_centers = next_difference_in_peaks;
                calib_step.bc_parameters =
                    m_mythen_detector->get_BCparameters();
                publisher->send_step(calib_step);
            }

            previous_similarity_of_peaks = next_similarity_of_peaks;
            previous_difference_in_peaks = next_difference_in_peaks;

            next_difference_in_peaks = difference_peak_centers(
                m_mythen_detector->get_BCparameters().angle_center_beam(
                    module_index) +
                delta_parameter);

            relative_change_difference_in_peaks =
                std::abs(next_difference_in_peaks -
                         previous_difference_in_peaks) /
                (std::abs(previous_difference_in_peaks) +
                 std::numeric_limits<double>::epsilon());

            // reduce step size if overshoot reference peak
            while (next_difference_in_peaks > 0.0) {
                LOG(TLogLevel::logDEBUG) << fmt::format("reducing step size");
                delta_parameter *= 0.5; // reduce step size
                next_difference_in_peaks = difference_peak_centers(
                    m_mythen_detector->get_BCparameters().angle_center_beam(
                        module_index) +
                    delta_parameter);
            }

            next_similarity_of_peaks = objective_function(
                m_mythen_detector->get_BCparameters().angle_center_beam(
                    module_index) +
                delta_parameter);

            LOG(TLogLevel::logDEBUG1) << fmt::format(
                "previous difference peak centers: {}, next differnce peak "
                "centers: {}",
                previous_difference_in_peaks, next_difference_in_peaks);

            LOG(TLogLevel::logDEBUG1) << fmt::format(
                "previous similarity: {}, next similarity: {}",
                previous_similarity_of_peaks, next_similarity_of_peaks);

            relative_change_difference_in_peaks =
                std::abs(std::abs(next_difference_in_peaks) -
                         std::abs(previous_difference_in_peaks)) /
                (std::abs(previous_difference_in_peaks) +
                 std::numeric_limits<double>::epsilon());
        }
    } else {
        // line search in negative direction
        LOG(TLogLevel::logDEBUG) << "moving peak to the left: ";

        next_difference_in_peaks = difference_peak_centers(
            m_mythen_detector->get_BCparameters().angle_center_beam(
                module_index) -
            delta_parameter);

        // reduce step size if overshoot reference peak
        while (next_difference_in_peaks < 0.0) {
            LOG(TLogLevel::logDEBUG) << fmt::format("reducing step size");
            delta_parameter *= 0.5; // reduce step size
            next_difference_in_peaks = difference_peak_centers(
                m_mythen_detector->get_BCparameters().angle_center_beam(
                    module_index) -
                delta_parameter);

            relative_change_difference_in_peaks =
                std::abs(std::abs(next_difference_in_peaks) -
                         std::abs(previous_difference_in_peaks)) /
                (std::abs(previous_difference_in_peaks) +
                 std::numeric_limits<double>::epsilon());
        }

        next_similarity_of_peaks = objective_function(
            m_mythen_detector->get_BCparameters().angle_center_beam(
                module_index) -
            delta_parameter);

        relative_change_difference_in_peaks =
            std::abs(next_difference_in_peaks - previous_difference_in_peaks) /
            (std::abs(previous_difference_in_peaks) +
             std::numeric_limits<double>::epsilon());
        // TODO: probably need convergence criterion
        while (next_similarity_of_peaks < previous_similarity_of_peaks ||
               (std::abs(next_difference_in_peaks) <
                    std::abs(previous_difference_in_peaks) &&
                relative_change_difference_in_peaks > 1e-4 &&
                (std::abs(next_difference_in_peaks) > 1e-10))) {
            m_mythen_detector->get_BCparameters().angle_center_beam(
                module_index) -= delta_parameter;

            LOG(TLogLevel::logDEBUG)
                << fmt::format("Iteration {} with peak similarity of {}, "
                               "difference in peak centers: {}",
                               iteration_index, next_similarity_of_peaks,
                               next_difference_in_peaks);

            ++iteration_index;

            if (publisher) {
                calib_step.iteration = iteration_index;
                calib_step.chi_similarity = next_similarity_of_peaks;
                calib_step.difference_peak_centers = next_difference_in_peaks;
                calib_step.bc_parameters =
                    m_mythen_detector->get_BCparameters();
                publisher->send_step(calib_step);
            }

            previous_similarity_of_peaks = next_similarity_of_peaks;
            previous_difference_in_peaks = next_difference_in_peaks;

            next_difference_in_peaks = difference_peak_centers(
                m_mythen_detector->get_BCparameters().angle_center_beam(
                    module_index) -
                delta_parameter);

            // reduce step size if overshoot reference peak
            while (next_difference_in_peaks < 0.0) {
                LOG(TLogLevel::logDEBUG) << fmt::format("reducing step size");
                delta_parameter *= 0.5; // reduce step size

                next_difference_in_peaks = difference_peak_centers(
                    m_mythen_detector->get_BCparameters().angle_center_beam(
                        module_index) -
                    delta_parameter);
            }

            next_similarity_of_peaks = objective_function(
                m_mythen_detector->get_BCparameters().angle_center_beam(
                    module_index) -
                delta_parameter);

            LOG(TLogLevel::logDEBUG1) << fmt::format(
                "previous difference peak centers: {}, next differnce peak "
                "centers: {}",
                previous_difference_in_peaks, next_difference_in_peaks);

            LOG(TLogLevel::logDEBUG1) << fmt::format(
                "previous similarity: {}, next similarity: {}",
                previous_similarity_of_peaks, next_similarity_of_peaks);

            relative_change_difference_in_peaks =
                std::abs(std::abs(next_difference_in_peaks) -
                         std::abs(previous_difference_in_peaks)) /
                (std::abs(previous_difference_in_peaks) +
                 std::numeric_limits<double>::epsilon());
        }
    }
}

// actually used to optimize BC parameters, first parameters used to
// optimize Lm second parameter used to optimize phi
void AngleCalibration::optimize_coupled_parameters(
    const size_t module_index,
    const NDView<uint32_t, 2> frames_with_base_peak_overlap,
    const NDView<double, 1> detector_angles_bp_overlap,
    const double delta_parameter1, const double delta_parameter2,
    CalibrationPublisher *publisher) {

    // setup calibration step for streaming
    CalibrationStep calib_step{};
    calib_step.stage = CalibrationStage::COUPLED_PARAMETERS;
    calib_step.module_index = module_index;
    calib_step.frames_with_base_peak_overlap = frames_with_base_peak_overlap;
    calib_step.detector_angles_with_base_peak_overlap =
        detector_angles_bp_overlap;

    constexpr size_t max_iterations = 20;
    bool convergence_criterion = false;
    size_t iteration_index = 0;

    LOG(TLogLevel::logDEBUG) << fmt::format(
        "starting optimization for module {} with initial "
        "parameters: center_sample_distance: {}, "
        "angle_center_module_normal: "
        "{}, angle_center_beam: {}",
        module_index,
        m_mythen_detector->get_BCparameters().module_center_sample_distances(
            module_index),
        m_mythen_detector->get_BCparameters().angle_center_module_normal(
            module_index),
        m_mythen_detector->get_BCparameters().angle_center_beam(module_index));

    // old reference parameters: // parameters can only change +,-
    // base_peak_roi_width
    double old_reference_left_strip_boundary_angle =
        m_mythen_detector->diffraction_angle_from_BC_parameters(module_index,
                                                                0.0, 0.0, 0.0);

    double next_similarity_of_peaks{};

    double previous_similarity_of_peaks =
        calculate_similarity_of_peaks_between_acquisitions(
            module_index, frames_with_base_peak_overlap,
            detector_angles_bp_overlap);

    LOG(logDEBUG) << fmt::format("initial similarity of peaks: {}",
                                 previous_similarity_of_peaks);

    auto objective_function1 = [this, &module_index,
                                &frames_with_base_peak_overlap,
                                &detector_angles_bp_overlap,
                                &old_reference_left_strip_boundary_angle](
                                   const std::array<double, 2> &parameters) {
        const double prev_parameter1 =
            m_mythen_detector->get_BCparameters()
                .module_center_sample_distances(module_index);
        const double prev_parameter2 =
            m_mythen_detector->get_BCparameters().angle_center_module_normal(
                module_index);

        m_mythen_detector->get_BCparameters().module_center_sample_distances(
            module_index) = parameters[0];
        m_mythen_detector->get_BCparameters().angle_center_module_normal(
            module_index) = parameters[1];

        double new_reference_left_strip_boundary_angle =
            m_mythen_detector->diffraction_angle_from_BC_parameters(
                module_index, 0.0, 0.0, 0.0);

        double similarity_of_peaks{};

        if (std::abs(new_reference_left_strip_boundary_angle -
                     old_reference_left_strip_boundary_angle) >
            base_peak_roi_width) {
            similarity_of_peaks = std::numeric_limits<double>::infinity();
        } else {
            try {
                similarity_of_peaks =
                    calculate_similarity_of_peaks_between_acquisitions(
                        module_index, frames_with_base_peak_overlap,
                        detector_angles_bp_overlap);
            } catch (const NoBasePeakOverLapError &e) {

                similarity_of_peaks = std::numeric_limits<
                    double>::infinity(); // if there is no overlap of
                                         // base peaks return infinity
                                         // for similarity of peaks
                                         // - this should lead to a
                                         // shift back into direction of
                                         // overlap in line search
            }
        }

        m_mythen_detector->get_BCparameters().module_center_sample_distances(
            module_index) = prev_parameter1; // revert shift
        m_mythen_detector->get_BCparameters().angle_center_module_normal(
            module_index) = prev_parameter2; // revert shift

        return similarity_of_peaks;
    };

    while (!convergence_criterion && (iteration_index < max_iterations)) {

        // optimize first two parameters together using newtons method
        auto [optimized_parameters, optimized_similarity,
              optimality_criterion] =
            newton_method(delta_parameter1, delta_parameter2,
                          {m_mythen_detector->get_BCparameters()
                               .module_center_sample_distances(module_index),
                           m_mythen_detector->get_BCparameters()
                               .angle_center_module_normal(module_index)},
                          previous_similarity_of_peaks, objective_function1);

        LOG(TLogLevel::logDEBUG)
            << fmt::format("Iteration {} with peak similarity of {}",
                           iteration_index, next_similarity_of_peaks);

        if (publisher) {
            calib_step.iteration = iteration_index;
            calib_step.chi_similarity = previous_similarity_of_peaks;
            calib_step.bc_parameters = m_mythen_detector->get_BCparameters();
            publisher->send_step(calib_step);
        }

        double relative_change =
            std::abs(previous_similarity_of_peaks - next_similarity_of_peaks) /
            previous_similarity_of_peaks;

        double relative_change_in_parameters = std::max(
            std::abs(optimized_parameters[0] -
                     m_mythen_detector->get_BCparameters()
                         .module_center_sample_distances(module_index)) /
                std::abs(m_mythen_detector->get_BCparameters()
                             .module_center_sample_distances(module_index)),
            std::abs(optimized_parameters[1] -
                     m_mythen_detector->get_BCparameters()
                         .angle_center_module_normal(module_index)) /
                std::abs(m_mythen_detector->get_BCparameters()
                             .angle_center_module_normal(module_index)));

        m_mythen_detector->get_BCparameters().module_center_sample_distances(
            module_index) = optimized_parameters[0];
        m_mythen_detector->get_BCparameters().angle_center_module_normal(
            module_index) = optimized_parameters[1];

        next_similarity_of_peaks = optimized_similarity;

        previous_similarity_of_peaks = next_similarity_of_peaks;

        convergence_criterion = (relative_change < 1.0e-5 &&
                                 relative_change_in_parameters < 1.0e-5) ||
                                optimality_criterion < 1.0e-4;

        ++iteration_index;
    }
}

double AngleCalibration::calculate_similarity_of_peaks_between_acquisitions(
    const size_t module_index,
    const NDView<uint32_t, 2> frames_with_base_peak_overlap,
    const NDView<double, 1> detector_angles_bp_overlap) {

    WeightedMoments weighted_moments(
        m_mythen_detector,
        HistogramMetaData{{base_peak_angle - base_peak_roi_width,
                           base_peak_angle + base_peak_roi_width},
                          histogram_bin_width},
        bad_channels.view());
    CalibrationPhotonCountCorrection photon_count_correction(
        m_mythen_detector, flat_field->get_normalized_flatfield_view());

    size_t num_runs{};
    for (ssize_t frame_index = 0;
         frame_index < frames_with_base_peak_overlap.shape(0); ++frame_index) {

        // base peak angle is in module
        if (base_peak_is_in_module(module_index,
                                   detector_angles_bp_overlap[frame_index])) {

            LOG(TLogLevel::logDEBUG2) << fmt::format(
                "detector angle: {}", detector_angles_bp_overlap[frame_index]);

            weighted_moments.accumulate_frame<MythenParameters::BCPARAMETERS>(
                frames_with_base_peak_overlap.sub_view(frame_index),
                module_index, detector_angles_bp_overlap[frame_index],
                photon_count_correction);

            ++num_runs;
        }
    }

    LOG(TLogLevel::logDEBUG1)
        << fmt::format("num runs with base peak overlap: {}", num_runs);

    if (num_runs == 0) {
        throw NoBasePeakOverLapError();
    }

    double similarity_of_peaks =
        chi_similarity_criterion(weighted_moments.weighted_moments(),
                                 weighted_moments.num_contributions());

    LOG(TLogLevel::logDEBUG1) << "similarity_of_peaks: " << similarity_of_peaks;

    if (std::isnan(similarity_of_peaks) || std::isinf(similarity_of_peaks)) {
        throw std::runtime_error(LOCATION +
                                 "Similarity of peaks is NaN or "
                                 "infinity - something went wrong in "
                                 "calculation of similarity of peaks");
    }

    return similarity_of_peaks;
}

double AngleCalibration::calculate_similarity_of_peaks_between_modules(
    const size_t module_index,
    const NDView<uint32_t, 2> frames_bp_overlap_module,
    const NDView<double, 1> detector_angles_bp_overlap_module,
    const NDView<uint32_t, 2> frames_bp_overlap_prev_module,
    const NDView<double, 1> detector_angles_bp_overlap_prev_module) {

    if (module_index == 0) {
        throw std::runtime_error(LOCATION +
                                 "Module index is zero - offset of module 0 is "
                                 "fixed to zero and cannot be optimized");
    }

    WeightedMoments weighted_moments(
        m_mythen_detector,
        HistogramMetaData{{base_peak_angle - base_peak_roi_width,
                           base_peak_angle + base_peak_roi_width},
                          histogram_bin_width},
        bad_channels.view());

    CalibrationPhotonCountCorrection photon_count_correction(
        m_mythen_detector, flat_field->get_normalized_flatfield_view());

    size_t num_modules_with_base_peak_overlap = 2;

    for (const size_t mod_index : {module_index - 1, module_index}) {

        size_t num_runs{};

        const auto &frames_with_base_peak_overlap =
            mod_index == module_index ? frames_bp_overlap_module
                                      : frames_bp_overlap_prev_module;

        const auto &detector_angles_with_base_peak_overlap =
            mod_index == module_index ? detector_angles_bp_overlap_module
                                      : detector_angles_bp_overlap_prev_module;

        if (!module_is_disconnected(mod_index)) {

            for (ssize_t frame_index = 0;
                 frame_index < frames_with_base_peak_overlap.shape(0);
                 ++frame_index) {

                if (base_peak_is_in_module(
                        mod_index,
                        detector_angles_with_base_peak_overlap[frame_index])) {

                    weighted_moments
                        .accumulate_frame<MythenParameters::BCPARAMETERS>(
                            frames_with_base_peak_overlap.sub_view(frame_index),
                            mod_index,
                            detector_angles_with_base_peak_overlap[frame_index],
                            photon_count_correction);

                    ++num_runs;
                }
            }
            if (num_runs == 0) {
                num_modules_with_base_peak_overlap--;
                throw NoBasePeakOverLapError();
            }
        } else {
            num_modules_with_base_peak_overlap--;
            LOG(TLogLevel::logINFO) << fmt::format(
                "Module {} is disconnected - skipping module", module_index);
        }
    }

    if (num_modules_with_base_peak_overlap != 2) {
        throw std::runtime_error(
            LOCATION + "Base peak does not overlap with both modules - cannot "
                       "calculate similarity of peaks between modules");
    }

    double similarity_of_peaks =
        chi_similarity_criterion(weighted_moments.weighted_moments(),
                                 weighted_moments.num_contributions());

    if (std::isnan(similarity_of_peaks) || std::isinf(similarity_of_peaks)) {
        throw std::runtime_error(LOCATION +
                                 "Similarity of peaks is NaN or "
                                 "infinity - something went wrong in "
                                 "calculation of similarity of peaks");
    }

    return similarity_of_peaks;
}

void AngleCalibration::calibrate_offset(
    const size_t module_index, const NDView<uint32_t, 2> frames_bp_overlap,
    const NDView<double, 1> detector_angles_bp_overlap,
    const NDView<uint32_t, 2> frames_bp_overlap_prev_module,
    const NDView<double, 1> detector_angles_bp_overlap_prev_module,
    CalibrationPublisher *publisher) {

    if (module_index == 0) {
        throw std::runtime_error(LOCATION +
                                 "Module index is zero - offset of module 0 is "
                                 "fixed to zero and cannot be optimized");
    }

    // skip if module is not connected
    if (module_is_disconnected(module_index) or
        module_is_disconnected(module_index - 1)) {
        LOG(TLogLevel::logINFO)
            << fmt::format("module {} or module {} is disconnected",
                           module_index, module_index - 1);
        return;
    }

    try {
        optimize_offset_parameter(
            module_index, frames_bp_overlap, detector_angles_bp_overlap,
            frames_bp_overlap_prev_module,
            detector_angles_bp_overlap_prev_module, 1.0e-3, publisher);
    } catch (const NoBasePeakOverLapError &e) {
        LOG(angcal::TLogLevel::logINFO)
            << e.what() << fmt::format(" Skipping module {}.", module_index);
        return;
    }

    LOG(TLogLevel::logDEBUG)
        << fmt::format("calibration for module {} finished", module_index);
}

void AngleCalibration::calibrate_coupled_parameters(
    const size_t module_index, const NDView<uint32_t, 2> frames,
    const NDView<double, 1> detector_angles, CalibrationPublisher *publisher) {

    LOG(angcal::TLogLevel::logINFO)
        << "starting calibration for module " << module_index;

    try {
        optimize_coupled_parameters(module_index, frames, detector_angles, 0.5,
                                    1.0e-6, publisher);
    } catch (const NoBasePeakOverLapError &e) {
        LOG(angcal::TLogLevel::logINFO)
            << e.what() << fmt::format(" Skipping module {}.", module_index);
        return;
    }

    LOG(TLogLevel::logDEBUG)
        << fmt::format("calibration for module {} finished", module_index);
}

void AngleCalibration::calibrate(const NDView<uint32_t, 2> frames,
                                 const NDView<double, 1> detector_angles,
                                 const double base_peak_angle_,
                                 CalibrationPublisher *publisher) {

    base_peak_angle = base_peak_angle_;

    if (publisher) {
        publish_setup(*publisher);
    }

    NDView<uint32_t, 2> prev_frames_bp_overlap;
    NDView<double, 1> prev_detector_angles_bp_overlap;
    NDView<uint32_t, 2> frames_bp_overlap;
    NDView<double, 1> detector_angles_bp_overlap;

    try {
        std::tie(prev_frames_bp_overlap, prev_detector_angles_bp_overlap) =
            get_frames_with_base_peak_overlap(frames, detector_angles, 0);
    } catch (std::runtime_error &e) {

        throw std::runtime_error(
            std::string(e.what()) +
            fmt::format(" No base peak overlap for module {}.", 0));
    }

    calibrate_coupled_parameters(0, prev_frames_bp_overlap,
                                 prev_detector_angles_bp_overlap, publisher);

    for (size_t module_idx = 1; module_idx < m_mythen_detector->num_modules();
         ++module_idx) {

        try {
            std::tie(frames_bp_overlap, detector_angles_bp_overlap) =
                get_frames_with_base_peak_overlap(frames, detector_angles,
                                                  module_idx);
        } catch (std::runtime_error &e) {

            LOG(angcal::TLogLevel::logINFO)
                << std::string(e.what()) +
                       fmt::format(" No base peak overlap for module {}.",
                                   module_idx);
            continue; // skip module if no base peak overlap
        }

        calibrate_coupled_parameters(module_idx, frames_bp_overlap,
                                     detector_angles_bp_overlap, publisher);

        calibrate_offset(module_idx, frames_bp_overlap,
                         detector_angles_bp_overlap, prev_frames_bp_overlap,
                         prev_detector_angles_bp_overlap, publisher);

        prev_frames_bp_overlap = frames_bp_overlap;
        prev_detector_angles_bp_overlap = detector_angles_bp_overlap;
    }

    if (publisher) {
        publisher->send_finished(
            m_mythen_detector->get_BCparameters()); // TODO: what to send?
    }
}

void AngleCalibration::calibrate(const NDView<uint32_t, 2> frames,
                                 const NDView<double, 1> detector_angles,
                                 const double base_peak_angle_,
                                 const size_t module_index,
                                 CalibrationPublisher *publisher) {

    if (module_is_disconnected(module_index) ||
        (module_index > 0 && module_is_disconnected(module_index - 1))) {
        throw std::runtime_error(
            LOCATION +
            fmt::format("Module {} or module {} is disconnected - cannot "
                        "calibrate module {}",
                        module_index, module_index > 0 ? module_index - 1 : 0,
                        module_index));
    }
    base_peak_angle = base_peak_angle_;

    if (publisher) {
        publish_setup(*publisher);
    }

    NDView<uint32_t, 2> frames_with_base_peak_overlap;
    NDView<double, 1> detector_angles_with_base_peak_overlap;
    NDView<uint32_t, 2> frames_with_base_peak_overlap_prev_module;
    NDView<double, 1> detector_angles_with_base_peak_overlap_prev_module;

    try {
        std::tie(frames_with_base_peak_overlap,
                 detector_angles_with_base_peak_overlap) =
            get_frames_with_base_peak_overlap(frames, detector_angles,
                                              module_index);
    } catch (std::runtime_error &e) {
        throw std::runtime_error(
            std::string(e.what()) +
            fmt::format(" No base peak overlap for module {}.", module_index));
    }

    const auto t0 = std::chrono::steady_clock::now();

    calibrate_coupled_parameters(module_index, frames_with_base_peak_overlap,
                                 detector_angles_with_base_peak_overlap,
                                 publisher);

    if (module_index > 0) {

        try {
            std::tie(frames_with_base_peak_overlap_prev_module,
                     detector_angles_with_base_peak_overlap_prev_module) =
                get_frames_with_base_peak_overlap(frames, detector_angles,
                                                  module_index - 1);
        } catch (std::runtime_error &e) {
            throw std::runtime_error(
                std::string(e.what()) +
                fmt::format(" No base peak overlap for module {}.",
                            module_index - 1));
        }

        calibrate_coupled_parameters(
            module_index - 1, frames_with_base_peak_overlap_prev_module,
            detector_angles_with_base_peak_overlap_prev_module, publisher);

        calibrate_offset(module_index, frames_with_base_peak_overlap,
                         detector_angles_with_base_peak_overlap,
                         frames_with_base_peak_overlap_prev_module,
                         detector_angles_with_base_peak_overlap_prev_module,
                         publisher);
    }

    const auto t1 = std::chrono::steady_clock::now();
    const auto elapsed_time =
        std::chrono::duration_cast<std::chrono::milliseconds>(t1 - t0).count();
    LOG(TLogLevel::logINFO)
        << fmt::format("calibration for module {} took {} milliseconds",
                       module_index, elapsed_time);

    if (publisher) {
        publisher->send_finished(m_mythen_detector->get_BCparameters());
    }
}

// maybe better L-BFGS !!!!

} // namespace angcal
