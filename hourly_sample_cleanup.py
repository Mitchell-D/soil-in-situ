
from typing import Dict, List, Tuple
import numpy as np


def find_precipitation_peaks(precip: np.ndarray) -> np.ndarray:
    """
    Identify precipitation peaks, including flat-topped peaks.

    A peak is a local maximum where precipitation increases before
    the peak and decreases afterward.

    For plateaus, the center index is returned. For even-length
    plateaus, the lower of the two center indices is returned.

    Parameters
    ----------
    precip : np.ndarray
        One-dimensional precipitation array.

    Returns
    -------
    np.ndarray
        Integer indices of precipitation peaks.
    """
    precip = np.asarray(precip)

    if precip.ndim != 1:
        raise ValueError("precip must be one-dimensional")

    if len(precip) < 3:
        return np.array([], dtype=int)

    # Find contiguous runs of equal precipitation values.
    changes = np.flatnonzero(np.diff(precip) != 0)

    run_starts = np.r_[0, changes + 1]
    run_ends = np.r_[changes + 1, len(precip)]

    peaks = []

    for start, end in zip(run_starts, run_ends):
        # A peak must have neighboring values on both sides.
        if start == 0 or end == len(precip):
            continue

        left_value = precip[start - 1]
        peak_value = precip[start]
        right_value = precip[end]

        if left_value < peak_value and right_value < peak_value:
            # Center of the plateau; lower center for even lengths.
            peak_index = (start + end - 1) // 2
            peaks.append(peak_index)

    return np.asarray(peaks, dtype=int)


def split_precipitation_sample(
    precip: np.ndarray,
    peak_radius: int,
) -> List[Tuple[np.ndarray, int, int]]:
    """
    Split a precipitation sample at qualifying dry intervals.

    Two consecutive peaks can be separated if:
      1. Their separation is greater than 2 * peak_radius.
      2. At least one zero-precipitation hour exists between
         their respective peak-radius windows.

    The split occurs at the zero-precipitation index closest to
    the midpoint between the two peaks.

    Splitting is recursive.

    Returns
    -------
    list of tuples:
        (precipitation_array, start_index, end_index)

        Indices are relative to the original input array.
        End indices are exclusive.
    """
    precip = np.asarray(precip)

    if precip.ndim != 1:
        raise ValueError("precip must be one-dimensional")

    if peak_radius < 0:
        raise ValueError("peak_radius must be nonnegative")

    def recursive_split(start: int, end: int):
        segment = precip[start:end]

        peaks = find_precipitation_peaks(segment)

        if len(peaks) < 2:
            return [(segment, start, end)]

        # Examine consecutive peaks from left to right.
        for peak1, peak2 in zip(peaks[:-1], peaks[1:]):

            # Peaks must be sufficiently far apart.
            if peak2 - peak1 <= 2 * peak_radius:
                continue

            # Region strictly outside both peak-radius windows.
            dry_start = peak1 + peak_radius + 1
            dry_end = peak2 - peak_radius

            # Convert segment-relative indices to original indices.
            dry_indices = np.flatnonzero(
                segment[dry_start:dry_end] == 0
            ) + dry_start

            if len(dry_indices) == 0:
                continue

            # Find the dry hour closest to the midpoint of the peaks.
            midpoint = (peak1 + peak2) / 2

            split_index = dry_indices[
                np.argmin(np.abs(dry_indices - midpoint))
            ]

            # The split index belongs to neither resulting sample.
            left = recursive_split(start, start + split_index)
            right = recursive_split(start + split_index + 1, end)

            return left + right

        return [(segment, start, end)]

    return recursive_split(0, len(precip))


def validate_sample_sensors(
    precip: np.ndarray,
    sensor_groups: Dict[str, List[str]],
    sensor_data: Dict[str, np.ndarray],
    peak_radius: int,
    nan_threshold: float,
    min_num_sensors: int,
):
    """
    Validate sensor observations for every precipitation peak.

    A sensor is valid for a peak if its NaN fraction is <=
    nan_threshold in both the left and right peak-radius windows.

    A group is valid if at least one of its sensors is valid.

    A sample is valid if every precipitation peak has at least
    min_num_sensors valid groups.

    Returns
    -------
    dict or None
        Dictionary of valid sensor groups and their observations,
        or None if the sample is invalid.
    """
    precip = np.asarray(precip)

    peaks = find_precipitation_peaks(precip)

    if len(peaks) == 0:
        return None

    valid_sensors = {}

    for peak in peaks:

        # Clip windows to available sample boundaries.
        left_start = max(0, peak - peak_radius)
        right_end = min(len(precip), peak + peak_radius + 1)

        # Both windows include the peak.
        left_window = slice(left_start, peak + 1)
        right_window = slice(peak, right_end)

        valid_groups_for_peak = 0

        for group, sensor_keys in sensor_groups.items():

            group_has_valid_sensor = False

            for key in sensor_keys:

                if key not in sensor_data:
                    continue

                observations = np.asarray(sensor_data[key])

                if observations.ndim != 1:
                    raise ValueError(
                        f"Sensor '{key}' must be one-dimensional"
                    )

                if len(observations) != len(precip):
                    raise ValueError(
                        f"Sensor '{key}' must have the same length "
                        "as precip"
                    )

                left_nan_fraction = np.mean(
                    np.isnan(observations[left_window])
                )

                right_nan_fraction = np.mean(
                    np.isnan(observations[right_window])
                )

                if (
                    left_nan_fraction <= nan_threshold
                    and right_nan_fraction <= nan_threshold
                ):
                    group_has_valid_sensor = True

                    # Keep only sensors valid for every peak.
                    # Initialize the group and sensor on first use.
                    if group not in valid_sensors:
                        valid_sensors[group] = {}

                    if key not in valid_sensors[group]:
                        valid_sensors[group][key] = observations.copy()

            if group_has_valid_sensor:
                valid_groups_for_peak += 1

        if valid_groups_for_peak < min_num_sensors:
            return None

    return valid_sensors


def process_precipitation_sample(
    precip: np.ndarray,
    sensor_groups: Dict[str, List[str]],
    sensor_data: Dict[str, np.ndarray],
    peak_radius: int,
    nan_threshold: float,
    min_num_sensors: int,
) -> List[Tuple[np.ndarray, dict, tuple]]:
    """
    Split a tentative precipitation sample into individual events
    and retain only samples satisfying sensor validation criteria.

    Parameters
    ----------
    precip : np.ndarray
        One-dimensional precipitation array.

    sensor_groups : dict
        Maps group names to lists of sensor keys.

    sensor_data : dict
        Maps sensor keys to one-dimensional observation arrays.

    peak_radius : int
        Number of indices around a precipitation peak used for
        splitting and sensor validation.

    nan_threshold : float
        Maximum allowable NaN fraction in each peak-radius window.

    min_num_sensors : int
        Minimum number of valid sensor groups required at every peak.

    Returns
    -------
    list of tuples:
        Each tuple contains:
            (precip, sensors, sample_index_range)

        precip:
            Precipitation array for the resulting sample.

        sensors:
            Dictionary containing only valid groups and sensors.

        sample_index_range:
            (start, end), relative to the original tentative sample.
            End is exclusive.
    """
    precip = np.asarray(precip)

    if precip.ndim != 1:
        raise ValueError("precip must be one-dimensional")

    if not 0 <= nan_threshold <= 1:
        raise ValueError("nan_threshold must be between 0 and 1")

    if peak_radius < 0:
        raise ValueError("peak_radius must be nonnegative")

    if min_num_sensors < 0:
        raise ValueError("min_num_sensors must be nonnegative")

    # Validate sensor array dimensions and lengths.
    for key, observations in sensor_data.items():
        observations = np.asarray(observations)

        if observations.ndim != 1:
            raise ValueError(
                f"Sensor '{key}' must be one-dimensional"
            )

        if len(observations) != len(precip):
            raise ValueError(
                f"Sensor '{key}' must have the same length as precip"
            )

    # Step 1: Split precipitation into individual candidate events.
    split_samples = split_precipitation_sample(
        precip=precip,
        peak_radius=peak_radius,
    )

    valid_samples = []

    # Step 2: Validate each resulting sample.
    for sample_precip, start, end in split_samples:

        # Slice all sensor observations to match the sample.
        sample_sensor_data = {
            key: np.asarray(observations)[start:end]
            for key, observations in sensor_data.items()
        }

        # Step 3: Check sensor validity.
        valid_sensors = validate_sample_sensors(
            precip=sample_precip,
            sensor_groups=sensor_groups,
            sensor_data=sample_sensor_data,
            peak_radius=peak_radius,
            nan_threshold=nan_threshold,
            min_num_sensors=min_num_sensors,
        )

        if valid_sensors is None:
            continue

        # Step 4: Retain the valid sample.
        valid_samples.append(
            (
                sample_precip,
                valid_sensors,
                (start, end),
            )
        )

    return valid_samples

