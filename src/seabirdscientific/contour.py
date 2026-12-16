"""Contains a class and functions to support calculation of temperature
and salinity (TS) contours.
"""

import warnings
from dataclasses import dataclass

import gsw
import numpy as np

from seabirdscientific.constants import FLAG_VALUE

# [g/kg] absolute salinity grid spacing and margin beyond the data
SALINITY_GRID_STEP = 0.1
SALINITY_GRID_PADDING = 1.0
# [deg C] conservative temperature grid spacing and margin beyond the data
TEMPERATURE_GRID_STEP = 0.1
TEMPERATURE_GRID_PADDING = 1.0


@dataclass
class ContourData:
    """Container for contour data for a TS plot.

    Example variables are shown next to each field
    """

    x: np.ndarray  # absolute salinity
    y: np.ndarray  # conservative temperature
    z: np.ndarray  # potential density
    x_vec: np.ndarray  # absolute salinity vector
    y_vec: np.ndarray  # conservative temperature vector
    z_mat: np.ndarray  # potential density matrix


def _grid_vector(
    values: np.ndarray, step: float, padding: float, lower_limit: float = -np.inf
) -> np.ndarray:
    """Evenly spaced grid values covering the data plus a margin on each
    side

    :param values: data the grid must cover. NaNs are ignored
    :param step: spacing between grid values
    :param padding: margin below the minimum and above the maximum
    :param lower_limit: the grid never starts below this value, e.g.
        0 for salinity. Defaults to no limit

    :return: grid values from max(min - padding, lower_limit) to at
        least max + padding
    """
    start = max(np.nanmin(values) - padding, lower_limit)
    stop = np.nanmax(values) + padding
    # The small tolerance stops float rounding from adding a step when the span is an exact
    # multiple of step
    count = int(np.ceil((stop - start) / step - 1e-9)) + 1
    return start + step * np.arange(count)


def _unflagged_mask(values: np.ndarray, flags: np.ndarray, flag_value: float) -> np.ndarray:
    if np.shape(flags) != np.shape(values):
        raise ValueError("flags must have the same shape as the sample data")
    return np.asarray(flags) != flag_value


def contour_from_t_s_p(
    temperature: np.ndarray,
    salinity: np.ndarray,
    pressure: np.ndarray,
    min_salinity: float = 0,
    lat: float = 0,
    lon: float = 0,
    reference_pressure: float = 0,
    temperature_C: np.ndarray = None,
    salinity_PSU: np.ndarray = None,
    pressure_dbar: np.ndarray = None,
    *,
    flags: np.ndarray | None = None,
    flag_value: float = FLAG_VALUE,
) -> ContourData:
    """Converts temperature (T), salinity (S), and pressure (P) to
    conservative temperature (CT), absolute salinity (SA), and potential
    density (PD). CT is derived from ITS-90 temperature and practical
    salinity measurements. PD is derived from SA and CT.

    :param temperature_C: Measured temperature in degrees C
    :param salinity_PSU: Measured salinity in practical salinity units
    :param pressure_dbar: Measured pressure in decibars
    :param min_salinity: Minimum salinity to include in contour data.
        Defaults to 0
    :param lat: Used to determine absolute salinity (SA). Defaults to 0
    :param lon: Used to determine absolute salinity (SA). Defaults to 0
    :param flags: Optional flag array matching salinity. Each flag masks temperature,
        salinity, and pressure for that sample before conversion.
    :param flag_value: Value marking a bad sample in flags. Defaults to FLAG_VALUE.

    :return: dataclass with xyz data for creating a TS plot
    """

    if temperature_C is not None:
        warnings.warn("Deprecated, use temperature", DeprecationWarning)
        temperature = temperature_C

    if salinity_PSU is not None:
        warnings.warn("Deprecated, use salinity", DeprecationWarning)
        salinity = salinity_PSU

    if pressure_dbar is not None:
        warnings.warn("Deprecated, use pressure", DeprecationWarning)
        pressure = pressure_dbar

    valid = salinity > min_salinity
    if flags is not None:
        valid = valid & _unflagged_mask(salinity, flags, flag_value)
    if not np.any(valid):
        raise ValueError("No samples remain after flag and salinity filtering")
    temperature = np.where(valid, temperature, np.nan)
    salinity = np.where(valid, salinity, np.nan)
    pressure = np.where(valid, pressure, np.nan)

    # Compute TEOS-10 quantities: SA, CT, potential_density
    absolute_salinity = gsw.SA_from_SP(salinity, pressure, lon, lat)
    conservative_temperature = gsw.CT_from_t(absolute_salinity, temperature, pressure)
    potential_density = gsw.rho(absolute_salinity, conservative_temperature, reference_pressure)

    # Grid vectors span the data plus a fixed margin, so the density contours cover every sample
    # Salinity can't be negative, which the padding would otherwise reach for fresh water
    salinity_vector = _grid_vector(
        absolute_salinity, SALINITY_GRID_STEP, SALINITY_GRID_PADDING, lower_limit=0
    )
    temperature_vector = _grid_vector(
        conservative_temperature, TEMPERATURE_GRID_STEP, TEMPERATURE_GRID_PADDING
    )

    # Loop to fill in density
    potential_density_matrix = np.zeros((len(temperature_vector), len(salinity_vector)))
    for j in range(len(temperature_vector)):
        potential_density_matrix[j, :] = gsw.rho(
            salinity_vector, temperature_vector[j], reference_pressure
        )

    # Subtract 1000 to convert to sigma-t
    potential_density_matrix -= 1000
    potential_density -= 1000

    contour_data = ContourData(
        x=absolute_salinity,
        y=conservative_temperature,
        z=potential_density,
        x_vec=salinity_vector,
        y_vec=temperature_vector,
        z_mat=potential_density_matrix,
    )

    return contour_data


def contour_from_t_c_p(
    temperature: np.ndarray,
    conductivity: np.ndarray,
    pressure: np.ndarray,
    min_salinity: float = 0,
    lat: float = 0,
    lon: float = 0,
    reference_pressure: float = 0,
    temperature_C: np.ndarray = None,
    conductivity_mScm: np.ndarray = None,
    pressure_dbar: np.ndarray = None,
    *,
    flags: np.ndarray | None = None,
    flag_value: float = FLAG_VALUE,
) -> ContourData:
    """Converts conductivity (C) to salinity (S) then calls
    derive_ct_sa_pd_from_t_s_p to derive conservative temperature (CT),
    absolute salinity (SA), and potential density (PD).

    :param temperature_C: Measured temperature in degrees C
    :param Conductivity_mScm: Measured conductivity in mSiemens/cm
    :param pressure_dbar: Measured pressure in decibar
    :param min_salinity: Minimum salinity to include in contour data.
        Defaults to 0
    :param lat: Used to determine absolute salinity (SA). Defaults to 0
    :param lon: Used to determine absolute salinity (SA). Defaults to 0
    :param flags: Optional flag array matching conductivity. Each flag masks temperature,
        conductivity, and pressure for that sample before conversion.
    :param flag_value: Value marking a bad sample in flags. Defaults to FLAG_VALUE.

    :return: dataclass with xyz data for creating a TS plot
    """

    if temperature_C is not None:
        warnings.warn("Deprecated, use temperature", DeprecationWarning)
        temperature = temperature_C

    if conductivity_mScm is not None:
        warnings.warn("Deprecated, use conductivity", DeprecationWarning)
        conductivity = conductivity_mScm

    if pressure_dbar is not None:
        warnings.warn("Deprecated, use pressure", DeprecationWarning)
        pressure = pressure_dbar

    if flags is not None:
        valid = _unflagged_mask(conductivity, flags, flag_value)
        temperature = np.where(valid, temperature, np.nan)
        conductivity = np.where(valid, conductivity, np.nan)
        pressure = np.where(valid, pressure, np.nan)
    salinity = gsw.SP_from_C(conductivity, temperature, pressure)
    return contour_from_t_s_p(
        temperature, salinity, pressure, min_salinity, lat, lon, reference_pressure
    )
