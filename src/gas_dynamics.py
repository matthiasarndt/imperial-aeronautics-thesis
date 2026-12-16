import math

import numpy as np


def calc_altitude_properties(altitude: float) -> tuple[float, float]:
    """Calculate atmospheric temperature and pressure at the given altitude."""

    lower_atmosphere_limit = 11000
    upper_atmosphere_limit = 25000

    if altitude <= lower_atmosphere_limit:
        temperature = (15.04 - 0.00649 * altitude) + 273.1
        pressure = (101.29 * (temperature / 288.08) ** 5.256) * 1000
    elif lower_atmosphere_limit < altitude < upper_atmosphere_limit:
        temperature = -56.46 + 273.1
        pressure = (22.65 * math.exp(1.73 - 0.000157 * altitude)) * 1000
    else:
        temperature = (-131.21 + 0.00299 * altitude) + 273.1
        pressure = (2.488 * (temperature / 216.6) ** -11.388) * 1000

    atmospheric_properties = (temperature, pressure)

    return atmospheric_properties


def calc_thermo_properties(
    temperature: float,
) -> tuple[float, float, float, float, float, float]:
    """Calculate temperature dependent thermodynamic properties of air."""

    # Physical Constants
    gamma_perfect = 1.4
    cp_perfect = 1005
    vibration_temperature = 3055.5556
    reference_conductivity = 0.0241
    reference_temperature = 273
    sutherland_constant = 194

    # Ratios
    temperature_ratio = vibration_temperature / temperature
    x = gamma_perfect - 1
    y = (
        (temperature_ratio**2)
        * math.exp(temperature_ratio)
        / ((math.exp(temperature_ratio) - 1) ** 2)
    )

    # Air Properties
    gamma = 1 + (x / (1 + x * y))
    cp = cp_perfect * (1 + (x / gamma_perfect) * y)
    cv = cp / gamma
    gas_constant = cp - cv
    speed_of_sound_squared = gas_constant * temperature * (1 + (x / (1 + x * y)))
    speed_of_sound = math.sqrt(speed_of_sound_squared)

    # Conductivity
    conductivity_ratio = (
        (temperature / reference_temperature) ** 1.5
        * (reference_temperature + sutherland_constant)
        / (temperature + sutherland_constant)
    )
    conductivity = conductivity_ratio * reference_conductivity

    thermodynamic_properties = (
        gamma,
        cp,
        cv,
        gas_constant,
        speed_of_sound,
        conductivity,
    )

    return thermodynamic_properties


def calc_tpg_shock_properties(
    altitude: float,
    mach_number_1: float,
    temperature_ratio_2_1: float,
) -> tuple[float, float, float, float, float]:
    """Calculate post shock flow properties for a temperature ratio."""

    # Initial Calculations
    gamma_perfect = 1.4
    thermal_constant = 3065
    temperature_1, pressure_1 = calc_altitude_properties(altitude)
    temperature_2 = temperature_ratio_2_1 * temperature_1
    temperature_ratio_1_2 = temperature_ratio_2_1**-1
    gamma_1, _, _, _, _, _ = calc_thermo_properties(temperature_1)
    gamma_2, _, _, _, _, _ = calc_thermo_properties(temperature_2)

    # Mach Number
    x = (2 / gamma_2) * (1 / temperature_ratio_2_1)
    y = 0.5 * gamma_1 * mach_number_1**2
    w = (gamma_perfect / (gamma_perfect - 1)) * (1 - temperature_ratio_2_1)
    z = (
        (thermal_constant / temperature_1)
        * ((math.exp(thermal_constant / temperature_1) - 1) ** -1)
        * ((math.exp(thermal_constant / temperature_2) - 1) ** -1)
    )
    mach_number_2_squared = x * (y + w + z)
    mach_number_2 = np.sqrt(mach_number_2_squared)
    mach_ratio_2_1 = mach_number_2 / mach_number_1

    # Pressure Ratio
    j = 1 + gamma_2 * mach_number_2**2
    k = 1 + gamma_1 * mach_number_1**2
    pressure_ratio_1_2 = 0.5 * (
        j
        - temperature_ratio_1_2 * k
        + np.sqrt((j - temperature_ratio_1_2 * k) ** 2 + 4 * temperature_ratio_1_2)
    )
    pressure_ratio_2_1 = pressure_ratio_1_2**-1
    pressure_2 = pressure_ratio_2_1 * pressure_1

    # Density Ratio
    density_ratio_1_2 = pressure_ratio_1_2 * temperature_ratio_2_1

    # Angles
    sin_theta_squared = (
        (gamma_2 / gamma_1) * temperature_ratio_2_1 * (mach_ratio_2_1**2) - 1
    ) / (density_ratio_1_2**2 - 1)
    sin_theta = np.sqrt(sin_theta_squared)
    theta = np.arcsin(sin_theta)

    cot_delta = np.tan(theta) * (
        ((gamma_1 * mach_number_1**2) / (pressure_ratio_2_1 - 1)) - 1
    )
    delta = np.arctan2(1, cot_delta)

    theta = np.rad2deg(theta)
    delta = np.rad2deg(delta)

    shock_properties = (delta, theta, mach_number_2, temperature_2, pressure_2)

    return shock_properties


def solve_tpg_shock_conditions(
    altitude: float,
    mach_number_in: float,
    wedge_angle: float,
    intervals: int = 50000,
    temperature_ratio_2_1_lower: float = 1,
    temperature_ratio_2_1_upper_factor: float = 6.5,
    progress_interval: int = 25,
) -> tuple[float, float, float]:
    """Solve for post shock conditions at the specified wedge angle."""

    # Solving Parameters
    temperature_ratio_2_1_upper = temperature_ratio_2_1_upper_factor * mach_number_in
    temperature_in, _ = calc_altitude_properties(altitude)

    # Polar Generation
    tpg_shock_polar = np.zeros((intervals + 1, 5))

    for row in range(intervals + 1):
        temperature_ratio = (
            temperature_ratio_2_1_lower
            + ((temperature_ratio_2_1_upper - temperature_ratio_2_1_lower) / intervals)
            * row
        )

        with np.errstate(invalid="ignore", divide="ignore", over="ignore"):
            delta, theta, mach_out, _, pressure_out = calc_tpg_shock_properties(
                altitude,
                mach_number_in,
                temperature_ratio,
            )
        tpg_shock_polar[row, 3] = temperature_ratio * temperature_in
        tpg_shock_polar[row, 0] = delta
        tpg_shock_polar[row, 1] = theta
        tpg_shock_polar[row, 2] = mach_out
        tpg_shock_polar[row, 4] = pressure_out

        percentage_progress = ((row + 1) / intervals) * 100
        if math.floor(percentage_progress / progress_interval) == math.ceil(
            percentage_progress / progress_interval
        ):
            print("Oblique Shock Solving Progress (%): " + str(percentage_progress))

    # Removal of Impossible Flight Scenarios
    tpg_shock_polar[~np.isfinite(tpg_shock_polar)] = np.nan
    tpg_shock_polar[tpg_shock_polar <= 0] = np.nan
    tpg_shock_polar[tpg_shock_polar[:, 2] <= 1, 2] = np.nan
    tpg_shock_polar = tpg_shock_polar[~np.isnan(tpg_shock_polar).any(axis=1)]

    # Plotting & Interpolation
    # plot(TPG_Shock_Polar(:,2),TPG_Shock_Polar(:,1))
    interpolation_order = np.argsort(tpg_shock_polar[:, 0])
    shock_angle = tpg_shock_polar[interpolation_order, 0]
    mach_out = np.interp(
        wedge_angle,
        shock_angle,
        tpg_shock_polar[interpolation_order, 2],
        left=np.nan,
        right=np.nan,
    )
    temperature_out = np.interp(
        wedge_angle,
        shock_angle,
        tpg_shock_polar[interpolation_order, 3],
        left=np.nan,
        right=np.nan,
    )
    pressure_out = np.interp(
        wedge_angle,
        shock_angle,
        tpg_shock_polar[interpolation_order, 4],
        left=np.nan,
        right=np.nan,
    )

    shock_conditions = (mach_out, temperature_out, pressure_out)

    return shock_conditions
