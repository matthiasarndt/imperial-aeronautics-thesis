import numpy as np

from src.gas_dynamics import calc_thermo_properties


def calc_radiative_heat_flux(
    temperature_large: float,
    temperature_small: float,
    emissivity: float,
) -> float:
    """Calculate radiative heat transfer between two temperatures."""

    stefan_boltzmann_constant = 5.67e-8
    heat_flux = (
        emissivity
        * stefan_boltzmann_constant
        * (temperature_large**4 - temperature_small**4)
    )

    return heat_flux


def calc_aerodynamic_heat_flux(
    temperature_guess: float,
    x_position: float,
    mach_number_2: float,
    temperature_2: float,
    pressure_2: float,
    iteration_count: int = 5,
    step_count: int = 5,
    temperature_lower: float = 10,
    temperature_upper: float = 5000,
) -> float:
    """Calculate aerodynamic heat transfer over a flat plate."""

    reference_temperature, prandtl_number, recovery_factor = (
        _solve_reference_temperature(
            temperature_guess,
            mach_number_2,
            temperature_2,
            iteration_count,
            step_count,
            temperature_lower,
            temperature_upper,
        )
    )
    heat_flux = _calc_flat_plate_aerodynamic_heat_flux(
        temperature_guess,
        x_position,
        mach_number_2,
        temperature_2,
        pressure_2,
        reference_temperature,
        prandtl_number,
        recovery_factor,
    )

    return heat_flux


def _solve_reference_temperature(
    wall_temperature: float,
    mach_number_2: float,
    temperature_2: float,
    iteration_count: int,
    step_count: int,
    temperature_lower: float,
    temperature_upper: float,
) -> tuple[float, float, float]:
    """Solve for the reference temperature and related flow properties."""

    viscosity_coefficient = 1.458e-6
    viscosity_temperature_offset = 110.4
    wall_temperature_factor = 0.55
    recovery_temperature_factor = 0.16
    reference_temperature_base = 0.45
    prandtl_recovery_exponent = 0.5

    # Parameters for Root Solving
    bisection_solving_data = np.zeros((step_count + 2, 2))

    # Root Solving for Reference Temperature
    for iteration in range(iteration_count):
        for row in range(step_count + 2):
            bisection_solving_data[row, 0] = (
                temperature_lower
                + ((temperature_upper - temperature_lower) / (step_count + 1)) * row
            )
            temperature_in = bisection_solving_data[row, 0]
            viscosity = viscosity_coefficient * (
                (temperature_in**1.5) / (temperature_in + viscosity_temperature_offset)
            )

            gamma, specific_heat_pressure, _, _, _, conductivity = (
                calc_thermo_properties(temperature_in)
            )
            prandtl_number = viscosity * specific_heat_pressure / conductivity
            recovery_factor = prandtl_number**prandtl_recovery_exponent

            reference_temperature_ratio = (
                reference_temperature_base
                + wall_temperature_factor * (wall_temperature / temperature_2)
                + recovery_temperature_factor
                * recovery_factor
                * ((gamma - 1) / 2)
                * (mach_number_2 * mach_number_2)
            )
            reference_temperature_out = reference_temperature_ratio * temperature_2

            delta_temperature = reference_temperature_out - temperature_in
            bisection_solving_data[row, 1] = delta_temperature

        bisection_solving_data_reset = bisection_solving_data.copy()

        # Calculation of Positive Minimum
        positive_values = bisection_solving_data[:, 1].copy()
        positive_values[positive_values < 0] = np.nan
        threshold_values = np.zeros((2, 2))
        threshold_values[0, 1] = np.nanmin(positive_values)

        bisection_solving_data = bisection_solving_data_reset.copy()

        # Calculation of Negative Minimum
        negative_values = bisection_solving_data[:, 1].copy()
        negative_values[negative_values > 0] = np.nan
        threshold_values[1, 1] = np.nanmax(negative_values)

        # Calculation of Threshold Temperatures
        for threshold in range(2):
            for row in range(len(bisection_solving_data_reset)):
                if (
                    threshold_values[threshold, 1]
                    == bisection_solving_data_reset[row, 1]
                ):
                    threshold_values[threshold, 0] = bisection_solving_data_reset[
                        row, 0
                    ]

        if threshold_values[0, 1] > threshold_values[1, 1]:
            reference_temperature = np.interp(
                0, threshold_values[::-1, 1], threshold_values[::-1, 0]
            )
        else:
            reference_temperature = np.interp(
                0, threshold_values[:, 1], threshold_values[:, 0]
            )
        temperature_lower = threshold_values[0, 0]
        temperature_upper = threshold_values[1, 0]
        threshold_values = np.zeros((2, 2))

    return reference_temperature, prandtl_number, recovery_factor


def _calc_flat_plate_aerodynamic_heat_flux(
    wall_temperature: float,
    x_position: float,
    mach_number_2: float,
    temperature_2: float,
    pressure_2: float,
    reference_temperature: float,
    prandtl_number: float,
    recovery_factor: float,
) -> float:
    """Calculate flat plate aerodynamic heating from reference flow properties."""

    viscosity_coefficient = 1.458e-6
    viscosity_temperature_offset = 110.4
    stanton_coefficient = 0.332
    prandtl_stanton_exponent = -2 / 3

    # Thermodynamic Gas Properties
    gamma, specific_heat_pressure, _, gas_constant, _, _ = calc_thermo_properties(
        reference_temperature
    )

    # Air Velocity
    _, _, _, _, speed_of_sound, _ = calc_thermo_properties(temperature_2)
    edge_velocity = speed_of_sound * mach_number_2

    # Stanton Number and Coefficient of Friction
    reference_pressure = pressure_2
    reference_density = reference_pressure / (gas_constant * reference_temperature)
    reference_viscosity = viscosity_coefficient * (
        (reference_temperature**1.5)
        / (reference_temperature + viscosity_temperature_offset)
    )
    reference_reynolds_x = (
        reference_density * edge_velocity * x_position / reference_viscosity
    )
    reference_stanton = (
        stanton_coefficient
        * (reference_reynolds_x**-0.5)
        * (prandtl_number**prandtl_stanton_exponent)
    )

    # Adiabatic Wall Temperature
    stagnation_temperature = temperature_2 * (1 + ((gamma - 1) / 2) * mach_number_2**2)
    adiabatic_temperature = (
        recovery_factor * (stagnation_temperature - temperature_2)
    ) + temperature_2

    # Flat Plate Aerodynamic Heating
    heat_flux = (
        reference_density
        * edge_velocity
        * specific_heat_pressure
        * (adiabatic_temperature - wall_temperature)
        * reference_stanton
    )

    return heat_flux


def calc_net_heat_flux(
    wall_temperature: float,
    x_position: float,
    mach_number_2: float,
    temperature_2: float,
    pressure_2: float,
    temperature_1: float,
    surface_emissivity: float,
    iteration_count: int = 5,
    step_count: int = 5,
    temperature_lower: float = 10,
    temperature_upper: float = 5000,
) -> float:
    """Calculate net aerodynamic and radiative heat flux at the wall."""

    # Temps which are NaN are removed
    if np.isnan(wall_temperature):
        net_heat_flux = np.nan

        return net_heat_flux

    aerodynamic_heat_flux = calc_aerodynamic_heat_flux(
        wall_temperature,
        x_position,
        mach_number_2,
        temperature_2,
        pressure_2,
        iteration_count=iteration_count,
        step_count=step_count,
        temperature_lower=temperature_lower,
        temperature_upper=temperature_upper,
    )
    radiative_heat_flux = calc_radiative_heat_flux(
        wall_temperature,
        temperature_1,
        surface_emissivity,
    )
    net_heat_flux = aerodynamic_heat_flux - radiative_heat_flux

    return net_heat_flux
