from dataclasses import dataclass

import numpy as np

from src.aero import calc_net_heat_flux
from src.materials import calc_ti6al4v_conductivity, calc_ti6al4v_heat_capacity
from src.pde import (
    ThermalResults,
    interpolate_temperature_field,
    solve_transient_heat_equation,
)


@dataclass
class FlatWallHeatTransferResults:
    """Store flat wall surface temperatures and the solved temperature field."""

    x: np.ndarray
    wall_temperatures: np.ndarray
    thermal_results: ThermalResults
    times: np.ndarray


def calc_flat_wall_thermal_properties(
    points: np.ndarray,
    temperature: np.ndarray,
    titanium_layer_height: float = 0.2,
    material_boundary_width: float = 0.01,
    low_conductivity: float = 6.3,
    high_conductivity: float = 95.3,
    low_conductivity_density: float = 4500,
    high_conductivity_density: float = 2540,
    low_conductivity_specific_heat: float = 534,
    high_conductivity_specific_heat: float = 930,
) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Calculate material properties for alternating wall materials and titanium."""

    x = points[:, 0]
    y = points[:, 1]
    titanium = y < titanium_layer_height
    face = np.floor(x / material_boundary_width).astype(int) + 2
    k_wall = np.where(face % 2 == 0, low_conductivity, high_conductivity)
    rho_wall = np.where(
        face % 2 == 0,
        low_conductivity_density,
        high_conductivity_density,
    )
    cp_wall = np.where(
        face % 2 == 0,
        low_conductivity_specific_heat,
        high_conductivity_specific_heat,
    )
    conductivity = np.where(titanium, calc_ti6al4v_conductivity(temperature), k_wall)
    density = np.where(titanium, 4500, rho_wall)
    capacity = np.where(titanium, calc_ti6al4v_heat_capacity(temperature), cp_wall)

    return conductivity, density, capacity


def calc_uniform_wall_with_titanium_reservoir_properties(
    points: np.ndarray,
    temperature: np.ndarray,
    reservoir_height: float,
    wall_conductivity: float,
    wall_specific_heat: float,
    wall_density: float,
) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Calculate uniform wall and titanium reservoir material properties."""

    titanium = points[:, 1] < reservoir_height
    conductivity = np.where(
        titanium, calc_ti6al4v_conductivity(temperature), wall_conductivity
    )
    density = np.where(titanium, 4500, wall_density)
    capacity = np.where(
        titanium, calc_ti6al4v_heat_capacity(temperature), wall_specific_heat
    )

    return conductivity, density, capacity


def solve_flat_wall_heat_transfer(
    analysis_time: float,
    temperature_1: float,
    mach_number_2: float,
    temperature_2: float,
    pressure_2: float,
    wall_emissivity: float,
    y_domain: tuple[float, float],
    wall_y_position: float,
    material_properties_at,
    time_step: float = 10,
    maximum_element_size: float = 0.05,
    interpolation_x_start: float = 0.1,
    interpolation_x_stop: float = 0.3,
    interpolation_resolution: float = 0.05,
    iteration_count: int = 5,
    step_count: int = 5,
    reference_temperature_lower: float = 10,
    reference_temperature_upper: float = 5000,
    initial_temperature: float = 300.0,
    x_domain: tuple[float, float] = (0.1, 1.0),
    heat_flux_x_position: float | None = None,
) -> FlatWallHeatTransferResults:
    """Solve flat wall heat transfer and return its temperature results."""

    time_list = np.arange(0, analysis_time + time_step, time_step)

    def calc_heat_flux(
        wall_temperature: float,
        x_position: float,
    ) -> float:
        """Calculate net heat flux at a point on the flat wall surface."""

        heating_position = (
            x_position if heat_flux_x_position is None else heat_flux_x_position
        )
        heat_flux = calc_net_heat_flux(
            wall_temperature,
            heating_position,
            mach_number_2,
            temperature_2,
            pressure_2,
            temperature_1,
            wall_emissivity,
            iteration_count=iteration_count,
            step_count=step_count,
            temperature_lower=reference_temperature_lower,
            temperature_upper=reference_temperature_upper,
        )

        return heat_flux

    thermal_results = solve_transient_heat_equation(
        x_domain,
        y_domain,
        maximum_element_size,
        time_list,
        material_properties_at,
        calc_heat_flux,
        initial_temperature=initial_temperature,
    )
    x = np.arange(
        interpolation_x_start,
        interpolation_x_stop + interpolation_resolution,
        interpolation_resolution,
    )
    y = np.full_like(x, wall_y_position)
    wall_temperatures = interpolate_temperature_field(
        thermal_results, x, y, int(analysis_time / time_step)
    )
    results = FlatWallHeatTransferResults(
        x,
        wall_temperatures,
        thermal_results,
        time_list,
    )

    return results
