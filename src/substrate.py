from dataclasses import dataclass

import numpy as np

from src.aero import calc_net_heat_flux
from src.pde import (
    ThermalResults,
    interpolate_temperature_field,
    solve_transient_heat_equation,
)


@dataclass
class SubstrateTemperatureResults:
    """Store substrate surface temperatures and the solved temperature field."""

    temperature_variation: float
    surface_x: np.ndarray
    surface_temperatures: np.ndarray
    analysis_x: np.ndarray
    thermal_results: ThermalResults
    times: np.ndarray


def is_substrate_band(x: float, tooth_width: float) -> bool:
    """Determine whether a streamwise position lies in a substrate band."""

    band_index = int(np.floor(x / tooth_width))
    is_substrate = band_index % 2 == 0

    return is_substrate


def is_inside_substrate_domain(
    x: float,
    y: float,
    total_thickness: float,
) -> bool:
    """Check whether a point lies within the substrate model domain."""

    is_inside = y <= total_thickness

    return is_inside


def is_substrate_region(
    points: np.ndarray,
    substrate_thickness: float,
    tooth_width: float,
    substrate_height: float,
) -> np.ndarray:
    """Identify mesh points that belong to the substrate or its teeth."""

    substrate_bands = np.fromiter(
        (is_substrate_band(x, tooth_width) for x in points[:, 0]),
        dtype=bool,
        count=len(points),
    )
    is_substrate = (points[:, 1] <= substrate_thickness) | (
        substrate_bands & (points[:, 1] <= substrate_height)
    )

    return is_substrate


def is_substrate_heat_flux_boundary(
    point: np.ndarray,
    total_thickness: float,
) -> bool:
    """Check whether a point lies on the upper heat flux boundary."""

    is_boundary = bool(np.isclose(point[1], total_thickness))

    return is_boundary


def calc_substrate_thermal_properties(
    points: np.ndarray,
    temperature: np.ndarray,
    substrate_thickness: float,
    tooth_thickness: float,
    tooth_width: float,
    substrate_conductivity: float,
    wall_conductivity: float,
    wall_specific_heat: float,
    substrate_specific_heat: float,
) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Calculate conductivity, density, and heat capacity in the substrate model."""

    substrate_height = substrate_thickness + tooth_thickness
    substrate = is_substrate_region(
        points,
        substrate_thickness,
        tooth_width,
        substrate_height,
    )
    thermal_properties = (
        np.where(substrate, substrate_conductivity, wall_conductivity),
        np.full(len(points), 4500.0),
        np.where(substrate, substrate_specific_heat, wall_specific_heat),
    )

    return thermal_properties


def calc_substrate_temperature_variance(
    substrate_thickness: float,
    tooth_thickness: float,
    wall_thickness: float,
    substrate_conductivity: float,
    wall_conductivity: float,
    surface_emissivity: float,
    wall_specific_heat: float,
    substrate_specific_heat: float,
    tooth_width: float,
    material_properties_at,
    temperature_1: float,
    mach_number_2: float,
    temperature_2: float,
    pressure_2: float,
    end_time: float = 10000,
    time_step: float = 100,
    tooth_count: int = 5,
    mesh_size_per_tooth: int = 3,
    interpolation_points_per_tooth: int = 100,
    heat_flux_x_position: float = 0.2,
    iteration_count: int = 5,
    step_count: int = 5,
    reference_temperature_lower: float = 10,
    reference_temperature_upper: float = 5000,
    initial_temperature: float = 300.0,
) -> SubstrateTemperatureResults:
    """Solve substrate heating and return its temperature results."""

    # Inputs

    # Transient Factors

    # Geometry
    total_thickness = tooth_thickness + substrate_thickness + wall_thickness
    x_end = (2 * tooth_count - 1) * tooth_width

    def calc_heat_flux(
        wall_temperature: float,
        x: float,
    ) -> float:
        """Calculate net heat flux on the substrate model's upper boundary."""

        heat_flux = calc_net_heat_flux(
            wall_temperature,
            heat_flux_x_position,
            mach_number_2,
            temperature_2,
            pressure_2,
            temperature_1,
            surface_emissivity,
            iteration_count=iteration_count,
            step_count=step_count,
            temperature_lower=reference_temperature_lower,
            temperature_upper=reference_temperature_upper,
        )

        return heat_flux

    time_list = np.arange(0, end_time + time_step, time_step)
    thermal_results = solve_transient_heat_equation(
        (0, x_end),
        (0, total_thickness),
        tooth_width / mesh_size_per_tooth,
        time_list,
        material_properties_at,
        calc_heat_flux,
        is_inside_domain=lambda x, y: is_inside_substrate_domain(x, y, total_thickness),
        is_heat_flux_boundary=lambda point: is_substrate_heat_flux_boundary(
            point, total_thickness
        ),
        initial_temperature=initial_temperature,
    )
    lower_limit = (tooth_count - 2) * tooth_width
    upper_limit = (((2 * tooth_count) - 1) - (tooth_count - 2)) * tooth_width

    # Wall Temperature Analysis
    interpolation_resolution = tooth_width / interpolation_points_per_tooth
    analysis_x = np.arange(
        lower_limit,
        upper_limit + interpolation_resolution / 2,
        interpolation_resolution,
    )
    analysis_y = np.full_like(analysis_x, total_thickness)
    analysis_temperatures = interpolate_temperature_field(
        thermal_results,
        analysis_x,
        analysis_y,
        int(end_time / time_step),
    )

    surface_point_count = round(x_end / interpolation_resolution)
    surface_x = np.linspace(0, x_end, surface_point_count + 1)
    surface_y = np.full_like(surface_x, total_thickness)
    surface_temperatures = interpolate_temperature_field(
        thermal_results,
        surface_x,
        surface_y,
        int(end_time / time_step),
    )

    temperature_differential = float(
        np.nanmax(analysis_temperatures) - np.nanmin(analysis_temperatures)
    )

    results = SubstrateTemperatureResults(
        temperature_differential,
        surface_x,
        surface_temperatures,
        analysis_x,
        thermal_results,
        time_list,
    )

    return results
