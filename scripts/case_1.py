from functools import partial
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np

from src.flat_wall import (
    calc_flat_wall_thermal_properties,
    solve_flat_wall_heat_transfer,
)
from src.gas_dynamics import (
    calc_altitude_properties,
    solve_tpg_shock_conditions,
)
from src.visualisation import (
    plot_flat_wall_geometry,
    plot_temperature_field,
    plot_temperature_mesh,
    plot_temperature_profile,
    save_temperature_animation,
)


def run_case_1(
    time_step: int = 10,
    end_time: int = 1000,
    maximum_element_size: float = 0.01,
    interpolation_resolution: float = 0.01 / 100,
    centre_position: float = 0.025,
    initial_temperature: float = 300.0,
    iteration_count: int = 5,
    step_count: int = 5,
    reference_temperature_lower: float = 10,
    reference_temperature_upper: float = 5000,
    altitude: float = 20000,
    mach_number_1: float = 5,
    wedge_angle: float = 10,
    surface_emissivity: float = 0.5,
    x_end: float = 0.19,
    y_end: float = 0.25,
    titanium_layer_height: float = 0.2,
    material_boundary_width: float = 0.01,
    low_conductivity: float = 6.3,
    high_conductivity: float = 95.3,
    low_conductivity_density: float = 4500,
    high_conductivity_density: float = 2540,
    low_conductivity_specific_heat: float = 534,
    high_conductivity_specific_heat: float = 930,
    heat_flux_x_position: float = 0.2,
    wall_y_position: float = 0.25,
    interpolation_x_lower: float = 0,
    interpolation_x_upper: float = 0.2,
    temperature_animation_path: str = "case1_temperature.gif",
    plot_output_directory: str | Path = ".",
) -> None:
    """Run the flat wall material comparison and plot its surface temperatures."""

    temperature_1, _ = calc_altitude_properties(altitude)
    mach_number_2, temperature_2, pressure_2 = solve_tpg_shock_conditions(
        altitude,
        mach_number_1,
        wedge_angle,
    )

    material_properties_at = partial(
        calc_flat_wall_thermal_properties,
        titanium_layer_height=titanium_layer_height,
        material_boundary_width=material_boundary_width,
        low_conductivity=low_conductivity,
        high_conductivity=high_conductivity,
        low_conductivity_density=low_conductivity_density,
        high_conductivity_density=high_conductivity_density,
        low_conductivity_specific_heat=low_conductivity_specific_heat,
        high_conductivity_specific_heat=high_conductivity_specific_heat,
    )

    plot_output_directory = Path(plot_output_directory)
    plot_output_directory.mkdir(parents=True, exist_ok=True)

    plot_flat_wall_geometry(
        x_end,
        titanium_layer_height,
        y_end,
        material_boundary_width,
        output_path=plot_output_directory / "case1_geometry.png",
    )
    results = solve_flat_wall_heat_transfer(
        end_time,
        temperature_1,
        mach_number_2,
        temperature_2,
        pressure_2,
        surface_emissivity,
        (0, y_end),
        wall_y_position,
        material_properties_at,
        time_step=time_step,
        maximum_element_size=maximum_element_size,
        interpolation_x_start=interpolation_x_lower,
        interpolation_x_stop=min(interpolation_x_upper, x_end),
        interpolation_resolution=interpolation_resolution,
        iteration_count=iteration_count,
        step_count=step_count,
        reference_temperature_lower=reference_temperature_lower,
        reference_temperature_upper=reference_temperature_upper,
        initial_temperature=initial_temperature,
        x_domain=(0, x_end),
        heat_flux_x_position=heat_flux_x_position,
    )

    plot_temperature_mesh(
        results.thermal_results,
        plot_output_directory / "case1_mesh.png",
    )
    plot_temperature_field(
        results.thermal_results,
        int(end_time / time_step),
        x_limits=(0, x_end),
        y_limits=(0, y_end),
        output_path=plot_output_directory / "case1_temperature_field.png",
    )
    save_temperature_animation(
        results.thermal_results,
        results.times,
        temperature_animation_path,
    )
    plot_temperature_profile(
        results.x,
        results.wall_temperatures,
        "Spanwise Position (m)",
        "Wall Temperature Across the Span",
        plot_output_directory / "case1_surface_temperature.png",
    )

    centre_temperature = np.interp(
        centre_position, results.x, results.wall_temperatures
    )
    print(f"Centre Wall Temperature at {centre_position:g} m: {centre_temperature} K")
    print(f"Temperature Field Animation Saved To: {temperature_animation_path}.")
    plt.show()


if __name__ == "__main__":
    run_case_1()
