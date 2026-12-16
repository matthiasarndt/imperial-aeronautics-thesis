from functools import partial
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np

from scripts.case_2_setup import (
    CASE_2_SETTINGS,
    calc_case_2_flow_conditions,
)
from src.pde import interpolate_temperature_field
from src.substrate import (
    calc_substrate_temperature_variance,
    calc_substrate_thermal_properties,
)
from src.visualisation import (
    plot_temperature_profile,
    save_temperature_animation,
)


def run_transient(
    start_time: int = 5000,
    end_time: int = 10000,
    time_variance_tooth_width: float = 0.01,
    temperature_animation_path: str | Path = "case2_temperature.gif",
    plot_output_directory: str | Path = ".",
    sweep_interval: int = 100,
) -> np.ndarray:
    """Run one substrate simulation and analyse temperature variation over time."""

    settings = CASE_2_SETTINGS
    time_step = settings["time_step"]

    plot_output_directory = Path(plot_output_directory)
    plot_output_directory.mkdir(parents=True, exist_ok=True)
    flow_conditions = calc_case_2_flow_conditions()
    material_properties_at = partial(
        calc_substrate_thermal_properties,
        substrate_thickness=settings["substrate_thickness"],
        tooth_thickness=settings["tooth_thickness"],
        tooth_width=time_variance_tooth_width,
        substrate_conductivity=settings["substrate_conductivity"],
        wall_conductivity=settings["wall_conductivity"],
        wall_specific_heat=settings["wall_specific_heat"],
        substrate_specific_heat=settings["substrate_specific_heat"],
    )

    print("Starting Transient Simulation")

    results = calc_substrate_temperature_variance(
        settings["substrate_thickness"],
        settings["tooth_thickness"],
        settings["wall_thickness"],
        settings["substrate_conductivity"],
        settings["wall_conductivity"],
        settings["surface_emissivity"],
        settings["wall_specific_heat"],
        settings["substrate_specific_heat"],
        time_variance_tooth_width,
        material_properties_at,
        flow_conditions["temperature_1"],
        flow_conditions["mach_number_2"],
        flow_conditions["temperature_2"],
        flow_conditions["pressure_2"],
        end_time=end_time,
        time_step=time_step,
        initial_temperature=settings["initial_temperature"],
        mesh_size_per_tooth=settings["mesh_size_per_tooth"],
        interpolation_points_per_tooth=(settings["interpolation_points_per_tooth"]),
        tooth_count=settings["tooth_count"],
        iteration_count=settings["iteration_count"],
        step_count=settings["step_count"],
        reference_temperature_lower=settings["reference_temperature_lower"],
        reference_temperature_upper=settings["reference_temperature_upper"],
    )

    times = np.arange(start_time, end_time + 1, sweep_interval)
    total_thickness = (
        settings["tooth_thickness"]
        + settings["substrate_thickness"]
        + settings["wall_thickness"]
    )
    analysis_y = np.full_like(results.analysis_x, total_thickness)
    time_temperature_difference_plot = np.zeros((len(times), 2))
    time_temperature_difference_plot[:, 0] = times
    print(f"Heating Time Variance Cases: {len(times)}")

    for row, time in enumerate(times):
        time_index = round(time / time_step)
        wall_temperatures = interpolate_temperature_field(
            results.thermal_results,
            results.analysis_x,
            analysis_y,
            time_index,
        )
        temperature_difference = float(
            np.nanmax(wall_temperatures) - np.nanmin(wall_temperatures)
        )
        time_temperature_difference_plot[row, 1] = temperature_difference
        print(
            f"Heating Time: {time:g} s; "
            f"Surface Temperature Variation: {temperature_difference:.2f} K"
        )

    print(f"Heating Time Variance Results:\n{time_temperature_difference_plot}")
    plot_temperature_profile(
        results.surface_x,
        results.surface_temperatures,
        "Spanwise Position (m)",
        "Substrate Surface Temperature Profile",
        plot_output_directory / "case2_time_surface_temperature.png",
    )
    plot_temperature_profile(
        time_temperature_difference_plot[:, 0],
        time_temperature_difference_plot[:, 1],
        "Heating Time (s)",
        "Surface Temperature Variation with Heating Time",
        plot_output_directory / "case2_time_variance.png",
        y_label="Surface Temperature Variation (K)",
    )
    save_temperature_animation(
        results.thermal_results,
        results.times,
        temperature_animation_path,
    )
    print(f"Temperature Field Animation Saved To: {temperature_animation_path}.")

    return time_temperature_difference_plot


def main() -> None:
    """Run the heating time variance analysis and display its plots."""

    run_transient()
    plt.show()


if __name__ == "__main__":
    main()
