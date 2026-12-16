from functools import partial
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np

from scripts.case_2_setup import (
    CASE_2_SETTINGS,
    calc_case_2_flow_conditions,
)
from src.substrate import (
    calc_substrate_temperature_variance,
    calc_substrate_thermal_properties,
)
from src.visualisation import plot_temperature_profile


def run_width_variance(
    lower_width: float = 0.001,
    upper_width: float = 0.01,
    width_intervals: int = 50,
    plot_output_directory: str | Path = ".",
) -> np.ndarray:
    """Run the substrate tooth width variance analysis."""

    plot_output_directory = Path(plot_output_directory)
    plot_output_directory.mkdir(parents=True, exist_ok=True)
    flow_conditions = calc_case_2_flow_conditions()
    settings = CASE_2_SETTINGS
    material_properties_at = partial(
        calc_substrate_thermal_properties,
        substrate_thickness=settings["substrate_thickness"],
        tooth_thickness=settings["tooth_thickness"],
        substrate_conductivity=settings["substrate_conductivity"],
        wall_conductivity=settings["wall_conductivity"],
        wall_specific_heat=settings["wall_specific_heat"],
        substrate_specific_heat=settings["substrate_specific_heat"],
    )

    width_temperature_difference_plot = np.zeros((width_intervals + 1, 2))
    print(
        f"Starting Width Variance Sweep: {width_intervals + 1} cases "
        f"from {lower_width:g} m to {upper_width:g} m."
    )

    for row in range(width_intervals + 1):
        width = lower_width + ((upper_width - lower_width) / width_intervals) * row
        width_temperature_difference_plot[row, 0] = width
        results = calc_substrate_temperature_variance(
            settings["substrate_thickness"],
            settings["tooth_thickness"],
            settings["wall_thickness"],
            settings["substrate_conductivity"],
            settings["wall_conductivity"],
            settings["surface_emissivity"],
            settings["wall_specific_heat"],
            settings["substrate_specific_heat"],
            width,
            material_properties_at=partial(
                material_properties_at,
                tooth_width=width,
            ),
            end_time=10000,
            temperature_1=flow_conditions["temperature_1"],
            mach_number_2=flow_conditions["mach_number_2"],
            temperature_2=flow_conditions["temperature_2"],
            pressure_2=flow_conditions["pressure_2"],
            time_step=settings["time_step"],
            initial_temperature=settings["initial_temperature"],
            mesh_size_per_tooth=settings["mesh_size_per_tooth"],
            interpolation_points_per_tooth=(settings["interpolation_points_per_tooth"]),
            tooth_count=settings["tooth_count"],
            iteration_count=settings["iteration_count"],
            step_count=settings["step_count"],
            reference_temperature_lower=(settings["reference_temperature_lower"]),
            reference_temperature_upper=(settings["reference_temperature_upper"]),
        )
        temperature_difference = results.temperature_variation
        if row == width_intervals:
            plot_temperature_profile(
                results.surface_x,
                results.surface_temperatures,
                "Spanwise Position (m)",
                "Substrate Surface Temperature Profile",
                plot_output_directory / "case2_width_surface_temperature.png",
            )
        width_temperature_difference_plot[row, 1] = temperature_difference
        print(
            f"Width Case {row + 1}/{width_intervals + 1}: "
            f"Tooth Width: {width:g} m; "
            f"Temperature Variation: {temperature_difference:.2f} K"
        )

    print("Width Variance Sweep Complete.")
    print(f"Width Variance Results:\n{width_temperature_difference_plot}")
    plot_temperature_profile(
        width_temperature_difference_plot[:, 0],
        width_temperature_difference_plot[:, 1],
        "Tooth Width (m)",
        "Surface Temperature Variation with Tooth Width",
        plot_output_directory / "case2_width_variance.png",
        y_label="Surface Temperature Variation (K)",
    )

    return width_temperature_difference_plot


def main() -> None:
    """Run the width variance analysis and display its results."""

    run_width_variance()
    plt.show()


if __name__ == "__main__":
    main()
