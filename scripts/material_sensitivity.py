from functools import partial

import matplotlib.pyplot as plt
import numpy as np

from src.flat_wall import (
    calc_uniform_wall_with_titanium_reservoir_properties,
    solve_flat_wall_heat_transfer,
)
from src.gas_dynamics import (
    calc_altitude_properties,
    solve_tpg_shock_conditions,
)


def create_baseline_properties() -> dict[str, float]:
    """Create the baseline flow and wall properties for sensitivity sweeps."""

    # Baseline Properties

    return {
        "analysis_time": 1000,
        "x_position": 0.2,
        "wedge_angle": 10,
        "mach_number_1": 5,
        "altitude": 20000,
        "wall_conductivity": 50,
        "wall_specific_heat": 500,
        "wall_density": 5000,
        "wall_emissivity": 0.5,
        "wall_thickness": 0.01,
    }


def calc_freestream_conditions(
    baseline: dict[str, float],
    shock_polar_intervals: int = 50000,
    shock_progress_interval: int = 25,
) -> dict[str, float]:
    """Calculate freestream and post shock conditions from the baseline."""

    # Freestream Conditions
    temperature_1, _ = calc_altitude_properties(baseline["altitude"])
    mach_number_2, temperature_2, pressure_2 = solve_tpg_shock_conditions(
        baseline["altitude"],
        baseline["mach_number_1"],
        baseline["wedge_angle"],
        intervals=shock_polar_intervals,
        progress_interval=shock_progress_interval,
    )

    return {
        "temperature_1": temperature_1,
        "mach_number_2": mach_number_2,
        "temperature_2": temperature_2,
        "pressure_2": pressure_2,
    }


def calc_wall_temperature(
    baseline: dict[str, float],
    flow: dict[str, float],
) -> float:
    """Calculate wall temperature at the baseline streamwise position."""

    reservoir_height = 0.2
    upper_wall_y = reservoir_height + baseline["wall_thickness"]
    material_properties_at = partial(
        calc_uniform_wall_with_titanium_reservoir_properties,
        reservoir_height=reservoir_height,
        wall_conductivity=baseline["wall_conductivity"],
        wall_specific_heat=baseline["wall_specific_heat"],
        wall_density=baseline["wall_density"],
    )

    results = solve_flat_wall_heat_transfer(
        baseline["analysis_time"],
        flow["temperature_1"],
        flow["mach_number_2"],
        flow["temperature_2"],
        flow["pressure_2"],
        baseline["wall_emissivity"],
        (0.0, upper_wall_y),
        upper_wall_y,
        material_properties_at,
        time_step=10,
        maximum_element_size=0.05,
        interpolation_x_start=0.1,
        interpolation_x_stop=0.3,
        interpolation_resolution=0.05,
        iteration_count=5,
        step_count=5,
        reference_temperature_lower=10,
        reference_temperature_upper=5000,
        initial_temperature=300,
        x_domain=(0.1, 1.0),
    )
    wall_temperature = np.interp(
        baseline["x_position"], results.x, results.wall_temperatures
    )

    return wall_temperature


def calc_wall_property_sweep(
    values: np.ndarray,
    property_name: str,
    baseline: dict[str, float],
    flow: dict[str, float],
    property_transform=lambda value: value,
) -> np.ndarray:
    """Calculate wall temperatures for a range of specified property values."""

    results = np.zeros((len(values), 2))
    results[:, 0] = values

    for row, value in enumerate(values):
        print(f"Wall Property Value: {value}")
        properties = baseline.copy()
        properties[property_name] = property_transform(value)
        wall_temperature = calc_wall_temperature(properties, flow)
        results[row, 1] = wall_temperature
        print(f"Wall Temperature: {wall_temperature} K")

    return results


def _plot_sweep(results: np.ndarray) -> None:
    """Plot the wall temperature results for one sensitivity sweep."""

    figure, axes = plt.subplots()
    axes.plot(results[:, 0], results[:, 1])
    axes.set_xlabel("Wall Property Value")
    axes.set_ylabel("Surface Temperature (K)")
    axes.set_title("Wall Temperature Sensitivity")
    figure.tight_layout()


def run_conductivity_variance(
    baseline: dict[str, float],
    flow: dict[str, float],
    calculation_intervals: int = 100,
    lower_power: float = -5,
    upper_power: float = 5,
) -> np.ndarray:
    """Run and plot a sweep of wall thermal conductivity."""

    # Conductivity Variance
    powers = np.linspace(lower_power, upper_power, calculation_intervals + 1)
    results = calc_wall_property_sweep(
        powers,
        "wall_conductivity",
        baseline,
        flow,
        property_transform=lambda power: 10**power,
    )
    _plot_sweep(results)

    return results


def run_conductivity_variance_comparison(
    baseline: dict[str, float],
    flow: dict[str, float],
    calculation_intervals: int = 100,
    lower_power: float = -5,
    upper_power: float = 5,
    target_temperature_difference: float = 100,
) -> np.ndarray:
    """Compare conductivity values that produce the target temperature change."""

    # Conductivity Variance 2
    powers = np.linspace(lower_power, upper_power, calculation_intervals + 1)
    walltemp_vs_conductivity = calc_wall_property_sweep(
        powers,
        "wall_conductivity",
        baseline,
        flow,
        property_transform=lambda power: 10**power,
    )

    conductivity_comparison = np.zeros_like(walltemp_vs_conductivity)
    interpolation_order = np.argsort(walltemp_vs_conductivity[:, 1])
    temperature_values = walltemp_vs_conductivity[interpolation_order, 1]
    power_values = walltemp_vs_conductivity[interpolation_order, 0]

    for row in range(len(walltemp_vs_conductivity)):
        conductivity_1 = walltemp_vs_conductivity[row, 0]
        wall_temperature_1 = walltemp_vs_conductivity[row, 1]
        wall_temperature_2 = wall_temperature_1 - target_temperature_difference
        conductivity_2 = np.interp(
            wall_temperature_2,
            temperature_values,
            power_values,
            left=np.nan,
            right=np.nan,
        )
        conductivity_comparison[row, 0] = 10**conductivity_1
        conductivity_comparison[row, 1] = 10**conductivity_2

    figure, axes = plt.subplots()
    axes.plot(
        conductivity_comparison[:, 1],
        conductivity_comparison[:, 0],
    )
    axes.set_xlabel("Conductivity for Target Temperature Reduction")
    axes.set_ylabel("Original Conductivity")
    axes.set_title("Conductivity Comparison")
    figure.tight_layout()

    return conductivity_comparison


def run_emissivity_variance(
    baseline: dict[str, float],
    flow: dict[str, float],
    calculation_intervals: int = 30,
    lower_emissivity: float = 0,
    upper_emissivity: float = 1,
) -> np.ndarray:
    """Run and plot a sweep of wall surface emissivity."""

    # Emissivity Variance
    values = np.linspace(lower_emissivity, upper_emissivity, calculation_intervals + 1)
    results = calc_wall_property_sweep(values, "wall_emissivity", baseline, flow)
    _plot_sweep(results)

    return results


def run_heat_capacity_variance(
    baseline: dict[str, float],
    flow: dict[str, float],
    calculation_intervals: int = 100,
    lower_capacity: float = 100,
    upper_capacity: float = 5000,
) -> np.ndarray:
    """Run and plot a sweep of wall specific heat capacity."""

    # Heat Capacity Variance
    values = np.linspace(lower_capacity, upper_capacity, calculation_intervals + 1)
    results = calc_wall_property_sweep(values, "wall_specific_heat", baseline, flow)
    _plot_sweep(results)

    return results


def run_thickness_variance(
    baseline: dict[str, float],
    flow: dict[str, float],
    calculation_intervals: int = 100,
    lower_thickness: float = 0.0001,
    upper_thickness: float = 1,
) -> np.ndarray:
    """Run and plot a sweep of wall thickness."""

    # Thickness Variance
    values = np.linspace(lower_thickness, upper_thickness, calculation_intervals + 1)
    results = calc_wall_property_sweep(values, "wall_thickness", baseline, flow)
    _plot_sweep(results)

    return results


def run_density_variance(
    baseline: dict[str, float],
    flow: dict[str, float],
    calculation_intervals: int = 100,
    lower_density: float = 500,
    upper_density: float = 10000,
) -> np.ndarray:
    """Run and plot a sweep of wall density."""

    # Density Variance
    values = np.linspace(lower_density, upper_density, calculation_intervals + 1)
    results = calc_wall_property_sweep(values, "wall_density", baseline, flow)
    _plot_sweep(results)

    return results


def run_sensitivity_analysis(
    shock_polar_intervals: int = 50000,
    shock_progress_interval: int = 25,
) -> None:
    """Run each wall property sensitivity analysis and display its plots."""

    baseline = create_baseline_properties()
    flow = calc_freestream_conditions(
        baseline,
        shock_polar_intervals=shock_polar_intervals,
        shock_progress_interval=shock_progress_interval,
    )

    run_conductivity_variance(baseline, flow)
    run_conductivity_variance_comparison(baseline, flow)
    run_emissivity_variance(baseline, flow)
    run_heat_capacity_variance(baseline, flow)
    run_thickness_variance(baseline, flow)
    run_density_variance(baseline, flow)
    plt.show()


if __name__ == "__main__":
    run_sensitivity_analysis()
