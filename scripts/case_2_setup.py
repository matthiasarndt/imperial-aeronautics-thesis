from src.gas_dynamics import (
    calc_altitude_properties,
    solve_tpg_shock_conditions,
)

CASE_2_SETTINGS = {
    "altitude": 20000,
    "mach_number_1": 5,
    "wedge_angle": 10,
    "substrate_thickness": 0.07,
    "tooth_thickness": 0.07,
    "wall_thickness": 0.001,
    "substrate_conductivity": 350,
    "wall_conductivity": 0.1,
    "surface_emissivity": 0,
    "wall_specific_heat": 250,
    "substrate_specific_heat": 1100,
    "time_step": 100,
    "initial_temperature": 300.0,
    "mesh_size_per_tooth": 3,
    "interpolation_points_per_tooth": 100,
    "tooth_count": 5,
    "iteration_count": 5,
    "step_count": 5,
    "reference_temperature_lower": 10,
    "reference_temperature_upper": 5000,
}


def calc_case_2_flow_conditions(
    wedge_angle: float | None = None,
) -> dict[str, float]:
    """Calculate freestream and post shock conditions for Case 2."""

    altitude = CASE_2_SETTINGS["altitude"]
    if wedge_angle is None:
        wedge_angle = CASE_2_SETTINGS["wedge_angle"]
    print("Calculating Freestream Conditions...")
    temperature_1, _ = calc_altitude_properties(altitude)
    mach_number_2, temperature_2, pressure_2 = solve_tpg_shock_conditions(
        altitude,
        CASE_2_SETTINGS["mach_number_1"],
        wedge_angle,
    )
    print(
        f"Freestream Temperature: {temperature_1:.2f} K; "
        f"Post-Shock Mach: {mach_number_2:.2f}; "
        f"Post-Shock Temperature: {temperature_2:.2f} K; "
        f"Post-Shock Pressure: {pressure_2:.2f} Pa"
    )
    flow_conditions = {
        "temperature_1": temperature_1,
        "mach_number_2": mach_number_2,
        "temperature_2": temperature_2,
        "pressure_2": pressure_2,
    }

    return flow_conditions


def main() -> None:
    """Calculate and display the Case 2 flow conditions."""

    calc_case_2_flow_conditions()


if __name__ == "__main__":
    main()
