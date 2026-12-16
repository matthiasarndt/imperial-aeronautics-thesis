import unittest

import numpy as np

from src.gas_dynamics import (
    calc_altitude_properties,
    solve_tpg_shock_conditions,
)
from src.pde import solve_transient_heat_equation
from src.substrate import is_substrate_region


class GasDynamicsTests(unittest.TestCase):
    def test_altitude_and_shock_match_matlab_case_2_values(self) -> None:
        temperature_1, pressure_1 = calc_altitude_properties(20000)
        mach_number_2, temperature_2, pressure_2 = solve_tpg_shock_conditions(
            20000,
            5,
            10,
            progress_interval=100,
        )

        self.assertAlmostEqual(temperature_1, 216.64, places=10)
        self.assertAlmostEqual(pressure_1, 5529.845363425352, places=8)
        np.testing.assert_allclose(
            (mach_number_2, temperature_2, pressure_2),
            (4.000282358869016, 309.5835672118304, 16830.90595115615),
            rtol=1e-10,
        )


class SubstrateGeometryTests(unittest.TestCase):
    def test_substrate_teeth_alternate_with_wall_bands(self) -> None:
        points = np.array(
            [
                [0.0005, 0.10],
                [0.0015, 0.10],
                [0.0025, 0.10],
                [0.0015, 0.05],
            ]
        )

        substrate = is_substrate_region(
            points,
            substrate_thickness=0.07,
            tooth_width=0.001,
            substrate_height=0.14,
        )

        np.testing.assert_array_equal(substrate, [True, False, True, True])


class TransientSolverTests(unittest.TestCase):
    def test_unheated_uniform_domain_stays_at_initial_temperature(self) -> None:
        def material_properties(
            points: np.ndarray,
            temperature: np.ndarray,
        ) -> tuple[np.ndarray, np.ndarray, np.ndarray]:

            return (
                np.ones(len(points)),
                np.ones(len(points)),
                np.ones(len(points)),
            )

        results = solve_transient_heat_equation(
            (0.0, 1.0),
            (0.0, 1.0),
            0.5,
            (0.0, 1.0),
            material_properties,
            lambda wall_temperature, x_position: 0.0,
            initial_temperature=300.0,
        )

        np.testing.assert_allclose(results.temperature, 300.0)


if __name__ == "__main__":
    unittest.main()
