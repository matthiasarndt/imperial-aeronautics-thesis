from collections.abc import Sequence
from dataclasses import dataclass

import numpy as np
from scipy.sparse.linalg import spsolve
from skfem import (
    Basis,
    BilinearForm,
    ElementTriP2,
    FacetBasis,
    LinearForm,
    MeshTri,
    asm,
)
from skfem.helpers import dot, grad

@dataclass
class ThermalResults:
    mesh: MeshTri
    temperature: np.ndarray

    def get_node_coordinates(self) -> np.ndarray:
        """Return the coordinates of the quadratic mesh nodes."""

        basis = Basis(self.mesh, ElementTriP2())
        node_coordinates = basis.doflocs.transpose()

        return node_coordinates

    def get_triangles(self) -> np.ndarray:
        """Return the vertex indices for each mesh triangle."""

        triangles = self.mesh.t.transpose()

        return triangles


@BilinearForm
def _define_conductivity_form(
    u: object,
    v: object,
    w: object,
) -> object:
    """Define the weak form contribution from thermal conductivity."""

    temperature_gradient = grad(u)
    gradient_product = dot(temperature_gradient, grad(v))
    conductivity_term = w.k * gradient_product

    return conductivity_term


@BilinearForm
def _define_capacity_form(
    u: object,
    v: object,
    w: object,
) -> object:
    """Define the weak form contribution from heat capacity."""

    capacity_term = w.capacity * u * v

    return capacity_term


@LinearForm
def _define_heat_flux_form(
    v: object,
    w: object,
) -> object:
    """Define the weak form contribution from boundary heat flux."""

    heat_flux_term = w.q * v

    return heat_flux_term


def _create_mesh(
    x_limits: tuple[float, float],
    y_limits: tuple[float, float],
    maximum_element_size: float,
    is_inside_domain,
) -> tuple[MeshTri, np.ndarray]:
    """Create the triangular mesh and retain elements inside the domain."""

    # Geometry
    x_count = max(1, int(np.ceil((x_limits[1] - x_limits[0]) / maximum_element_size)))
    y_count = max(1, int(np.ceil((y_limits[1] - y_limits[0]) / maximum_element_size)))
    mesh = MeshTri.init_tensor(
        np.linspace(x_limits[0], x_limits[1], x_count + 1),
        np.linspace(y_limits[0], y_limits[1], y_count + 1),
    )
    initial_centres = mesh.p[:, mesh.t].mean(axis=1).transpose()
    if is_inside_domain is None:
        included = np.ones(len(initial_centres), dtype=bool)
    else:
        included = np.fromiter(
            map(is_inside_domain, initial_centres[:, 0], initial_centres[:, 1]),
            dtype=bool,
            count=len(initial_centres),
        )
    mesh = mesh.restrict(np.flatnonzero(included))
    element_centres = mesh.p[:, mesh.t].mean(axis=1).transpose()

    return mesh, element_centres


def _create_thermal_basis(
    mesh: MeshTri,
    y_limits: tuple[float, float],
    is_heat_flux_boundary,
) -> tuple[Basis, FacetBasis | None]:
    """Create quadratic elements and select the heat-flux boundary facets."""

    # Mesh Generation
    element = ElementTriP2()
    basis = Basis(mesh, element)
    boundary_facets = mesh.boundary_facets()
    edge_centres = mesh.p[:, mesh.facets[:, boundary_facets]].mean(axis=1).transpose()
    if is_heat_flux_boundary is None:
        selected = np.isclose(edge_centres[:, 1], y_limits[1])
    else:
        selected = np.fromiter(
            map(is_heat_flux_boundary, edge_centres),
            dtype=bool,
            count=len(edge_centres),
        )
    flux_facets = boundary_facets[selected]
    flux_basis = (
        FacetBasis(mesh, element, facets=flux_facets) if len(flux_facets) else None
    )

    return basis, flux_basis


def _calculate_element_properties(
    mesh: MeshTri,
    basis: Basis,
    element_centres: np.ndarray,
    previous_temperature: np.ndarray,
    thermal_properties,
    minimum_conductivity: float,
) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Evaluate and prepare material properties for the current time step."""

    # Material Properties
    element_temperature = previous_temperature[basis.element_dofs].mean(axis=0)
    conductivity, density, specific_heat = thermal_properties(
        element_centres, element_temperature
    )
    conductivity = np.broadcast_to(
        np.asarray(conductivity, dtype=float), mesh.nelements
    )
    density = np.broadcast_to(np.asarray(density, dtype=float), mesh.nelements)
    specific_heat = np.broadcast_to(
        np.asarray(specific_heat, dtype=float), mesh.nelements
    )
    conductivity = np.nan_to_num(conductivity, nan=minimum_conductivity)

    return conductivity, density, specific_heat


def _assemble_heat_flux_load(
    basis: Basis,
    flux_basis: FacetBasis | None,
    previous_temperature: np.ndarray,
    heat_flux,
) -> np.ndarray:
    """Assemble heat-flux contributions over the selected boundary."""

    # Boundary Conditions
    load = np.zeros(basis.N)
    if flux_basis is not None:
        wall_temperature = flux_basis.interpolate(previous_temperature).value
        coordinates = flux_basis.global_coordinates().value
        heat_flux_values = np.empty_like(wall_temperature)
        for facet_index in range(heat_flux_values.shape[0]):
            for quadrature_index in range(heat_flux_values.shape[1]):
                heat_flux_values[facet_index, quadrature_index] = heat_flux(
                    wall_temperature[facet_index, quadrature_index],
                    coordinates[0, facet_index, quadrature_index],
                )
        load = asm(_define_heat_flux_form, flux_basis, q=heat_flux_values)

    return load


def _solve_temperature_time_step(
    mesh: MeshTri,
    basis: Basis,
    element_centres: np.ndarray,
    flux_basis: FacetBasis | None,
    previous_temperature: np.ndarray,
    t_step: float,
    thermal_properties,
    heat_flux,
    minimum_conductivity: float,
) -> np.ndarray:
    """Assemble and solve one implicit transient heat-equation time step."""

    # Material Properties
    conductivity, density, specific_heat = _calculate_element_properties(
        mesh,
        basis,
        element_centres,
        previous_temperature,
        thermal_properties,
        minimum_conductivity,
    )

    stiffness = asm(_define_conductivity_form, basis, k=conductivity[:, np.newaxis])
    capacity = asm(
        _define_capacity_form,
        basis,
        capacity=(density * specific_heat)[:, np.newaxis],
    )

    # Boundary Conditions
    load = _assemble_heat_flux_load(
        basis,
        flux_basis,
        previous_temperature,
        heat_flux,
    )

    # Solution
    system = capacity / t_step + stiffness
    right_hand_side = capacity @ previous_temperature / t_step + load
    temperature = spsolve(system, right_hand_side)

    return temperature


def solve_transient_heat_equation(
    x_limits: tuple[float, float],
    y_limits: tuple[float, float],
    maximum_element_size: float,
    t_list: Sequence[float] | np.ndarray,
    thermal_properties,
    heat_flux,
    is_inside_domain=None,
    is_heat_flux_boundary=None,
    initial_temperature: float = 300.0,
    minimum_conductivity: float = 1e-12,
) -> ThermalResults:
    """Solve the transient heat equation over the supplied mesh and time steps."""

    # Geometry
    mesh, element_centres = _create_mesh(
        x_limits,
        y_limits,
        maximum_element_size,
        is_inside_domain,
    )

    # Mesh Generation
    basis, flux_basis = _create_thermal_basis(
        mesh,
        y_limits,
        is_heat_flux_boundary,
    )

    # Initial Conditions and Boundary Conditions
    t_list = np.asarray(t_list, dtype=float)
    temperature = np.full((basis.N, len(t_list)), initial_temperature)

    # Solution
    for time_index in range(1, len(t_list)):
        t_step = t_list[time_index] - t_list[time_index - 1]
        previous_temperature = temperature[:, time_index - 1]
        temperature[:, time_index] = _solve_temperature_time_step(
            mesh,
            basis,
            element_centres,
            flux_basis,
            previous_temperature,
            t_step,
            thermal_properties,
            heat_flux,
            minimum_conductivity,
        )

    thermal_results = ThermalResults(mesh, temperature)

    return thermal_results


def interpolate_temperature_field(
    thermal_results: ThermalResults,
    x: np.ndarray,
    y: np.ndarray,
    target_step: int,
) -> np.ndarray:
    """Interpolate the temperature field at the requested coordinates and time."""

    target_step = int(target_step)
    temperature = thermal_results.temperature[:, target_step]
    basis = Basis(thermal_results.mesh, ElementTriP2())
    interpolator = basis.interpolator(temperature)
    coordinates = np.vstack((x, y))
    wall_temps = interpolator(coordinates)

    return wall_temps
