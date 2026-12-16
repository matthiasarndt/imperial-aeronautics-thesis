from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
from matplotlib.animation import FuncAnimation, PillowWriter
from matplotlib.artist import Artist
from matplotlib.patches import Rectangle
from matplotlib.tri import Triangulation

from src.pde import ThermalResults


def save_temperature_animation(
    thermal_results: ThermalResults,
    times: np.ndarray,
    output_path: str | Path,
    frames_per_second: int = 5,
) -> None:
    """Save an animation of the temperature field over the supplied time steps."""

    vertex_count = thermal_results.mesh.nvertices
    points = thermal_results.mesh.p.transpose()
    triangles = thermal_results.mesh.t.transpose()
    triangulation = Triangulation(points[:, 0], points[:, 1], triangles)
    temperatures = thermal_results.temperature[:vertex_count, :]
    if temperatures.shape[1] != len(times):
        raise ValueError("The number of time values must match the temperature data.")
    if len(times) == 0 or frames_per_second <= 0:
        raise ValueError("Animation requires time values and a positive frame rate.")

    minimum_temperature = float(np.nanmin(temperatures))
    maximum_temperature = float(np.nanmax(temperatures))

    figure, axes = plt.subplots()
    temperature_plot = axes.tripcolor(
        triangulation,
        temperatures[:, 0],
        shading="gouraud",
        vmin=minimum_temperature,
        vmax=maximum_temperature,
        cmap="hot",
    )
    figure.colorbar(temperature_plot, ax=axes, label="Temperature (K)")
    axes.set_xlabel("Spanwise Position (m)")
    axes.set_ylabel("Wall-Normal Position (m)")
    axes.set_aspect("equal")

    def update_frame(frame: int) -> tuple[Artist, ...]:
        """Update the temperature field displayed for one animation frame."""

        temperature_plot.set_array(temperatures[:, frame])
        axes.set_title(f"Temperature Distribution at t = {times[frame]:g} s")
        artists = (temperature_plot,)

        return artists

    animation = FuncAnimation(
        figure,
        update_frame,
        frames=len(times),
        interval=1000 / frames_per_second,
        blit=False,
    )
    try:
        animation.save(output_path, writer=PillowWriter(fps=frames_per_second))
    finally:
        plt.close(figure)


def plot_temperature_profile(
    x: np.ndarray,
    temperatures: np.ndarray,
    x_label: str,
    title: str,
    output_path: str | Path | None = None,
    y_label: str = "Surface Temperature (K)",
) -> None:
    """Plot a temperature profile and optionally save it to an image file."""

    figure, axes = plt.subplots()
    axes.plot(x, temperatures)
    axes.set_xlabel(x_label)
    axes.set_ylabel(y_label)
    axes.set_title(title)
    figure.tight_layout()
    if output_path is not None:
        figure.savefig(output_path, dpi=300, bbox_inches="tight")


def plot_flat_wall_geometry(
    x_end: float,
    titanium_layer_height: float,
    wall_height: float,
    material_boundary_width: float,
    output_path: str | Path | None = None,
) -> None:
    """Plot the titanium reservoir and alternating flat wall materials."""

    figure, axes = plt.subplots()
    axes.add_patch(
        Rectangle(
            (0, 0),
            x_end,
            titanium_layer_height,
            facecolor="lightgrey",
            edgecolor="black",
        )
    )
    axes.text(
        x_end / 2,
        titanium_layer_height / 2,
        "Face 1: Ti-6Al-4V",
        ha="center",
        va="center",
    )
    material_count = round(x_end / material_boundary_width)
    for material_index in range(material_count):
        x_start = material_index * material_boundary_width
        is_low_conductivity = material_index % 2 == 0
        material_name = (
            "Low conductivity" if is_low_conductivity else "High conductivity"
        )
        face_number = material_index + 2
        axes.add_patch(
            Rectangle(
                (x_start, titanium_layer_height),
                material_boundary_width,
                wall_height - titanium_layer_height,
                facecolor="lightsteelblue" if is_low_conductivity else "navajowhite",
                edgecolor="black",
            )
        )
        axes.text(
            x_start + material_boundary_width / 2,
            (wall_height + titanium_layer_height) / 2,
            f"Face {face_number}\n{material_name}",
            ha="center",
            va="center",
            rotation=90,
            fontsize=7,
        )
        axes.text(
            x_start + material_boundary_width / 2,
            wall_height + (wall_height - titanium_layer_height) * 0.06,
            f"Edge {42 + material_index}",
            ha="center",
            va="bottom",
            fontsize=6,
        )

    axes.set_xlim(0, x_end)
    axes.set_ylim(0, wall_height * 1.15)
    axes.set_xlabel("Spanwise Position (m)")
    axes.set_ylabel("Wall-Normal Position (m)")
    axes.set_title("Flat Wall Geometry with Material Faces and Surface Edges")
    axes.set_aspect("equal")
    figure.tight_layout()
    if output_path is not None:
        figure.savefig(output_path, dpi=300, bbox_inches="tight")


def plot_temperature_mesh(
    thermal_results: ThermalResults,
    output_path: str | Path | None = None,
) -> None:
    """Plot the triangular mesh used by the thermal model."""

    figure, axes = plt.subplots()
    axes.triplot(
        thermal_results.mesh.p[0],
        thermal_results.mesh.p[1],
        thermal_results.mesh.t.transpose(),
        color="black",
        linewidth=0.4,
    )
    axes.set_xlabel("Spanwise Position (m)")
    axes.set_ylabel("Wall-Normal Position (m)")
    axes.set_title("Mesh with Quadratic Triangular Elements")
    axes.set_aspect("equal")
    figure.tight_layout()
    if output_path is not None:
        figure.savefig(output_path, dpi=300, bbox_inches="tight")


def plot_temperature_field(
    thermal_results: ThermalResults,
    target_step: int,
    x_limits: tuple[float, float] | None = None,
    y_limits: tuple[float, float] | None = None,
    output_path: str | Path | None = None,
) -> None:
    """Plot the temperature field at the requested time step."""

    vertex_count = thermal_results.mesh.nvertices
    points = thermal_results.mesh.p
    triangles = thermal_results.mesh.t.transpose()
    temperatures = thermal_results.temperature[:vertex_count, target_step]
    figure, axes = plt.subplots()
    temperature_plot = axes.tripcolor(
        Triangulation(points[0], points[1], triangles),
        temperatures,
        shading="gouraud",
        cmap="turbo",
    )
    figure.colorbar(temperature_plot, ax=axes, label="Temperature (K)")
    axes.set_xlabel("Spanwise Position (m)")
    axes.set_ylabel("Wall-Normal Position (m)")
    if x_limits is not None:
        axes.set_xlim(x_limits)
    if y_limits is not None:
        axes.set_ylim(y_limits)
    axes.set_title("Temperature Field")
    axes.set_aspect("equal")
    figure.tight_layout()
    if output_path is not None:
        figure.savefig(output_path, dpi=300, bbox_inches="tight")
