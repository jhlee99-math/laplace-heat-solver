"""Render shared-scale heat snapshots from the MATLAB solver's resolvent caches.

Run the fast Neumann and Dirichlet cases in MATLAB to populate cache/, then run
`python docs/make_shared_scale_figures.py` from this repository. The temperatures
come from the saved boundary integral solves, recovered with the same windowed
Talbot quadrature as the MATLAB driver. Only the plot interpolates in space.
"""

import argparse
from pathlib import Path

import contourpy
import h5py
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import LinearSegmentedColormap, Normalize
from matplotlib.path import Path as PlotPath
from scipy.ndimage import distance_transform_edt
from scipy.interpolate import RegularGridInterpolator
import numpy as np

from make_figures import talbot_contour


ROOT = Path(__file__).resolve().parents[1]
TIMES = {
    "flower_neumann": (0.005, 0.05, 2.0, 30.0),
    "starfish_dirichlet": (0.01, 0.03, 0.15, 0.60),
}
TEMPERATURE = Normalize(0, 1, clip=True)
ORANGE = LinearSegmentedColormap.from_list(
    "heat", ["#fcfcfb", "#fff1de", "#ffcb8f", "#fea852", "#f88631", "#ed661c", "#dc5314"]
)


def complex_array(values):
    """Read MATLAB's HDF5 compound representation of complex doubles."""
    return values["real"] + 1j * values["imag"]


def sample_at_times(cache, wanted):
    contour = cache["cfg/contour/talbot"]
    remaining = cache["cfg/time/eval_list"][:].ravel()
    output_times = np.array([remaining[np.argmin(abs(remaining - time))] for time in wanted])
    if not np.allclose(output_times, wanted, rtol=1e-13, atol=0):
        raise ValueError("Requested snapshot time is absent from the cached time grid.")

    cached_nodes = complex_array(cache["resolventCache/s_values"][:]).ravel()
    cached_fields = complex_array(cache["resolventCache/target_values"][:])
    fields = np.empty((len(wanted), cached_fields.shape[1]))
    filled = np.zeros(len(wanted), dtype=bool)
    while remaining.size:
        end = remaining.max()
        start = end / contour["window_ratio"][()].item()
        in_window = (start <= output_times) & (output_times <= end) & ~filled
        if in_window.any():
            if end <= contour["time_threshold_1"][()].item():
                count = int(contour["num_nodes_small_t"][()].item())
            elif end <= contour["time_threshold_2"][()].item():
                count = int(contour["num_nodes_mid_t"][()].item())
            else:
                count = int(contour["num_nodes_large_t"][()].item())
            nodes, weights = talbot_contour(end, count)
            nodes += contour["shift"][()].item()
            mirrored = nodes.imag < 0
            keys = np.where(mirrored, nodes.conj(), nodes)
            differences = abs(keys[:, None] - cached_nodes)
            indices = differences.argmin(axis=1)
            if np.any(differences.min(axis=1) > 1e-13 * np.maximum(1, abs(keys))):
                raise ValueError("A Talbot node did not match the MATLAB cache.")

            samples = cached_fields[indices].copy()
            samples[mirrored] = samples[mirrored].conj()
            quadrature = weights[:, None] * np.exp(nodes[:, None] * output_times[in_window])
            fields[in_window] = (quadrature.T @ samples).real
            filled[in_window] = True
        remaining = remaining[remaining < start]
    if not filled.all():
        raise ValueError("Failed to recover every requested cached snapshot.")
    return fields


def boundary_path(cache, scenario):
    if scenario == "starfish_dirichlet":
        params = cache["cfg/geometry/starfish"]
        theta = np.linspace(0, 2 * np.pi, 1001)
        radius = 1 + params["amplitude"][()].item() * np.cos(
            params["num_arms"][()].item() * (theta + params["angle_offset"][()].item())
        )
        return np.column_stack((radius * np.cos(theta), radius * np.sin(theta)))

    params = cache["cfg/geometry/flower"]
    core, radius, distance, neck, fillet, spacing, offset, count, modes = [
        params[key][()].item() for key in (
            "core_radius", "bulb_radius", "bulb_distance", "neck_width", "fillet",
            "trace_spacing", "angle_offset", "num_bulbs", "num_modes",
        )
    ]
    reach = distance + radius + 4 * fillet
    axis = np.arange(-reach, reach + spacing / 2, spacing)
    x, y = np.meshgrid(axis, axis)
    pieces = [np.hypot(x, y) - core]
    for angle in offset + 2 * np.pi * np.arange(int(count)) / count:
        cx, cy = distance * np.array([np.cos(angle), np.sin(angle)])
        along = np.clip((x * cx + y * cy) / distance**2, 0, 1)
        pieces.extend((np.hypot(x - cx, y - cy) - radius,
                       np.hypot(x - along * cx, y - along * cy) - neck / 2))
    pieces = np.array(pieces)
    minimum = pieces.min(axis=0)
    field = minimum - fillet * np.log(np.exp(-(pieces - minimum) / fillet).sum(axis=0))
    outline = max(contourpy.contour_generator(x=axis, y=axis, z=field).lines(0), key=len)

    # The MATLAB renderer uses a low-pass Fourier approximation of this level set.
    length = np.r_[0, np.linalg.norm(np.diff(outline, axis=0), axis=1).cumsum()]
    sample_count = int(8 * modes)
    position = np.linspace(0, length[-1], sample_count, endpoint=False)
    z = np.interp(position, length, outline[:, 0]) + 1j * np.interp(position, length, outline[:, 1])
    wave = np.fft.fftfreq(sample_count) * sample_count
    coefficients = np.fft.fft(z) * np.exp(-36 * (abs(wave) / modes) ** 8)
    smoothed = np.fft.ifft(np.where(abs(wave) <= modes, coefficients, 0))
    return np.column_stack((np.r_[smoothed.real, smoothed.real[0]],
                            np.r_[smoothed.imag, smoothed.imag[0]]))


def render(cache_path, scenario, out_dir):
    wanted = TIMES[scenario]
    with h5py.File(cache_path) as cache:
        points = cache["targetPoints"][:]
        fields = sample_at_times(cache, wanted)
        outline = boundary_path(cache, scenario)

    x, ix = np.unique(points[:, 0], return_inverse=True)
    y, iy = np.unique(points[:, 1], return_inverse=True)
    mask = np.zeros((len(y), len(x)), dtype=bool)
    mask[iy, ix] = True
    nearest = distance_transform_edt(~mask, return_distances=False, return_indices=True)
    lo, hi = outline.min(axis=0), outline.max(axis=0)
    dx = np.linspace(lo[0], hi[0], 400)
    dy = np.linspace(lo[1], hi[1], 400)
    display_points = np.stack(np.meshgrid(dx, dy)[::-1], axis=-1)
    inside = PlotPath(outline).contains_points(display_points[..., ::-1].reshape(-1, 2)).reshape(400, 400)

    fig, axes = plt.subplots(1, 4, figsize=(9.6, 3.0), facecolor="#fcfcfb")
    fig.subplots_adjust(left=0.03, right=0.97, bottom=0.32, top=0.90, wspace=0.16)
    for axis, time, values in zip(axes, wanted, fields):
        grid = np.zeros(mask.shape)
        grid[iy, ix] = values
        extended = grid[tuple(nearest)] if scenario == "flower_neumann" else grid
        interp = RegularGridInterpolator((y, x), extended, bounds_error=False, fill_value=None)
        display = np.ma.masked_where(~inside, interp(display_points))
        image = axis.imshow(display, extent=[lo[0], hi[0], lo[1], hi[1]], origin="lower",
                            cmap=ORANGE, norm=TEMPERATURE, interpolation="bilinear")
        axis.plot(*outline.T, color="#34302a", linewidth=0.8)
        axis.set_axis_off()
        axis.set_title(f"t = {time:g}", fontsize=12, fontweight="medium", color="#292524", pad=8)
        axis.text(0.5, -0.09, f"peak {max(values):.3g}", transform=axis.transAxes,
                  ha="center", va="top", fontsize=9, color="#57534e")

    color_axis = fig.add_axes([0.28, 0.13, 0.44, 0.04])
    colorbar = fig.colorbar(image, cax=color_axis, orientation="horizontal",
                           ticks=[0, 0.25, 0.5, 0.75, 1])
    colorbar.ax.tick_params(labelsize=9, length=2, colors="#57534e")
    colorbar.outline.set_visible(False)
    colorbar.set_label("Temperature (common scale)", fontsize=10, color="#44403c")

    path = out_dir / f"{scenario}_heat_shared_scale.png"
    fig.savefig(path, dpi=165)
    plt.close(fig)
    print(f"{path}: peaks =", [f"{max(values):.4g}" for values in fields])


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--cache-dir", type=Path, default=ROOT / "cache")
    parser.add_argument("--out-dir", type=Path, default=ROOT / "docs" / "figures")
    args = parser.parse_args()
    args.out_dir.mkdir(parents=True, exist_ok=True)
    for scenario in TIMES:
        render(args.cache_dir / f"heat_v6_{scenario}_fast.mat", scenario, args.out_dir)


if __name__ == "__main__":
    main()
