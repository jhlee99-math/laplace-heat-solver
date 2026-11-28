"""Regenerate the two *method* figures in docs/figures/ (no MATLAB needed).

    laplace_contours.png    Talbot contours of the 'accurate' preset in the s-plane
    talbot_convergence.png  Talbot error vs node count N

Both use the same Talbot / Bromwich formulas as +starfishheat/build_*_contour.m
on the starfish Dirichlet problem. Each resolvent (s - Laplacian) U = u0 is
solved with a 5-point finite-difference Laplacian instead of chunkie's boundary
integral equation; the reference is expm_multiply on the same operator.
The physics figures come from the MATLAB solver itself:
    run_starfish_heat('export_dir', 'docs/figures')

    pip install numpy scipy matplotlib
    python docs/make_figures.py
"""

from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
import scipy.sparse as sp
import scipy.sparse.linalg as spla
from matplotlib.path import Path as PolyPath

OUT_DIR = Path(__file__).resolve().parent / "figures"

# --- Problem setup (mirrors build_default_config.m / run_starfish_heat.m) ----
NUM_ARMS, AMPLITUDE = 5, 0.25
TIMES = np.array([0.01, 0.03, 0.07, 0.15, 0.30, 0.60])
TALBOT_NODES = dict(t1=0.05, t2=0.20, small=64, mid=48, large=32)   # 'accurate'
HYBRID = dict(cutoff=0.05, gamma=0.6, width=80.0, num_nodes=41)     # 'fast'
FD_POINTS = 181                                                     # FD grid per side


def initial_field(x, y):
    return np.exp(-18 * ((x - 0.20) ** 2 + (y + 0.05) ** 2))


def starfish(theta):
    r = 1 + AMPLITUDE * np.cos(NUM_ARMS * theta)
    return r * np.cos(theta), r * np.sin(theta)


# --- Look: reference palette (light surface) --------------------------------
SURFACE = "#fcfcfb"
INK, INK_2, MUTED = "#0b0b0b", "#52514e", "#898781"
GRID, AXIS = "#e1e0d9", "#c3c2b7"
SERIES = ["#2a78d6", "#eb6834", "#1baf7a", "#eda100", "#e87ba4", "#008300", "#6250d6", "#e34948"]

plt.rcParams.update({
    "font.family": ["Helvetica Neue", "Helvetica", "Arial", "DejaVu Sans"],
    "font.size": 10,
    "figure.facecolor": SURFACE, "axes.facecolor": SURFACE, "savefig.facecolor": SURFACE,
    "axes.edgecolor": AXIS, "axes.labelcolor": INK_2, "axes.titlecolor": INK,
    "axes.titlesize": 11, "axes.titleweight": "bold",
    "axes.spines.top": False, "axes.spines.right": False,
    "axes.grid": True, "grid.color": GRID, "grid.linewidth": 0.6,
    "xtick.color": MUTED, "ytick.color": MUTED,
    "xtick.labelcolor": INK_2, "ytick.labelcolor": INK_2,
    "legend.frameon": False, "legend.labelcolor": INK_2,
    "lines.linewidth": 2.0, "savefig.dpi": 200, "savefig.bbox": "tight",
})


# --- Contours (ports of build_talbot_contour.m / build_bromwich_contour.m) ---
def talbot_node_count(t):
    if t <= TALBOT_NODES["t1"]:
        return TALBOT_NODES["small"]
    if t <= TALBOT_NODES["t2"]:
        return TALBOT_NODES["mid"]
    return TALBOT_NODES["large"]


def talbot_contour(t, n):
    a, b, c0, d = 0.5017, 0.6407, 0.6122, 0.2645
    dtheta = 2 * np.pi / n
    theta = -np.pi + (np.arange(1, n + 1) - 0.5) * dtheta
    bt = b * theta
    z = a * theta / np.tan(bt) - c0 + 1j * d * theta
    dz = a * (1 / np.tan(bt) - bt / np.sin(bt) ** 2) + 1j * d
    nodes = (n / t) * z
    weights = dtheta / (2j * np.pi) * (n / t) * dz
    return nodes, weights


def bromwich_contour(gamma, width, n):
    omega = np.linspace(-width, width, n)
    weights = np.full(n, (omega[1] - omega[0]) / (2 * np.pi))
    weights[[0, -1]] *= 0.5
    return gamma + 1j * omega, weights


# --- Finite-difference stand-in for solve_resolvent_sample.m ----------------
class FDStarfish:
    def __init__(self, n):
        self.x = np.linspace(-1.3, 1.3, n)
        self.h = self.x[1] - self.x[0]
        self.X, self.Y = np.meshgrid(self.x, self.x)

        theta = np.linspace(0, 2 * np.pi, 2000, endpoint=False)
        outline = PolyPath(np.column_stack(starfish(theta)))
        pts = np.column_stack([self.X.ravel(), self.Y.ravel()])
        self.mask = outline.contains_points(pts).reshape(self.X.shape)

        index = -np.ones(self.mask.shape, dtype=int)
        index[self.mask] = np.arange(self.mask.sum())
        rows, cols = np.nonzero(self.mask)
        me = index[rows, cols]
        i_list, j_list, v_list = [me], [me], [np.full(me.size, -4.0)]
        for dr, dc in [(1, 0), (-1, 0), (0, 1), (0, -1)]:
            nb = index[rows + dr, cols + dc]
            keep = nb >= 0                     # outside neighbours are Dirichlet zeros
            i_list.append(me[keep]); j_list.append(nb[keep]); v_list.append(np.ones(keep.sum()))
        size = me.size
        self.lap = sp.csc_matrix((np.concatenate(v_list), (np.concatenate(i_list),
                                 np.concatenate(j_list))), shape=(size, size)) / self.h ** 2
        self.u0 = initial_field(self.X[self.mask], self.Y[self.mask])
        self.eye = sp.identity(size, format="csc")
        self._cache = {}

    def resolvent(self, s):
        key = complex(np.round(s, 12))
        if key not in self._cache:
            self._cache[key] = spla.spsolve(s * self.eye - self.lap, self.u0.astype(complex))
        return self._cache[key]

    def invert(self, nodes, weights, t):
        # Real operator => U(conj s) = conj U(s); solve only Im(s) >= 0 half.
        total = np.zeros(self.u0.size, dtype=complex)
        for s, w in zip(nodes, weights):
            U = self.resolvent(s) if s.imag >= 0 else np.conj(self.resolvent(np.conj(s)))
            total += w * np.exp(s * t) * U
        return total.real

    def exact(self, t):
        return spla.expm_multiply(self.lap * t, self.u0)



# --- Figures ----------------------------------------------------------------
def fig_contours(fd):
    fig, ax = plt.subplots(figsize=(8, 5.2))
    eig = -spla.eigsh(-fd.lap, k=12, sigma=0, which="LM", return_eigenvectors=False)
    ax.scatter(eig, np.zeros_like(eig), marker="|", s=160, color=MUTED, zorder=4,
               label=r"spectrum of $\Delta$  ($-\lambda_k$)")
    for i, t in enumerate(TIMES):
        nodes, _ = talbot_contour(t, talbot_node_count(t))
        order = np.argsort(nodes.imag)
        ax.plot(nodes.real[order], nodes.imag[order], color=SERIES[i], lw=1.6,
                label=f"Talbot, t = {t:g}  (N = {nodes.size})")
        ax.scatter(nodes.real, nodes.imag, s=9, color=SERIES[i], lw=0)
    b_nodes, _ = bromwich_contour(HYBRID["gamma"], HYBRID["width"], HYBRID["num_nodes"])
    ax.plot(b_nodes.real, b_nodes.imag, color=INK, lw=1.4, ls="--",
            label=f"truncated Bromwich line, hybrid mode (N = {b_nodes.size})")
    ax.set_xscale("symlog", linthresh=10); ax.set_yscale("symlog", linthresh=10)
    ax.axhline(0, color=AXIS, lw=0.8, zorder=0); ax.axvline(0, color=AXIS, lw=0.8, zorder=0)
    ax.set_xlabel(r"Re $s$  (symlog)"); ax.set_ylabel(r"Im $s$  (symlog)")
    ax.set_title("Laplace inversion contours in the s-plane")
    ax.legend(loc="center left", bbox_to_anchor=(1.01, 0.5), fontsize=9)
    fig.savefig(OUT_DIR / "laplace_contours.png")
    plt.close(fig)
    return eig


def fig_convergence(fd):
    check_times = [0.01, 0.07, 0.30]
    node_counts = np.arange(8, 65, 8)
    fig, ax = plt.subplots(figsize=(7, 4.2))
    for i, t in enumerate(check_times):
        ref = fd.exact(t)
        errors = [np.linalg.norm(fd.invert(*talbot_contour(t, n), t) - ref) / np.linalg.norm(ref)
                  for n in node_counts]
        ax.semilogy(node_counts, errors, "-o", ms=5, color=SERIES[i], label=f"t = {t:g}")
    ax.set_xlabel("Talbot nodes N"); ax.set_ylabel(r"relative $L^2$ error vs expm")
    ax.set_title("Talbot error vs N: geometric convergence, then a rounding floor")
    ax.legend(loc="upper right")
    fig.savefig(OUT_DIR / "talbot_convergence.png")
    plt.close(fig)


def main():
    OUT_DIR.mkdir(parents=True, exist_ok=True)
    fd = FDStarfish(FD_POINTS)
    print(f"FD unknowns: {fd.u0.size}")

    fig_contours(fd)
    fig_convergence(fd)
    print(f"Wrote figures to {OUT_DIR}")


if __name__ == "__main__":
    main()
