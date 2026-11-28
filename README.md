# Laplace Heat Solver

**Solving the heat equation on curved domains without time stepping.**

<sub>MATLAB · Boundary integral equations · Talbot inversion</sub>

<p align="center">
  <img src="docs/figures/flower_neumann.gif" width="580" alt="Heat starts in the top bulb of an insulated flower, then spreads through the narrow necks. Orange marks the warmer regions within each frame.">
</p>

| Time steps | Resolvent solves | Relative error in the final mean |
| :---: | :---: | :---: |
| **0** | **84** | **≈ 10⁻⁴** |

<sub>Reference Neumann flower run with 40 output times. The final mean is compared with the conserved mean from the initial heat. The GIF rescales the colors per frame to show the spatial pattern.</sub>

## How it works

The time Laplace transform turns heat evolution into a family of elliptic problems indexed by the complex parameter $s$.

```math
(s-\Delta) U(s,\cdot)=u_0 \quad \text{in }\Omega.
```

The solver evaluates each resolvent with boundary integral equations and recovers the temperature at a requested time by Talbot inversion. Output times in the same window reuse the same resolvents. [Mathematical formulation and contour quadrature](docs/method.md)

## Numerical experiments

### Neumann boundary · Insulated flower

Narrow necks slow the exchange of heat between bulbs. Around 90% remains in the starting bulb at $t\approx 0.3$. The hottest point eventually moves toward the outer tip of that bulb.

![Computed hot-spot path and regional heat fractions for the insulated flower](docs/figures/flower_neumann_metastability.png)

[Flower snapshots on a common temperature scale](docs/figures/flower_neumann_heat_shared_scale.png)

### Dirichlet boundary · Absorbing starfish

Heat leaves through the absorbing boundary. At late times, the first Dirichlet eigenmode controls the shape and exponential decay. The snapshots share one temperature scale so the loss of heat is visible directly.

![Selected heat solution times for the absorbing starfish on one shared temperature scale](docs/figures/starfish_dirichlet_heat_shared_scale.png)

## Quick start

Clone [chunkie](https://github.com/fastalgorithms/chunkie) into the project directory.

```bash
git clone --recurse-submodules https://github.com/fastalgorithms/chunkie.git chunkie
```

Run `startup.m` in the `chunkie` directory. Return to the project directory in MATLAB and select a boundary condition through a scenario.

```matlab
results = run_starfish_heat;  % insulated flower
dirichlet = run_starfish_heat('scenario', 'starfish_dirichlet');
```

The returned structure contains the computed temperature fields, grid and output times. Matching resolvent samples are reused from `cache/`.

- [Laplace-domain method](docs/method.md#1-one-elliptic-problem-per-laplace-node)
- [Numerical validation](docs/method.md#3-validation)
- [Configuration and figure reproduction](docs/method.md#5-configuration-and-reproduction)
