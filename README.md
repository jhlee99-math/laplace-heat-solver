# Laplace Heat Solver

**Solving the heat equation on curved domains without time stepping.**

Laplace transform + boundary integral equations + Talbot inversion · MATLAB

<p align="center">
  <img src="docs/figures/flower_neumann.gif" width="580" alt="Heat spreads from the upper bulb of an insulated flower. The color scale resets each frame, with warmer regions shown in orange.">
</p>

**The color scale resets each frame.** Orange marks warmer regions within that frame. [Compare temperatures on a fixed scale](docs/figures/flower_neumann_heat_shared_scale.png).

## Results

| | Flower | Starfish |
| --- | --- | --- |
| Boundary | Neumann · insulated | Dirichlet · absorbing |
| Total heat | Conserved | Decreases |
| Example | About **90%** of the heat remains in the starting bulb at $t\approx0.3$ | Peak temperature **0.58 → 0.0023** from $t=0.01$ to $0.6$ |
| Plots | [Heat fractions and hot-spot path](docs/figures/flower_neumann_metastability.png) | [Fixed-scale heat snapshots](docs/figures/starfish_dirichlet_heat_shared_scale.png) |

## How it works

```math
\begin{cases}
\partial_t u=\Delta u & \text{in }\Omega,\quad t>0,\\
u(0,\cdot)=u_0 & \text{in }\Omega,\\
u=0\ \text{(Dirichlet)}\quad\text{or}\quad \partial_n u=0\ \text{(Neumann)}
& \text{on }\Gamma .
\end{cases}
```

The time Laplace transform gives $(s-\Delta)U=u_0$. With Yukawa volume potential $V_s$ and unknown boundary density $\sigma$, solve

```math
U=
\begin{cases}
V_s+\mathcal D_s\sigma & \text{Dirichlet, double layer},\\
V_s+\mathcal S_s\sigma & \text{Neumann, single layer}.
\end{cases}
\qquad
u(t,x)\approx\Re\sum_k w_k e^{s_k t}U(s_k,x).
```

The boundary condition gives an integral equation for $\sigma$. Talbot inversion obtains $u(t,x)$ by reweighting the same elliptic solutions for output times in a shared contour window.

<img src="docs/figures/laplace_contours.png" width="580" alt="Talbot contours in the complex s plane for different output-time windows.">

## Quick start

```bash
git clone --recurse-submodules https://github.com/fastalgorithms/chunkie.git chunkie
```

Run the chunkie startup script in MATLAB, then return to the project directory. The default run uses the insulated flower.

```matlab
flower = run_starfish_heat;
starfish = run_starfish_heat('scenario', 'starfish_dirichlet');
```

## Documentation

[Boundary integral equations](docs/method.md#1-one-elliptic-problem-per-laplace-node) · [Validation](docs/method.md#3-validation) · [Configuration and figure reproduction](docs/method.md#5-configuration-and-reproduction)
