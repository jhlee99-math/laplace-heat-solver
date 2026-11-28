# Method

[Back to the README](../README.md)

## Why solve in the Laplace domain?

A time-marching scheme must advance through intermediate states to reach a later output time. This solver starts from the initial temperature and solves a set of elliptic problems in the Laplace domain. It combines those solutions to recover the temperature directly at a requested time. Within a time window, new output times need only a different combination of the same resolvent samples.

On a smooth planar domain $\Omega$ with boundary $\Gamma$, the temperature solves

```math
\begin{aligned}
\partial_t u(t,x)&=\Delta u(t,x), && t>0,\quad x\in\Omega,\\
u(0,x)&=u_0(x), && x\in\Omega.
\end{aligned}
```

Each run uses **one** homogeneous boundary condition. The absorbing Dirichlet wall fixes $u$ to zero on $\Gamma$. The insulated Neumann wall fixes the outward normal derivative $\partial_n u$ to zero there.

## 1. One elliptic problem per Laplace node

For $\Re s>0$, the time Laplace transform satisfies

```math
U(s,x)=\int_0^\infty e^{-st}u(t,x)\,dt,\qquad
(s-\Delta)U=u_0\quad\text{in }\Omega.
```

The contour evaluates the analytic continuation of this resolvent. With $n$ pointing outward and $\kappa=\sqrt{s}$ on the principal branch, define the Yukawa kernel and a particular solution by

```math
G_s(x,y)=\frac{K_0\bigl(\kappa\lvert x-y\rvert\bigr)}{2\pi},
\qquad
V_s(x)=\int_B G_s(x,y)\,\widetilde u_0(y)\,dy.
```

In the default volume quadrature, $B$ is the bounding box of $\Omega$ and $\widetilde u_0$ is a smooth extension of $u_0$ to $B$. The interior-support option uses $B=\Omega$ and $\widetilde u_0=u_0$.

### Dirichlet · absorbing wall

The condition $\left.u\right\rvert_\Gamma=0$ gives $\left.U\right\rvert_\Gamma=0$. Use the double-layer representation

```math
U=V_s+\mathcal D_s\sigma,\qquad
(\mathcal D_s\sigma)(x)=\int_\Gamma \partial_{n_y}G_s(x,y)\,\sigma(y)\,dS_y.
```

The interior Dirichlet trace of $\mathcal D_s$ is $-\tfrac12 I+K_s$, with $K_s$ the boundary double-layer operator. The density solves

```math
\left(-\tfrac12 I+K_s\right)\sigma=-\left.V_s\right\rvert_\Gamma.
```

### Neumann · insulated wall

The condition $\left.\partial_n u\right\rvert_\Gamma=0$ gives $\left.\partial_n U\right\rvert_\Gamma=0$. Use the single-layer representation

```math
U=V_s+\mathcal S_s\sigma,\qquad
(\mathcal S_s\sigma)(x)=\int_\Gamma G_s(x,y)\,\sigma(y)\,dS_y.
```

The interior outward normal derivative trace of $\mathcal S_s$ is $\tfrac12 I+K_s'$, with $K_s'$ the boundary operator with kernel $\partial_{n_x}G_s(x,y)$. The density solves

```math
\left(\tfrac12 I+K_s'\right)\sigma=-\left.\partial_n V_s\right\rvert_\Gamma.
```

Both equations are second kind. The solver discretizes them with chunkie using Helmholtz wavenumber $i\kappa$. The manufactured test uses an exterior Yukawa source to check the Neumann formulation. [Resolvent implementation](../+starfishheat/solve_resolvent_sample.m)

- **Volume quadrature.** The solver drops negligible midpoint cells in the box. It regularizes coincident source-target distances at $r_{\mathrm{eff}}=h\exp((\log(1/2)-3+\pi/2)/2)\approx0.346h$, from the cell average of the logarithmic singularity on a square of side $h$. [Volume quadrature implementation](../+starfishheat/build_volume_quadrature.m)
- **Flower geometry.** The boundary is the zero level set of a soft-min union of signed distances for the core disk, bulb disks and neck capsules. The code traces the level set, resamples it by arclength and fits a filtered Fourier series. [Boundary construction](../+starfishheat/build_flower_boundary.m)

## 2. Talbot inversion, one contour per time window

The contour nodes $s_k$ and quadrature weights $w_k$ recover the temperature by the inverse Laplace transform.

```math
u(t,x)\approx\Re\sum_k w_k\,e^{s_k t}\,U(s_k,x).
```

- **Windows.** The default groups output times into windows $[t_{\max}/3,t_{\max}]$. Each window shares one contour built for its largest output time.
- **Conjugate symmetry.** The initial temperature is real, so $U(\bar s)=\overline{U(s)}$ and the solver evaluates only the upper half of each contour.
- **Solve counts.** The reference flower run computes 84 resolvent nodes for 40 output times. The starfish run computes 38 for six output times. These counts describe the work of the inversion on the two example runs.

![Talbot contours for the output-time windows](figures/laplace_contours.png)

## 3. Validation

![Talbot inversion error as a function of the contour node count](figures/talbot_convergence.png)

This experiment uses a finite-difference resolvent to isolate the Talbot inversion error. Error decreases geometrically to a rounding floor of about $10^{-13}$ near $N\approx24$, then grows again.

| Check | Observed result |
| --- | --- |
| Neumann final mean vs. the spatial average of the initial temperature | 3.08319e-2 vs. 3.08289e-2 (relative difference ≈ 1e-4) |
| Neumann manufactured solution | Error of about 1e-11 |
| Maximum principle, `max(diff(max u))` | ≤ 2e-16 |
| Boundary-equation residual | ≤ 2e-14 |
| Dirichlet starfish, maximum temperature at `t = 0.6` | 2.309e-3 with the fast preset vs. 2.308e-3 with Talbot nodes 96/64/48 |

The optional `hybrid` and `bromwich` modes reuse one truncated Bromwich line for all large times. The resolvent decays like $1/s$ along the line, so the integral is sensitive to the truncation width. In the tested configuration, the 41-node line of width 80 produced 12–31% error for $t>0.05$. The default `talbot_windowed` mode uses contours scaled to the requested time range.

## 4. Geometry and observed decay

For the absorbing starfish $r=1+0.25\cos(5\theta)$, the first Dirichlet eigenvalue is about $7.5$ and the spectral gap is about $10.6$. The first mode dominates the example by $t\approx0.2$. The insulated flower conserves heat. Its narrow necks slow exchange between bulbs, and the computed extrema approach the exterior tips during relaxation.

[Neumann approach to the conserved mean](figures/flower_neumann_decay_check.png) · [Dirichlet first-mode decay check](figures/starfish_dirichlet_decay_check.png)

## 5. Configuration and reproduction

| Preset | Boundary `nover` | Plot grid | Volume grid | Talbot nodes (small / mid / large time) |
| --- | :---: | :---: | :---: | :---: |
| `fast` (default) | 0 | 90 | 80 | 32 / 24 / 20 |
| `balanced` | 1 | 120 | 110 | 48 / 32 / 24 |
| `accurate` | 2 | 150 | 140 | 64 / 48 / 32 |

Geometry, initial data and output times are configured in [`build_default_config.m`](../+starfishheat/build_default_config.m) and [`apply_scenario.m`](../+starfishheat/apply_scenario.m). A vector in `geometry.flower.bulb_radius` specifies unequal bulb radii.

Follow the [quick start](../README.md#quick-start) to set up chunkie, then export the heat-solution and decay figures from MATLAB.

```matlab
results = run_starfish_heat('export_dir', 'docs/figures');
starfishheat.export_animation(results, 'docs/figures/flower_neumann.gif');
run_starfish_heat('scenario', 'starfish_dirichlet', 'export_dir', 'docs/figures');
```

Use `'speed_preset', 'accurate'` for a finer discretization. The [Neumann analysis snapshots](figures/flower_neumann_heat_solution.png) and [Dirichlet analysis snapshots](figures/starfish_dirichlet_heat_solution.png) use per-panel color scales to show the spatial pattern at late times.

The [shared-scale figure script](make_shared_scale_figures.py) reads both default `fast` resolvent caches produced by the MATLAB commands above. It reuses their stored boundary integral solutions and the windowed Talbot quadrature to recover the selected output times. Interpolation is used for display. Both figures use the same 0–1 temperature scale.

```bash
python -m pip install numpy scipy matplotlib h5py
python docs/make_shared_scale_figures.py
```

The method figures use the same contour formulas with a finite-difference resolvent. [Figure script](make_figures.py)

```bash
python -m pip install numpy scipy matplotlib
python docs/make_figures.py
```
