# Buoyant Cavity — Natural Convection Validation

OpenFOAM 13 RANS simulation of turbulent natural convection in a differentially
heated tall cavity, validated against the experiments of Betts & Bokhari (2000).

---

## Physics

When one vertical wall is hotter than the other, the fluid adjacent to the hot wall
becomes less dense and rises; the fluid at the cold wall sinks. This creates a
closed recirculating loop driven entirely by buoyancy — no fans, no imposed pressure
gradient. The cavity aspect ratio (height/width = 2180/76 ≈ 29) means the boundary
layers on the hot and cold walls occupy almost the full width, leaving only a small
stratified core in between.

The governing parameter is the Rayleigh number:

```
Ra = g β ΔT H³ / (ν α)
```

where β is the thermal expansion coefficient, ΔT the wall temperature difference,
H the cavity height, ν the kinematic viscosity, and α the thermal diffusivity.
This case runs at **Ra ≈ 8.6 × 10⁵**, in the turbulent regime.

---

## Geometry and mesh

| Parameter | Value |
|---|---|
| Width W | 76 mm |
| Height H | 2180 mm |
| Depth | 520 mm (periodic in z) |
| Aspect ratio H/W | 28.7 |
| Cells | 35 × 150 × 15 (78,750) |
| Mesh type | Structured blockMesh |

The mesh is uniform — no wall-normal grading. Wall functions handle the near-wall
turbulence treatment (see Solver Setup).

---

## Boundary conditions

| Boundary | T | U | Notes |
|---|---|---|---|
| Hot wall (x = 0) | 307.75 K (34.6 °C) | no-slip | left wall |
| Cold wall (x = W) | 288.15 K (15.0 °C) | no-slip | right wall |
| Top / bottom | zero gradient | no-slip | adiabatic |
| Front / back | zero gradient | no-slip | adiabatic |

Wall temperature difference: **ΔT = 19.6 K** (lower ΔT case of Betts & Bokhari).

---

## Solver setup

| Setting | Value |
|---|---|
| Solver | `fluid` (pressure-based buoyant RANS) |
| Turbulence model | k-ω SST |
| Thermo | `heRhoThermo`, `perfectGas`, `hConst` |
| Energy variable | sensibleEnthalpy h |
| Pressure algorithm | SIMPLE with `p_rgh` (hydrostatic decomposition) |
| End time | 1000 pseudo-time steps |
| Gravity | −9.81 m/s² in y |

Using `p_rgh = p − ρgh` separates the dominant hydrostatic pressure from the
dynamic pressure. This is numerically important: the hydrostatic component is
O(ρgH) ≈ 26 Pa while the dynamic pressure driving the buoyancy-driven flow is
O(0.1 Pa). Solving for `p_rgh` directly avoids subtracting two large numbers
to get a small result.

---

## Results

### Residual convergence

All residuals decay smoothly to ~5 × 10⁻⁴ by iteration 1000, confirming a
well-converged steady-state solution.

![Convergence](images/convergence.png)

---

### Flow field contours

The temperature contour shows the vertical stratification: cold (288 K, blue) at
the cold wall rising to hot (308 K, red) at the hot wall, with a nearly linear
gradient across the core at mid-height.

The vertical velocity contour shows the two boundary-layer jets — upward on the
hot wall, downward on the cold wall — with peak speeds of ~0.27 m/s. The core is
nearly quiescent, consistent with the high aspect ratio.

![Contours](images/contours.png)

---

### Validation against Betts & Bokhari (2000)

Temperature and vertical velocity profiles are sampled at seven heights
(y/H = 0.1, 0.3, 0.4, 0.5, 0.6, 0.7, 0.9) and compared against the published
experimental data.

![Validation](images/validation.png)

**Temperature profiles**: CFD matches the measured boundary-layer shape well at
all heights. The S-shaped stratification profile across the core is correctly
reproduced. Small over-prediction of peak temperature near the hot wall is typical
of k-ω SST in strong buoyancy-affected flows.

**Velocity profiles**: The upward jet on the hot wall and downward jet on the cold
wall are well captured in magnitude and position. The CFD slightly over-predicts
peak Uy near the walls, a known limitation of RANS wall functions at this Ra.

---

## Running the case

```bash
source /opt/openfoam13/etc/bashrc

blockMesh
foamRun
foamPostProcess -latestTime -func sample

python3 postprocess.py
```

Or use the provided `Allrun` script:

```bash
./Allrun
```

---

## Reference

Betts, P.L. and Bokhari, I.H. (2000). *Experiments in turbulent natural convection
in an enclosed tall cavity*. International Journal of Heat and Fluid Flow, **21**,
675–683.
