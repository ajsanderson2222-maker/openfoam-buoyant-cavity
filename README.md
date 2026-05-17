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
| Turbulence model | k-ω SST (baseline); see turbulence study below |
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
reproduced. A small but consistent offset remains: CFD slightly over-predicts
temperature near the hot wall and under-predicts it near the cold wall, shifting
the profile horizontally relative to the data. Three modelling assumptions drive
this delta:

- **Constant air properties.** The case uses `hConst` thermodynamics with fixed
  dynamic viscosity μ and thermal conductivity k. In reality both increase with
  temperature — across a 19.6 K difference μ rises ~3% and k rises ~3%. Near the
  hot wall the real fluid is slightly less viscous and more conductive than the CFD
  assumes, which thins the thermal boundary layer and steepens the wall-adjacent
  temperature gradient. This is the dominant source of the profile offset.

- **Uniform mesh with no wall-normal grading.** The 35 cells across the 76 mm
  width give ~2.2 mm cell spacing at the wall. The thermal boundary layer is only
  a few mm thick, so it is resolved by 1–2 cells and the steep near-wall temperature
  gradient is effectively smeared. Wall functions compensate but cannot fully
  substitute for spatial resolution.

- **Adiabatic top and bottom walls.** The CFD applies zero-gradient temperature at
  the top and bottom boundaries. In the physical experiment some heat exchanges
  through those surfaces, shifting the bulk temperature and the degree of vertical
  stratification. The effect is most visible at y/H = 0.1 and 0.9, closest to
  those boundaries.

**Future work — temperature profile accuracy:**

1. Switch to Sutherland's law for μ(T) and a polynomial k(T) to capture
   temperature-dependent property variation across the cavity.
2. Add wall-normal mesh grading (e.g. expansion ratio ~5 toward the hot and cold
   walls) to resolve the thermal boundary layer with O(10) cells rather than 1–2.
3. Apply a measured or estimated heat flux to the top and bottom walls rather than
   the adiabatic assumption, to better represent the experimental enclosure.

**Velocity profiles**: The upward jet on the hot wall and downward jet on the cold
wall are well captured in magnitude and position. The CFD slightly over-predicts
peak Uy near the walls, a known limitation of RANS wall functions at this Ra.

---

## Turbulence model study

Four RANS models were run on the same mesh and BCs to assess which best captures
buoyancy-driven flow at Ra ≈ 8.6 × 10⁵:

| Model | Type | Buoyancy production term |
|---|---|---|
| k-ω SST | Two-equation, ω-based | No |
| k-ε | Two-equation, ε-based | Yes (G_b in k and ε equations) |
| RNG k-ε | Two-equation, ε-based (renormalisation group) | Yes |
| LRR | Reynolds stress model (Launder-Reece-Rodi) | Yes — resolved via R transport |

k-ω SST does not include the buoyancy production term G_b = −β (μ_t/Pr_t) **g**·∇T,
which accounts for turbulence suppression in stable stratification and enhancement
near the actively driven walls. The k-ε family includes G_b explicitly. LRR goes
further: instead of modelling the Reynolds stresses isotropically via a single
eddy viscosity, it solves a transport equation for each component of the stress
tensor R, capturing the directional anisotropy that buoyancy imposes.

### Temperature profiles

All four models produce near-identical temperature distributions. The S-shaped
stratification profile is governed primarily by wall BCs and thermal diffusion —
turbulence model choice has little effect on the mean temperature field at this Ra.

![Temperature study](images/turb_study_T.png)

### Velocity profiles

The velocity field is where the models diverge significantly:

- **k-ω SST** over-predicts peak jet velocity most aggressively at all heights.
  Without G_b, it over-estimates turbulent mixing near the walls, which artificially
  broadens and strengthens the jets.
- **k-ε** and **RNG k-ε** give very similar results to each other, both closer to
  the data than k-ω SST. The RNG correction to the ε equation makes a marginal
  difference at this Ra.
- **LRR** gives the best overall agreement — peak jet velocity, wall-adjacent shape,
  and the near-zero core velocity are all better matched across all seven heights.
  The improvement comes from resolving the stress anisotropy: in natural convection
  the wall-normal and wall-parallel Reynolds stresses are unequal in a way that an
  isotropic eddy viscosity cannot represent.

![Velocity study](images/turb_study_Uy.png)

**Recommendation**: LRR is the most accurate model for this flow at the cost of
6 additional transport equations and somewhat slower convergence. For engineering
purposes k-ε is a good compromise — it captures the buoyancy production physics
at two-equation cost.

---

## Running the case

```bash
source /opt/openfoam13/etc/bashrc

blockMesh
foamRun
foamPostProcess -latestTime -func sample

python3 postprocess.py   # convergence, contours, single-model validation
```

Or use the provided `Allrun` script:

```bash
./Allrun
```

### Turbulence model study

```bash
cd studies
bash run_all.sh          # runs all 4 models sequentially, samples profiles
python3 plot_turb_study.py   # produces turb_study_T.png and turb_study_Uy.png
```

---

## Reference

Betts, P.L. and Bokhari, I.H. (2000). *Experiments in turbulent natural convection
in an enclosed tall cavity*. International Journal of Heat and Fluid Flow, **21**,
675–683.
