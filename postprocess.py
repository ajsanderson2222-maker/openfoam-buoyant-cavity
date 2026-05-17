"""
Post-processing for the buoyant cavity natural convection case.
Produces three figures:
  images/convergence.png   — residual history
  images/contours.png      — T and Uy contour maps from VTK
  images/validation.png    — CFD vs Betts & Bokhari (2000) profiles
"""

import re
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.colors as mcolors
from pathlib import Path
from vtk import vtkUnstructuredGridReader
from vtk.util.numpy_support import vtk_to_numpy

IMAGES = Path("images")
IMAGES.mkdir(exist_ok=True)

# ── 1. Convergence ────────────────────────────────────────────────────────────

def parse_residuals(log_path="log.foamRun"):
    times, data = [], {}
    current_time = None
    patterns = {
        "p_rgh": re.compile(r"Solving for p_rgh.*?Initial residual = ([0-9.e+\-]+)"),
        "Ux":    re.compile(r"Solving for Ux.*?Initial residual = ([0-9.e+\-]+)"),
        "Uy":    re.compile(r"Solving for Uy.*?Initial residual = ([0-9.e+\-]+)"),
        "h":     re.compile(r"Solving for h.*?Initial residual = ([0-9.e+\-]+)"),
        "k":     re.compile(r"Solving for k,.*?Initial residual = ([0-9.e+\-]+)"),
        "omega": re.compile(r"Solving for omega,.*?Initial residual = ([0-9.e+\-]+)"),
    }
    pending = {}
    with open(log_path) as f:
        for line in f:
            m = re.match(r"^Time = (\d+)", line)
            if m:
                if current_time is not None and pending:
                    times.append(current_time)
                    for k, v in pending.items():
                        data.setdefault(k, []).append(v)
                    pending = {}
                current_time = int(m.group(1))
                continue
            for key, pat in patterns.items():
                m2 = pat.search(line)
                if m2:
                    pending[key] = float(m2.group(1))
    if current_time is not None and pending:
        times.append(current_time)
        for k, v in pending.items():
            data.setdefault(k, []).append(v)
    return np.array(times), data


times, resid = parse_residuals()

fig, ax = plt.subplots(figsize=(8, 4))
colors = {"p_rgh": "#e41a1c", "Uy": "#377eb8", "Ux": "#4daf4a",
          "h": "#ff7f00", "k": "#984ea3", "omega": "#a65628"}
labels = {"p_rgh": "p_rgh", "Uy": "Uy", "Ux": "Ux",
          "h": "h (energy)", "k": "k", "omega": "ω"}
for key, vals in resid.items():
    t = times[:len(vals)]
    ax.semilogy(t, vals, color=colors.get(key, "grey"),
                lw=1.4, label=labels.get(key, key))
ax.set_xlabel("Iteration (pseudo-time step)")
ax.set_ylabel("Initial residual")
ax.set_title("Residual convergence — buoyant cavity")
ax.legend(ncol=3, fontsize=8)
ax.grid(True, which="both", alpha=0.3)
fig.tight_layout()
fig.savefig(IMAGES / "convergence.png", dpi=150)
plt.close(fig)
print("convergence.png done")

# ── 2. Contours from VTK ─────────────────────────────────────────────────────

vtk_file = sorted(Path("VTK").glob("openfoam-buoyant-cavity_*.vtk"))[-1]

reader = vtkUnstructuredGridReader()
reader.SetFileName(str(vtk_file))
reader.Update()
mesh = reader.GetOutput()

points = vtk_to_numpy(mesh.GetPoints().GetData())  # (N,3)
x = points[:, 0]
y = points[:, 1]

pd = mesh.GetPointData()

def get_field(name):
    arr = pd.GetArray(name)
    if arr is None:
        return None
    return vtk_to_numpy(arr)

T   = get_field("T")
U   = get_field("U")
Uy  = U[:, 1] if U is not None else None

# pick one z layer (closest to z=0)
z = points[:, 2]
z_unique = np.unique(z)
z_mid = z_unique[np.argmin(np.abs(z_unique))]
mask = np.abs(z - z_mid) < 1e-6

xm, ym = x[mask], y[mask]
Tm  = T[mask]
Uym = Uy[mask]

from scipy.interpolate import griddata
xi = np.linspace(0, 0.076, 200)
yi = np.linspace(0, 2.18,  200)
Xi, Yi = np.meshgrid(xi, yi)

Ti   = griddata((xm, ym), Tm,  (Xi, Yi), method="linear")
Uyi  = griddata((xm, ym), Uym, (Xi, Yi), method="linear")

fig, axes = plt.subplots(1, 2, figsize=(8, 10))

# Temperature
cf0 = axes[0].contourf(Xi, Yi, Ti, levels=50, cmap="RdBu_r")
fig.colorbar(cf0, ax=axes[0], label="T (K)")
axes[0].set_title("Temperature T [K]")
axes[0].set_xlabel("x (m)")
axes[0].set_ylabel("y (m)")
axes[0].set_aspect("equal")

# Vertical velocity
vmax = np.nanpercentile(np.abs(Uyi), 98)
cf1 = axes[1].contourf(Xi, Yi, Uyi, levels=50,
                        cmap="coolwarm",
                        norm=mcolors.TwoSlopeNorm(0, vmin=-vmax, vmax=vmax))
fig.colorbar(cf1, ax=axes[1], label="Uy (m/s)")
axes[1].set_title("Vertical velocity Uy [m/s]")
axes[1].set_xlabel("x (m)")
axes[1].set_ylabel("y (m)")
axes[1].set_aspect("equal")

fig.suptitle("Buoyant cavity — t = 1000 s (steady state)", fontsize=12)
fig.tight_layout()
fig.savefig(IMAGES / "contours.png", dpi=150)
plt.close(fig)
print("contours.png done")

# ── 3. Validation profiles ────────────────────────────────────────────────────

# Heights available in both CFD samples and expt data
heights = [1, 3, 4, 5, 6, 7, 9]   # y/H * 10
H = 2.18   # cavity height (m)
W = 0.076  # cavity width (m)

sample_dir = sorted(Path("postProcessing/sample").iterdir())[-1]
expt_dir   = Path("validation/exptData")

fig, axes = plt.subplots(2, len(heights), figsize=(16, 7), sharey="row")

for col, h in enumerate(heights):
    label = f"y/H = 0.{h}"
    frac  = h / 10.0

    # CFD sample file
    cfd_file = sample_dir / f"y0.{h}.xy"
    cfd = np.loadtxt(cfd_file, comments="#")
    x_cfd  = cfd[:, 0]        # x in metres
    T_cfd  = cfd[:, 1]        # K
    Uy_cfd = cfd[:, 3]        # m/s

    # Expt temperature: x in mm, T in °C
    expt_T_file = expt_dir / f"mt_z0_{h}0_lo.dat"
    eT = np.loadtxt(expt_T_file, comments="#")
    x_eT  = eT[:, 0] / 1000.0        # mm → m
    T_eT  = eT[:, 1] + 273.15        # °C → K

    # Expt velocity: x in mm, Uy in m/s
    expt_U_file = expt_dir / f"mv_z0_{h}0_lo.dat"
    eU = np.loadtxt(expt_U_file, comments="#")
    x_eU  = eU[:, 0] / 1000.0
    Uy_eU = eU[:, 1]

    # Temperature row
    ax = axes[0, col]
    ax.plot(T_cfd, x_cfd / W, color="#e41a1c", lw=1.8, label="CFD")
    ax.scatter(T_eT, x_eT / W, s=20, color="k", zorder=5, label="Expt")
    ax.set_title(label, fontsize=9)
    ax.set_xlabel("T (K)", fontsize=8)
    if col == 0:
        ax.set_ylabel("x / W", fontsize=9)
        ax.legend(fontsize=7)
    ax.grid(alpha=0.3)
    ax.tick_params(labelsize=7)

    # Velocity row
    ax = axes[1, col]
    ax.plot(Uy_cfd, x_cfd / W, color="#377eb8", lw=1.8, label="CFD")
    ax.scatter(Uy_eU, x_eU / W, s=20, color="k", zorder=5, label="Expt")
    ax.set_xlabel("Uy (m/s)", fontsize=8)
    if col == 0:
        ax.set_ylabel("x / W", fontsize=9)
        ax.legend(fontsize=7)
    ax.axvline(0, color="grey", lw=0.6, ls="--")
    ax.grid(alpha=0.3)
    ax.tick_params(labelsize=7)

axes[0, len(heights)//2].set_title(
    f"Temperature profiles     y/H = 0.{heights[len(heights)//2]}", fontsize=9)

fig.suptitle(
    "Buoyant cavity — CFD vs Betts & Bokhari (2000)\n"
    "k-ω SST RANS, Ra ≈ 8.6 × 10⁵",
    fontsize=11)
fig.tight_layout()
fig.savefig(IMAGES / "validation.png", dpi=150)
plt.close(fig)
print("validation.png done")
