"""
Turbulence model study: CFD vs Betts & Bokhari (2000)
Plots T and Uy profiles at 7 heights for all 4 models on one figure each.
Output: ../images/turb_study_T.png, ../images/turb_study_Uy.png
"""

import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from pathlib import Path

HERE     = Path(__file__).parent
EXPT_DIR = HERE.parent / "validation" / "exptData"
IMG_DIR  = HERE.parent / "images"

MODELS = {
    "kOmegaSST": {"color": "#e41a1c", "ls": "-",  "label": "k-ω SST"},
    "kEpsilon":  {"color": "#377eb8", "ls": "-",  "label": "k-ε"},
    "RNGkEpsilon":{"color": "#4daf4a","ls": "-",  "label": "RNG k-ε"},
    "LRR":       {"color": "#ff7f00", "ls": "-",  "label": "LRR (RSM)"},
}

HEIGHTS = [1, 3, 4, 5, 6, 7, 9]   # y/H * 10
W = 0.076   # cavity width (m)


def load_cfd(model, h):
    f = HERE / f"results_{model}" / f"y0.{h}.xy"
    d = np.loadtxt(f, comments="#")
    return d[:, 0], d[:, 1], d[:, 3]   # x, T, Uy


def load_expt_T(h):
    d = np.loadtxt(EXPT_DIR / f"mt_z0_{h}0_lo.dat", comments="#")
    return d[:, 0] / 1000.0, d[:, 1] + 273.15   # x(m), T(K)


def load_expt_U(h):
    d = np.loadtxt(EXPT_DIR / f"mv_z0_{h}0_lo.dat", comments="#")
    return d[:, 0] / 1000.0, d[:, 1]   # x(m), Uy(m/s)


# ── Temperature figure ────────────────────────────────────────────────────────
fig, axes = plt.subplots(1, len(HEIGHTS), figsize=(18, 5), sharey=True)

for col, h in enumerate(HEIGHTS):
    ax = axes[col]
    x_eT, T_eT = load_expt_T(h)
    ax.scatter(T_eT, x_eT / W, s=22, color="k", zorder=6, label="Expt" if col == 0 else None)

    for model, style in MODELS.items():
        x_cfd, T_cfd, _ = load_cfd(model, h)
        ax.plot(T_cfd, x_cfd / W,
                color=style["color"], ls=style["ls"], lw=1.6,
                label=style["label"] if col == 0 else None)

    ax.set_title(f"y/H = 0.{h}", fontsize=9)
    ax.set_xlabel("T (K)", fontsize=8)
    ax.tick_params(labelsize=7)
    ax.grid(alpha=0.3)

axes[0].set_ylabel("x / W", fontsize=9)
axes[0].legend(fontsize=7, loc="upper left")

fig.suptitle(
    "Temperature profiles — turbulence model study\n"
    "vs Betts & Bokhari (2000),  Ra ≈ 8.6 × 10⁵",
    fontsize=11)
fig.tight_layout()
fig.savefig(IMG_DIR / "turb_study_T.png", dpi=150)
plt.close(fig)
print("turb_study_T.png done")


# ── Vertical velocity figure ──────────────────────────────────────────────────
fig, axes = plt.subplots(1, len(HEIGHTS), figsize=(18, 5), sharey=True)

for col, h in enumerate(HEIGHTS):
    ax = axes[col]
    x_eU, Uy_eU = load_expt_U(h)
    ax.scatter(Uy_eU, x_eU / W, s=22, color="k", zorder=6, label="Expt" if col == 0 else None)

    for model, style in MODELS.items():
        x_cfd, _, Uy_cfd = load_cfd(model, h)
        ax.plot(Uy_cfd, x_cfd / W,
                color=style["color"], ls=style["ls"], lw=1.6,
                label=style["label"] if col == 0 else None)

    ax.set_title(f"y/H = 0.{h}", fontsize=9)
    ax.set_xlabel("Uy (m/s)", fontsize=8)
    ax.axvline(0, color="grey", lw=0.6, ls="--")
    ax.tick_params(labelsize=7)
    ax.grid(alpha=0.3)

axes[0].set_ylabel("x / W", fontsize=9)
axes[0].legend(fontsize=7, loc="upper left")

fig.suptitle(
    "Vertical velocity profiles — turbulence model study\n"
    "vs Betts & Bokhari (2000),  Ra ≈ 8.6 × 10⁵",
    fontsize=11)
fig.tight_layout()
fig.savefig(IMG_DIR / "turb_study_Uy.png", dpi=150)
plt.close(fig)
print("turb_study_Uy.png done")
