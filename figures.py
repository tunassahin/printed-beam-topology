"""README figures from the geometry and predictions written by beamstudy.build_all()."""
import json
from pathlib import Path

import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from shapely import from_wkt

import beamstudy as b

OUT = Path("docs"); OUT.mkdir(exist_ok=True)
LABEL = {"A_solid": "A  solid bar", "B_vierendeel": "B  Vierendeel", "C_truss": "C  Warren truss",
         "D_topology": "D  topology-optimised"}
PLAN = {"A_solid": [0, 1, 2, 3, 4], "B_vierendeel": [0, 1, 2, 3, 4],
        "C_truss": [0, 2, 4, 6, 8, 10], "D_topology": [0, 2, 4, 6, 8, 10]}


def stress_maps(geoms, preds, e=0.125):
    fig, axes = plt.subplots(4, 1, figsize=(13, 8.2), constrained_layout=True)
    vmax = 25.0
    for ax, (name, g) in zip(axes, geoms.items()):
        _, fl = b.analyse(name, g, e=e)
        s = np.where(fl["mask"], fl["stress"] * 9.81, np.nan)              # MPa per kg hung
        h = fl["mask"].shape[1] * e
        im = ax.imshow(s.T, extent=(0, b.LENGTH, 0, h), origin="upper", cmap="inferno", vmin=0, vmax=vmax / 4)
        p = next(r for r in preds if r["name"] == name)
        ax.set_title(f"{LABEL[name]}   ·   k = {p['k_N_per_mm']:.1f} N/mm   ·   "
                     f"{p['defl_per_kg_mm']:.2f} mm per kg   ·   {p['mass_g']:.1f} g", loc="left", fontsize=11)
        for x in b.X_SUP:
            ax.plot([x], [-0.8], "^", color="#2e86c1", ms=9, clip_on=False)
        ax.annotate("", xy=(b.X_LOAD, h), xytext=(b.X_LOAD, h + 4), arrowprops=dict(arrowstyle="-|>", color="#c0392b", lw=2),
                    annotation_clip=False)
        ax.set_xlim(-2, b.LENGTH + 2); ax.set_ylim(-2, 18); ax.set_aspect("equal"); ax.set_yticks([0, 8, 16])
    axes[-1].set_xlabel("x [mm]   (supports at 10 and 160 mm, load at mid-span)")
    fig.colorbar(im, ax=axes, shrink=0.6, label="von Mises stress per kg hung [MPa]")
    fig.suptitle("Same mass, four layouts: stress under a 1 kg load (2D plane-stress FEM, 0.125 mm Q4 grid)", fontsize=12)
    fig.savefig(OUT / "designs.png", dpi=110)
    plt.close(fig)


def prediction_chart(preds):
    fig, (a1, a2) = plt.subplots(1, 2, figsize=(13, 4.6), constrained_layout=True)
    names = [p["name"] for p in preds]
    k = np.array([p["k_N_per_mm"] for p in preds])
    cols = ["#8a8f98", "#2e86c1", "#27ae60", "#c2410c"]
    bars = a1.bar([LABEL[n] for n in names], k / k[0], color=cols)
    for r, v in zip(bars, k / k[0]):
        a1.text(r.get_x() + r.get_width() / 2, v + 0.1, f"{v:.1f}×", ha="center", fontsize=12)
    a1.set_ylabel("bending stiffness relative to the solid bar"); a1.set_ylim(0, (k / k[0]).max() * 1.2)
    a1.set_title("Predicted stiffness, identical mass", loc="left")
    a1.tick_params(axis="x", labelsize=9)
    for p, c in zip(preds, cols):
        kg = np.array(PLAN[p["name"]], float)
        a2.plot(kg, kg * p["defl_side_per_kg_mm"], "o--", color=c, label=LABEL[p["name"]])
    a2.set_xlabel("load hung from the stirrup [kg]"); a2.set_ylabel("predicted deflection 10 mm from mid-span [mm]")
    a2.set_title("Test plan: load steps and predicted deflections (E = 3.0 GPa)", loc="left")
    a2.grid(alpha=.3); a2.legend(frameon=False)
    fig.savefig(OUT / "predictions.png", dpi=110)
    plt.close(fig)


if __name__ == "__main__":
    preds = json.loads(Path("out/predictions.json").read_text())
    geoms = {k: from_wkt(v) for k, v in json.loads(Path("out/geometry.json").read_text()).items()}
    stress_maps(geoms, preds)
    prediction_chart(preds)
    print("figures written")
