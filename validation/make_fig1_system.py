"""Fig. 1 of the revised AdsorpQC manuscript: the simulated system. Silicalite-1 (MFI) 2x2x2 supercell from MFI_SI.cif,
projected along the straight channels (b) and along the sinusoidal channels (a), plus the two adsorbate models.
Usage: python make_fig1_system.py"""
import os
import re

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from matplotlib.patches import Circle

HERE = os.path.dirname(os.path.abspath(__file__))
FIG = os.path.join(HERE, "figures")
txt = open(os.path.join(HERE, "MFI_SI.cif")).read()
cell = np.array([float(re.search(rf"_cell_length_{k}\s+([\d.]+)", txt).group(1)) for k in "abc"])
ops = re.findall(r"^\s*'([^']+)'\s*$", txt.split("_symmetry_equiv_pos_as_xyz")[1].split("loop_")[0], re.M)
atoms = []
for ln in txt.split("_atom_site_fract_z")[1].splitlines():
    t = ln.split()
    if len(t) >= 5 and re.match(r"^[OSi]", t[0]):
        atoms.append((t[1], np.array(t[2:5], float)))


def expand():
    out = []
    for el, f in atoms:
        for o in ops:
            e = [s.strip() for s in o.split(",")]
            pos = np.array([eval(s.replace("x", "f[0]").replace("y", "f[1]").replace("z", "f[2]")) for s in e]) % 1.0
            if not any(np.allclose(pos, q, atol=1e-3) or np.allclose(np.abs(pos - q), 1, atol=1e-3) for el2, q in out if el2 == el):
                out.append((el, pos))
    return out


uc = expand()
CPK = {"Si": "#f0c8a0", "O": "#e8222a"}
rep = [(i, j, k) for i in range(2) for j in range(2) for k in range(2)]
P = [(el, (f + np.array(r)) * cell) for el, f in uc for r in rep]
xyz = np.array([p for _, p in P]); els = [e for e, _ in P]
si = xyz[[e == "Si" for e in els]]; ox = xyz[[e == "O" for e in els]]
bonds = [(s, o) for s in si for o in ox[np.linalg.norm(ox - s, axis=1) < 1.75]]


def panel(ax, a, b, title, lab):
    for s, o in bonds:
        ax.plot([s[a], o[a]], [s[b], o[b]], color="#9a9a9a", lw=0.4, zorder=1)
    ax.scatter(ox[:, a], ox[:, b], s=5, color=CPK["O"], zorder=2, linewidths=0)
    ax.scatter(si[:, a], si[:, b], s=7, color=CPK["Si"], edgecolor="#b08a5a", linewidth=0.2, zorder=3)
    ax.set_aspect("equal"); ax.set_xticks([]); ax.set_yticks([])
    ax.set_title(title, fontsize=8.5, loc="left")
    ax.set_xlabel(lab, fontsize=8)
    for s in ax.spines.values(): s.set_visible(False)


fig = plt.figure(figsize=(8.6, 3.5))
gs = fig.add_gridspec(1, 3, width_ratios=[1.1, 1.0, 0.8])
a1, a2, a3 = (fig.add_subplot(gs[0, i]) for i in range(3))
panel(a1, 0, 2, "(a) view along b: straight channels", "a (40.0 \u00c5)  \u2192  horizontal, c (26.8 \u00c5)  \u2192  vertical")
panel(a2, 1, 2, "(b) view along a: sinusoidal channels", "b (39.8 \u00c5)  \u2192  horizontal, c (26.8 \u00c5)  \u2192  vertical")
a3.set_xlim(0, 10); a3.set_ylim(0, 10); a3.set_aspect("equal"); a3.axis("off")
a3.set_title("(c) adsorbate models", fontsize=8.5, loc="left")
a3.add_patch(Circle((2.2, 7.4), 0.9, color="#8c8c8c", ec="#555", lw=0.6))
a3.text(3.6, 7.4, "CH$_4$: one LJ site\n\u03b5/k$_B$ 158.5 K, \u03c3 3.72 \u00c5\n(no charges)", fontsize=7, va="center")
for x, c, r in [(0.8, "#e8222a", 0.6), (2.2, "#8c8c8c", 0.65), (3.6, "#e8222a", 0.6)]:
    a3.add_patch(Circle((x, 3.6), r, color=c, ec="#555", lw=0.5))
a3.text(0.4, 2.0, "CO$_2$: 3 LJ sites, charges\nC +0.6512 e, O \u22120.3256 e,\nrigid, 1.149 \u00c5 C\u2013O", fontsize=7, va="top")
fig.suptitle("Silicalite-1 (MFI), 2\u00d72\u00d72 unit cells, rigid framework; Si tan, O red (CPK colours)", x=0.01, ha="left", fontsize=9, fontweight="bold")
fig.tight_layout(rect=(0, 0, 1, 0.93))
fig.savefig(os.path.join(FIG, "fig1_system.pdf"))
fig.savefig(os.path.join(FIG, "fig1_system.png"), dpi=200)
print("ok", len(si), len(ox))
