"""Regenerate docs/columns.png:  python docs/make_figures.py"""

import sys
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent.parent))
from buckling import fem  # noqa: E402
from buckling.formulas import (Section, euler_stress, johnson_stress, secant_load,  # noqa: E402
                               transition_slenderness)

E, SY = 207e9, 370e6
S1 = transition_slenderness(E, SY)

fig, (a, b) = plt.subplots(1, 2, figsize=(12, 4.6), gridspec_kw={"width_ratios": [1.5, 1]})

S = np.linspace(1, 250, 500)
a.plot(S, [euler_stress(E, s) / 1e6 for s in S], ":", color="#7f8c8d", lw=1.4,
       label="Euler (no yield limit)")
a.plot(S, [(johnson_stress(E, SY, s) if s < S1 else euler_stress(E, s)) / 1e6 for s in S],
       color="#c0392b", lw=2.6, label="Column curve: Johnson + Euler")
bar = Section.round_bar(0.02)
for ratio, col in ((0.1, "#2980b9"), (0.3, "#16a085"), (0.6, "#8e44ad")):
    e = ratio * bar.r**2 / bar.c
    Ls = S * bar.r
    a.plot(S, [secant_load(bar, E, SY, L, e) / bar.area / 1e6 for L in Ls], color=col, lw=1.4,
           label=f"Secant, ec/r² = {ratio}")
a.axvline(S1, color="#95a5a6", lw=0.8)
a.text(S1 + 3, 345, f"S₁ = {S1:.0f}", color="#7f8c8d", fontsize=9)
a.set_ylim(0, 400)
a.set_xlim(0, 250)
a.set_xlabel("Slenderness ratio  KL / r")
a.set_ylabel("Average stress at failure  P / A  [MPa]")
a.set_title("AISI 1018 CD (E = 207 GPa, Sy = 370 MPa)", fontsize=11)
a.legend(frameon=False, fontsize=9)
a.grid(alpha=0.25)

offset = 0
for sup, col in (("pinned-pinned", "#c0392b"), ("fixed-pinned", "#e67e22"),
                 ("fixed-fixed", "#2980b9"), ("fixed-free", "#16a085")):
    P, x, w = fem.buckling(1.0, 1.0, sup, n_el=60, modes=1)
    w = w[:, 0] * np.sign(w[np.argmax(np.abs(w[:, 0])), 0])
    K = np.pi / np.sqrt(P[0])
    b.plot(w * 0.35 + offset, x, color=col, lw=2.2)
    b.plot([offset, offset], [0, 1], color="#bdc3c7", lw=0.8, ls="--")
    b.text(offset, -0.1, f"{sup.replace('-', '–')}\nK = {K:.3f}", ha="center", va="top", fontsize=8.5)
    offset += 1
b.set_xlim(-0.5, 3.6)
b.set_ylim(-0.3, 1.05)
b.axis("off")
b.set_title("First buckling modes from the FEM (60 elements)", fontsize=11)

fig.tight_layout()
out = Path(__file__).with_name("columns.png")
fig.savefig(out, dpi=110)
print("wrote", out)
