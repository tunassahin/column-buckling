"""Worked example: size a solid steel push rod, then check what a small
load eccentricity does to it.

    python example.py
"""

import math

from buckling import fem
from buckling.formulas import (Section, critical_load, secant_load, size_round_bar,
                               transition_slenderness)

E, SY = 207e9, 370e6          # AISI 1018 cold-drawn (Shigley, table A-20)
P, N = 20e3, 2.5              # working load [N] and design factor


def main() -> None:
    print(f"AISI 1018 CD: E = {E / 1e9:.0f} GPa, Sy = {SY / 1e6:.0f} MPa, "
          f"transition slenderness S1 = {transition_slenderness(E, SY):.1f}")
    print(f"Load {P / 1e3:.0f} kN, design factor {N}, both ends pinned\n")
    print(f"{'length':>8} {'diameter':>9} {'branch':>8} {'KL/r':>6} {'FEM check':>10}")
    for L in (0.25, 0.5, 1.0, 1.5):
        d, branch = size_round_bar(P, N, E, SY, L)
        bar = Section.round_bar(d)
        s = L / bar.r
        p_fem = fem.buckling(L, E * bar.inertia, n_el=40, modes=1)[0][0]
        check = f"{p_fem / (N * P):.3f}" if branch == "euler" else "n/a"
        print(f"{L:>6.2f} m {d * 1e3:>7.1f} mm {branch:>8} {s:>6.1f} {check:>10}")

    L = 1.5
    d, _ = size_round_bar(P, N, E, SY, L)
    d = math.ceil(d * 1e3) * 1e-3                    # round up to a whole millimetre
    bar = Section.round_bar(d)
    p_cr = critical_load(bar, E, SY, L)[0]
    print(f"\n{L} m rod, rounded up to d = {d * 1e3:.0f} mm: Pcr = {p_cr / 1e3:.1f} kN "
          f"(n = {p_cr / P:.2f})")
    print("Same rod with the load applied off-centre (secant formula):")
    for e_mm in (0.5, 1.0, 2.0, 4.0):
        p_y = secant_load(bar, E, SY, L, e_mm * 1e-3)
        print(f"  e = {e_mm:.1f} mm  ->  yield at {p_y / 1e3:5.1f} kN  "
              f"(n = {p_y / P:.2f}, {100 * (1 - p_y / p_cr):.0f} % below Euler)")


if __name__ == "__main__":
    main()
