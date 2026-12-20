import math

import numpy as np
import pytest

from buckling import fem
from buckling.formulas import (K_THEORY, Section, critical_load, euler_load, euler_stress,
                               johnson_stress, secant_load, secant_max_stress, size_round_bar,
                               transition_slenderness)

E, SY = 207e9, 370e6        # AISI 1018 CD steel (Shigley table A-20)


# ---------- FEM against the four classic Euler cases ----------
@pytest.mark.parametrize("support", sorted(K_THEORY))
def test_fem_reproduces_effective_length_factors(support):
    L, EI = 2.0, 1.0e4
    P, _, _ = fem.buckling(L, EI, support, n_el=40, modes=1)
    K_fem = math.pi * math.sqrt(EI / P[0]) / L
    assert K_fem == pytest.approx(K_THEORY[support], rel=2e-4)


def test_fem_converges_at_fourth_order():
    exact = euler_load(1.0, 1.0, 1.0)
    errs = [abs(fem.buckling(1.0, 1.0, n_el=n, modes=1)[0][0] - exact) / exact
            for n in (2, 4, 8)]
    rates = [math.log2(a / b) for a, b in zip(errs, errs[1:])]
    assert all(3.8 < r < 4.2 for r in rates), rates


def test_higher_modes_of_pinned_column_are_n_squared():
    P, x, w = fem.buckling(1.0, 1.0, n_el=60, modes=3)
    assert P / P[0] == pytest.approx([1, 4, 9], rel=1e-4)
    # first mode is a half sine: sign-normalised it matches sin(pi x)
    w1 = w[:, 0] * np.sign(w[len(x) // 2, 0])
    assert np.max(np.abs(w1 - np.sin(np.pi * x))) < 1e-3


def test_stepped_column_lies_between_its_two_uniform_bounds():
    L, n = 1.0, 80
    ei = np.where((np.arange(n) + 0.5) / n < 0.5, 2.0, 1.0)
    P = fem.buckling(L, ei, "fixed-free", n_el=n, modes=1)[0][0]
    lo, hi = euler_load(1.0, 1.0, L, 2.0), euler_load(2.0, 1.0, L, 2.0)
    assert lo < P < hi
    # stiffening the free end changes much less than stiffening the root
    ei_rev = ei[::-1]
    P_rev = fem.buckling(L, ei_rev, "fixed-free", n_el=n, modes=1)[0][0]
    assert P > P_rev


def test_fem_input_validation():
    with pytest.raises(ValueError):
        fem.buckling(1.0, 1.0, "clamped")
    with pytest.raises(ValueError):
        fem.buckling(1.0, [1.0, 2.0], n_el=3)
    with pytest.raises(ValueError):
        fem.buckling(1.0, 0.0)


# ---------- column curve ----------
def test_johnson_is_tangent_to_euler_at_transition():
    S1 = transition_slenderness(E, SY)
    assert johnson_stress(E, SY, S1) == pytest.approx(euler_stress(E, S1))
    assert johnson_stress(E, SY, S1) == pytest.approx(SY / 2)
    d = 1e-4 * S1
    slope_j = (johnson_stress(E, SY, S1 + d) - johnson_stress(E, SY, S1 - d)) / (2 * d)
    slope_e = (euler_stress(E, S1 + d) - euler_stress(E, S1 - d)) / (2 * d)
    assert slope_j == pytest.approx(slope_e, rel=1e-6)
    assert johnson_stress(E, SY, 0.0) == SY


def test_sections():
    bar = Section.round_bar(0.02)
    assert bar.r == pytest.approx(0.005)                 # d / 4
    t = Section.tube(0.05, 0.004)
    assert t.r == pytest.approx(math.hypot(0.05, 0.042) / 4)
    rect = Section.rectangle(0.04, 0.01)                 # buckles about the thin side
    assert rect.r == pytest.approx(0.01 / math.sqrt(12))
    with pytest.raises(ValueError):
        Section.tube(0.01, 0.006)


def test_critical_load_branches():
    bar = Section.round_bar(0.02)
    long_, b1 = critical_load(bar, E, SY, 1.5)
    short, b2 = critical_load(bar, E, SY, 0.3)
    assert b1 == "euler" and long_ == pytest.approx(euler_load(E, bar.inertia, 1.5))
    assert b2 == "johnson" and short < SY * bar.area


# ---------- secant formula ----------
def test_secant_tends_to_column_curve_as_eccentricity_vanishes():
    bar = Section.round_bar(0.02)
    tiny = secant_load(bar, E, SY, 1.5, e=1e-7)
    assert tiny == pytest.approx(euler_load(E, bar.inertia, 1.5), rel=2e-2)
    loads = [secant_load(bar, E, SY, 1.5, e) for e in (0.5e-3, 1e-3, 2e-3, 4e-3)]
    assert loads == sorted(loads, reverse=True)       # more eccentricity, less load


def test_secant_stress_reaches_yield_at_secant_load():
    bar = Section.round_bar(0.025)
    P = secant_load(bar, E, SY, 1.0, e=2e-3)
    assert secant_max_stress(P, bar, E, 1.0, 2e-3) == pytest.approx(SY, rel=1e-8)
    assert secant_max_stress(1.01 * euler_load(E, bar.inertia, 1.0), bar, E, 1.0, 2e-3) == math.inf


# ---------- sizing ----------
@pytest.mark.parametrize("L, expected_branch", [(1.5, "euler"), (0.25, "johnson")])
def test_sizing_gives_exactly_the_required_capacity(L, expected_branch):
    P, n = 20e3, 2.5
    d, branch = size_round_bar(P, n, E, SY, L)
    assert branch == expected_branch
    cap, b = critical_load(Section.round_bar(d), E, SY, L)
    assert b == branch and cap == pytest.approx(n * P, rel=1e-9)
