"""Closed-form column buckling: Euler, Johnson and the secant formula.

Units are SI throughout (N, m, Pa). Notation follows Shigley's Mechanical
Engineering Design, ch. 4 (columns):

    r   = sqrt(I / A)            radius of gyration
    K   effective-length factor  (L_eff = K L)
    S   = K L / r                slenderness ratio
    S1  = sqrt(2 pi^2 E / Sy)    Euler / Johnson transition

Long columns (S >= S1) fail by elastic buckling (Euler). Intermediate columns
(S < S1) yield first in the most-stressed fibre; Johnson's parabola is
tangent to Euler's curve at S1 and reaches Sy at S = 0.
"""

from __future__ import annotations

import math
from dataclasses import dataclass

from scipy.optimize import brentq

# Theoretical effective-length factors. Shigley recommends using larger,
# conservative values in design because real "fixed" ends are never rigid;
# the theoretical ones are what the FEM must reproduce.
K_THEORY = {
    "pinned-pinned": 1.0,
    "fixed-free": 2.0,
    "fixed-pinned": 0.6992,   # pi / 4.4934, first root of tan(kL) = kL
    "fixed-fixed": 0.5,
}


@dataclass(frozen=True)
class Section:
    area: float   # m^2
    inertia: float  # m^4, about the weak axis
    c: float      # m, distance from neutral axis to extreme fibre

    @property
    def r(self) -> float:
        return math.sqrt(self.inertia / self.area)

    @classmethod
    def round_bar(cls, d: float) -> "Section":
        return cls(math.pi * d**2 / 4, math.pi * d**4 / 64, d / 2)

    @classmethod
    def tube(cls, d_out: float, t: float) -> "Section":
        d_in = d_out - 2 * t
        if d_in <= 0:
            raise ValueError("wall thicker than the radius")
        return cls(math.pi * (d_out**2 - d_in**2) / 4,
                   math.pi * (d_out**4 - d_in**4) / 64, d_out / 2)

    @classmethod
    def rectangle(cls, b: float, h: float) -> "Section":
        """Solid rectangle; the column buckles about its weak axis."""
        lo, hi = sorted((b, h))
        return cls(b * h, hi * lo**3 / 12, lo / 2)


def transition_slenderness(E: float, Sy: float) -> float:
    return math.sqrt(2 * math.pi**2 * E / Sy)


def euler_load(E: float, I: float, L: float, K: float = 1.0) -> float:
    return math.pi**2 * E * I / (K * L) ** 2


def euler_stress(E: float, S: float) -> float:
    return math.pi**2 * E / S**2


def johnson_stress(E: float, Sy: float, S: float) -> float:
    return Sy - (Sy * S / (2 * math.pi)) ** 2 / E


def critical_stress(E: float, Sy: float, S: float) -> float:
    """Column curve: Johnson below the transition slenderness, Euler above."""
    if S < transition_slenderness(E, Sy):
        return johnson_stress(E, Sy, S)
    return euler_stress(E, S)


def critical_load(sec: Section, E: float, Sy: float, L: float, K: float = 1.0) -> tuple[float, str]:
    """Critical load and which branch of the column curve governs."""
    S = K * L / sec.r
    branch = "johnson" if S < transition_slenderness(E, Sy) else "euler"
    return critical_stress(E, Sy, S) * sec.area, branch


def secant_max_stress(P: float, sec: Section, E: float, L: float, e: float,
                      K: float = 1.0) -> float:
    """Largest compressive stress in an eccentrically loaded column.

    sigma = P/A [1 + (e c / r^2) sec( (K L / 2r) sqrt(P / (A E)) )]
    """
    arg = (K * L / (2 * sec.r)) * math.sqrt(P / (sec.area * E))
    if arg >= math.pi / 2:
        return math.inf          # at or beyond the Euler load
    return P / sec.area * (1 + e * sec.c / sec.r**2 / math.cos(arg))


def secant_load(sec: Section, E: float, Sy: float, L: float, e: float,
                K: float = 1.0) -> float:
    """Load at which the extreme fibre of an eccentric column reaches Sy."""
    if e <= 0:
        return min(critical_load(sec, E, Sy, L, K)[0], Sy * sec.area)
    p_euler = euler_load(E, sec.inertia, L, K)
    p_top = min(p_euler, Sy * sec.area) * (1 - 1e-12)
    return brentq(lambda P: secant_max_stress(P, sec, E, L, e, K) - Sy, 1e-9 * p_top, p_top,
                  xtol=1e-9, rtol=1e-12)


def size_round_bar(P: float, n: float, E: float, Sy: float, L: float,
                   K: float = 1.0) -> tuple[float, str]:
    """Smallest solid round bar that carries n * P, and the governing branch.

    Assumes Euler first; if the result is in the Johnson range, solves the
    Johnson equation instead (Shigley's two-step procedure).
    """
    Pcr = n * P
    d = (64 * Pcr * (K * L) ** 2 / (math.pi**3 * E)) ** 0.25
    if K * L / (d / 4) >= transition_slenderness(E, Sy):
        return d, "euler"
    # Johnson, with A = pi d^2/4 and r = d/4:
    # Pcr = (pi d^2/4) Sy - Sy^2 (K L)^2 / (pi E)
    #   ->  d^2 = 4 Pcr / (pi Sy) + 4 Sy (K L)^2 / (pi^2 E)
    d2 = 4 * Pcr / (math.pi * Sy) + 4 * Sy * (K * L) ** 2 / (math.pi**2 * E)
    d = math.sqrt(d2)
    return d, "johnson"
