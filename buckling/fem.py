"""Linear buckling of columns with Euler-Bernoulli beam elements.

Each element has two nodes with (w, theta) per node and cubic Hermite shape
functions. Buckling loads are the eigenvalues of

    (K_e - P K_g) phi = 0

where K_e is the elastic bending stiffness and K_g the geometric stiffness
for a unit axial compression. Bending stiffness EI may vary per element, so
stepped and tapered columns (no closed form) are handled the same way.
"""

from __future__ import annotations

from collections.abc import Callable, Sequence

import numpy as np
from scipy.linalg import eigh

# Boundary conditions: which DOFs are fixed at x = 0 and x = L.
# "w" = lateral deflection, "t" = rotation.
SUPPORTS = {
    "pinned-pinned": ({"w"}, {"w"}),
    "fixed-free": ({"w", "t"}, set()),
    "fixed-pinned": ({"w", "t"}, {"w"}),
    "fixed-fixed": ({"w", "t"}, {"w", "t"}),
}


def element_matrices(EI: float, h: float) -> tuple[np.ndarray, np.ndarray]:
    ke = EI / h**3 * np.array([[12, 6 * h, -12, 6 * h],
                               [6 * h, 4 * h**2, -6 * h, 2 * h**2],
                               [-12, -6 * h, 12, -6 * h],
                               [6 * h, 2 * h**2, -6 * h, 4 * h**2]])
    kg = 1 / (30 * h) * np.array([[36, 3 * h, -36, 3 * h],
                                  [3 * h, 4 * h**2, -3 * h, -h**2],
                                  [-36, -3 * h, 36, -3 * h],
                                  [3 * h, -h**2, -3 * h, 4 * h**2]])
    return ke, kg


def buckling(L: float, EI: float | Callable[[float], float] | Sequence[float],
             support: str = "pinned-pinned", n_el: int = 40, modes: int = 3
             ) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Return (critical loads [N], node positions x, lateral mode shapes).

    EI is a constant, a function of x (evaluated at element mid-points) or
    one value per element.
    """
    if support not in SUPPORTS:
        raise ValueError(f"support must be one of {sorted(SUPPORTS)}")
    h = L / n_el
    mids = (np.arange(n_el) + 0.5) * h
    if callable(EI):
        ei = np.array([EI(x) for x in mids], dtype=float)
    elif np.ndim(EI) == 0:
        ei = np.full(n_el, float(EI))
    else:
        ei = np.asarray(EI, dtype=float)
        if ei.shape != (n_el,):
            raise ValueError("need one EI value per element")
    if np.any(ei <= 0):
        raise ValueError("EI must be positive")

    ndof = 2 * (n_el + 1)
    K = np.zeros((ndof, ndof))
    G = np.zeros((ndof, ndof))
    for e in range(n_el):
        ke, kg = element_matrices(ei[e], h)
        s = slice(2 * e, 2 * e + 4)
        K[s, s] += ke
        G[s, s] += kg

    left, right = SUPPORTS[support]
    fixed = [{"w": 0, "t": 1}[d] for d in left] + \
            [2 * n_el + {"w": 0, "t": 1}[d] for d in right]
    free = np.setdiff1d(np.arange(ndof), fixed)

    vals, vecs = eigh(K[np.ix_(free, free)], G[np.ix_(free, free)])
    order = np.argsort(vals)[:modes]
    full = np.zeros((ndof, len(order)))
    full[free] = vecs[:, order]
    w = full[0::2]
    w = w / np.abs(w).max(axis=0)            # unit amplitude, sign arbitrary
    return vals[order], np.linspace(0, L, n_el + 1), w
