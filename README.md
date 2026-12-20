# column-buckling — when does a column stop being a column?

![tests](https://github.com/tunassahin/column-buckling/actions/workflows/tests.yml/badge.svg)

A small, tested Python library for **column buckling the way it is designed in practice**: Euler for slender columns, Johnson's parabola for intermediate ones, and the secant formula for loads that are not perfectly centred. A **finite-element eigenvalue solver** checks every closed-form result numerically and handles stepped and tapered columns, which have no closed form.

![column curve and buckling modes](docs/columns.png)

*Left: the column curve for AISI 1018 steel. Johnson's parabola meets Euler's curve tangentially at the transition slenderness S₁ = 105; the secant curves show how much an eccentric load costs. Right: first buckling modes from the FEM, with the effective-length factors it recovers.*

## The worked example

A solid AISI 1018 push rod, pinned at both ends, carries 20 kN with a design factor of 2.5 (`python example.py`):

| Length | Required diameter | Governing branch | KL/r | FEM / formula |
|---|---|---|---|---|
| 0.25 m | 14.7 mm | Johnson | 67.8 | — |
| 0.50 m | 18.8 mm | Euler | 106.4 | 1.000 |
| 1.00 m | 26.6 mm | Euler | 150.5 | 1.000 |
| 1.50 m | 32.5 mm | Euler | 184.4 | 1.000 |

The 1.5 m rod, rounded up to 33 mm, buckles at 52.9 kN (n = 2.64). Then the load is applied slightly off-centre:

| Eccentricity | Load at first yield | Design factor | Loss |
|---|---|---|---|
| 0.5 mm | 51.3 kN | 2.56 | 3 % |
| 1.0 mm | 49.9 kN | 2.49 | 6 % |
| 2.0 mm | 47.3 kN | 2.36 | 11 % |
| 4.0 mm | 43.0 kN | 2.15 | 19 % |

**A 2 mm offset, 6 % of the diameter, is enough to drop the rod below its required design factor.** That is why real columns are designed with the secant formula or with an assumed imperfection, not with Euler alone.

## What's inside

| Module | Contents |
|---|---|
| [`buckling/formulas.py`](buckling/formulas.py) | Euler load and stress, Johnson parabola, transition slenderness, the column curve, the secant formula (max stress, and the load at first yield by root finding), round-bar sizing that switches branch automatically, round/tube/rectangle sections |
| [`buckling/fem.py`](buckling/fem.py) | Euler–Bernoulli beam elements (cubic Hermite), elastic + geometric stiffness, generalized eigenvalue problem for any of four end conditions, constant or varying EI |
| [`example.py`](example.py) | The worked example above |
| [`THEORY.md`](THEORY.md) | Derivations and the reasoning behind each formula, in one place |

## Verification (tests)

- The FEM recovers the theoretical effective-length factors **K = 1, 2, 0.699, 0.5** for pinned–pinned, fixed–free, fixed–pinned and fixed–fixed within 0.02 %.
- The FEM error falls at **fourth order** with mesh refinement, as expected for Hermite elements.
- Higher modes of the pinned column scale as **1 : 4 : 9**, and the first mode matches sin(πx/L).
- Johnson's parabola has the **same value (Sy/2) and slope** as Euler's curve at S₁, and equals Sy at zero slenderness.
- The secant load tends to the Euler load as the eccentricity goes to zero, falls monotonically as it grows, and puts the extreme fibre exactly at Sy.
- Sizing gives exactly the required capacity on both branches.
- A stepped column buckles between its two uniform bounds, and stiffening the root helps more than stiffening the tip.

## Usage

```bash
pip install -r requirements.txt
python example.py
pytest                         # 15 tests, < 1 s
python docs/make_figures.py    # regenerate the figure
```

```python
from buckling.formulas import Section, critical_load, secant_load
from buckling import fem

tube = Section.tube(d_out=0.04, t=0.003)
P, branch = critical_load(tube, E=207e9, Sy=370e6, L=1.2, K=1.0)
P_ecc = secant_load(tube, E=207e9, Sy=370e6, L=1.2, e=0.002)

loads, x, modes = fem.buckling(L=1.2, EI=lambda x: 207e9 * tube.inertia, support="fixed-free")
```

## Limitations and roadmap

- Elastic, linear buckling with Euler–Bernoulli elements: no shear deformation (short, deep columns), no local buckling of thin walls, no plasticity beyond what Johnson's parabola models.
- Next: an imperfection sweep with a geometrically nonlinear solve, and an experiment with 3D-printed columns, like [printed-beam-topology](https://github.com/tunassahin/printed-beam-topology).

## References

- R. G. Budynas, J. K. Nisbett, *Shigley's Mechanical Engineering Design*, ch. 4 (columns).
- S. P. Timoshenko, J. M. Gere, *Theory of Elastic Stability*, 2nd ed., McGraw-Hill (1961).

## License

MIT
