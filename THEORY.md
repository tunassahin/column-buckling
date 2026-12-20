# Theory notes

Short derivations behind each function, written to be explained without the code.

## 1. Euler: the elastic limit

A perfectly straight, pinned–pinned column under an axial load P has a second equilibrium shape when

    EI w'' + P w = 0,   w(0) = w(L) = 0

has a non-zero solution. With k² = P/EI, w = A sin(kx) needs sin(kL) = 0, so kL = nπ and

    P_cr = n² π² EI / L²       (n = 1 is the one that matters)

Other end conditions change only the length of one half-wave: L_eff = K L.

| Ends | K | Why |
|---|---|---|
| pinned–pinned | 1 | one half sine over L |
| fixed–free | 2 | a quarter sine: the column is half of a pinned one of length 2L |
| fixed–pinned | 0.699 | root of tan(kL) = kL, kL = 4.4934 |
| fixed–fixed | 0.5 | a full cosine wave, inflection points at L/4 and 3L/4 |

In stress terms, with r = √(I/A) and slenderness S = KL/r: σ_cr = π²E / S².

## 2. Johnson: when yield comes first

Euler's stress grows without limit as S → 0, but a short column yields before it buckles. Johnson's parabola

    σ_cr = Sy − (Sy S / 2π)² / E

is chosen so that it equals Sy at S = 0 and touches Euler's curve **with the same value and slope** at

    S₁ = √(2π² E / Sy)        where σ_cr = Sy / 2

For AISI 1018 (E = 207 GPa, Sy = 370 MPa), S₁ = 105. Below S₁ use Johnson, above it Euler. Both conditions at S₁ are checked by a test.

## 3. Secant formula: the load is never perfectly centred

With the load applied at eccentricity e, the column bends from the start. Solving EI w'' + P w = −P e gives a maximum moment at mid-span of P e sec(kL/2), and the largest compressive stress is

    σ_max = P/A [1 + (e c / r²) sec( (KL / 2r) √(P / AE) )]

The term e c / r² is the eccentricity ratio. The load at which σ_max reaches Sy has no closed form; `secant_load` finds it with Brent's method between 0 and the smaller of the Euler load and Sy·A. As e → 0 it tends to the column curve; as the load approaches the Euler load the secant blows up, so deflections grow without limit.

## 4. Sizing a round bar

For a solid round bar, A = πd²/4 and r = d/4. Required capacity Pcr = n·P.

- **Euler:** Pcr = π³ E d⁴ / (64 (KL)²)  →  d = [64 Pcr (KL)² / (π³ E)]^¼
- **Johnson:** Pcr = (πd²/4) Sy − Sy² (KL)² / (π E)  →  d² = 4 Pcr / (π Sy) + 4 Sy (KL)² / (π² E)

Try Euler first; if the resulting KL/r is below S₁, the column is intermediate and Johnson's equation gives the diameter instead.

## 5. The finite-element check

Each element has nodes with deflection w and rotation θ, and cubic Hermite shape functions. The potential energy of a column under compression P is

    Π = ½ ∫ EI (w'')² dx − ½ P ∫ (w')² dx

The first integral gives the usual beam stiffness K_e (EI/h³ times the 12, 6h, 4h², 2h² matrix). The second gives the **geometric stiffness** K_g (1/30h times the 36, 3h, 4h², −h² matrix). Buckling is where the stiffness against a sideways disturbance vanishes:

    (K_e − P K_g) φ = 0

a generalized eigenvalue problem solved with `scipy.linalg.eigh`. The smallest eigenvalue is the critical load and its eigenvector is the mode shape. Boundary conditions remove the fixed DOFs before solving.

Hermite elements interpolate w exactly for cubic polynomials, and the eigenvalue error converges at **h⁴**. The tests check that rate directly (2 → 4 → 8 elements). Because EI can differ per element, stepped or tapered columns cost nothing extra.
