# packing/: physics of the parity-signed square packing

Started 2026-12-01, from ~/av2atg/riemann/cover/PACKING.md.

**The packing.** It is the waves/zeta_rule.py rule: squares of side l/n, n ≥ 2, placed inside every
square of side l, on dyadic shelves. It is the attractor of T_n(x, y) = (a_n + x/n, b_n + y/n).

**Geometry convention** (stated in dipole.py; the rule fixes only the shelves): shelf k is the strip
y ∈ [1 − 2^{1−k}, 1 − 2^{−k}) and holds n = 2^k … 2^{k+1} − 1, left to right. So
- a_n = Σ_{m=2^k}^{n−1} 1/m,
- b_n = 1 − 2^{1−k}.

**The transfer operator.** L_s f = Σ n^{-s} f∘T_n is triangular on polynomials, so
det(1 + L_s) = ∏_d ζ(s+d)^{d+1} (riemann/cover/PACKING.md).

## Dipole check (2026-12-01): `dipole.py 1e6` (27 s), `dipole_detrend.py`; results/

**Exact identity.** Let c(N) be the signed sum of square corners over words of product N. Then

  C(s) = −A(s) / (ζ(s) ζ(s+1)),  A(s) = Σ a_n n^{-s}  (B(s) with b_n for y).

The recursion behind it was checked against explicit word enumeration (N = 12, 30, 64, 210), and the
signed count equals μ up to 10⁶.

| observable (side ≥ 1/x) | analytic source | envelope (rms of F/x^β, flat = correct) | log-frequencies seen |
|---|---|---|---|
| M(x), signed count | 1/ζ(s) | x^{1/2}, flat 0.16–0.18 | γ₁…γ₈ exactly (14.14, 21.02, …, 43.34) |
| M1(x) = Σ μ(n)/n, pure d = 1 channel | 1/ζ(s+1) | x^{−1/2}, flat | same γ_k, same relative heights as M |
| Dy(x), signed corner height | −B/(ζ ζ(s+1)) | x^{1/2} after a transient (0.44 → 0.08) | γ₁…γ₈, different weights (γ₄ strongest) |
| Dx(x), signed corner abscissa | −A/(ζ ζ(s+1)) | x¹ · periodic(log₂ x) | 2π/ln2 = 9.06, 18.12 dominate |
| Dx minus fitted x·Σ_{\|m\|≤12} c_m e^{2πim log₂ x} | same | x^{1/2}, flat 0.09–0.11 | γ₁…γ₈ recovered |

## What this says about the physics

1. **The d-shift is dimensional, not new physics.** The factor ζ(s+d) is the degree-d channel:
   observables weighted by side^d. M1 is M with one power of side and has the same spectrum,
   envelope one power lower. My earlier statement "the dipole has the same γ_k with envelope one
   power lower" holds only for this pure channel, not for the physical dipole.
2. **The physical dipole is set by the geometry, through the offset series A, B.** The zeros appear
   with geometry-dependent weights A(ρ)/(ζ′(ρ)ζ(ρ+1)) (Dy: γ₄ strongest, unlike M).
3. **The shelf construction adds its own discrete scale invariance.**
   - a_n is periodic in log₂ n, so A(s) has poles at s = 1 + 2πim/ln2. The pole at m = 0 cancels
     against the pole of ζ (Dx/x has mean 0), but the others survive.
   - So the horizontal dipole grows like x·periodic(log₂ x) with amplitude 0.015 (m = 1) and buries
     the Riemann term by a factor ~ x^{1/2}.
   - For y the dyadic poles sit at Re s = 0 (b_n → 1 geometrically), so the Riemann term dominates.
   - **Prediction:** the two in-plane directions of the coloured packing see different spectra.
     Vertical sees the Riemann frequencies; horizontal sees the shelf frequencies 2πm/ln2, with the
     Riemann term underneath at relative size x^{−1/2}.
4. **RH, physically:** every signed observable has residual envelope x^{1/2} once the
   construction's own terms are removed, consistent with RH to x = 10⁶ (known to far greater heights;
   no information about RH).

## Open
- A(ρ), B(ρ) by continuation, to predict the peak weights in Dy and the detrended Dx (not done).
- Scattering of the ± packing (form factor of each square → Mellin in q). The prediction to test is
  the Dx/Dy anisotropy above.
- Prior art: Lapidus–van Frankenhuijsen complex dimensions; check for signed/Möbius-weighted
  self-similar sets before writing.
