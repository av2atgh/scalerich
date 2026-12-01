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

## Peak weights from first principles (2026-12-01): `series.py`, `weights.py` -> results/weights.json

**Continuation of the offset series** (`series.py`), valid for Re s > 0:
- a_n = ψ(n) − ψ(2^k) splits into an O(1/n) part, an O(2^{-k}) part and log(n/2^k).
- The last part gives −ζ′(s) − ln2 Σ_k ζ(s, 2^k), continued through the Euler–Maclaurin expansion of
  Hurwitz ζ: explicit poles at 1 + 2πim/ln2 and 2πim/ln2.
- B(s) = ζ(s) − 1 − 2Σ_k 2^{-k}S_k converges for Re s > 0.
- Check against direct sums: s = 3 agrees to 10 digits; s = 2 and 1.5 differ by the truncation tails.

**Residues.** D(x) ≈ Σ_ρ 2 Re[R_ρ x^ρ] with R_ρ = −Y(ρ)/(ρ ζ′(ρ) ζ(ρ+1)), where Y = A for Dx and B for Dy.
Least-squares fit of F/√x on the first 12 γ_k, plus the construction's dyadic terms:
- First eight zeros: median deviation of |R| below 1%, maximum 2.6% (M), 3.9% (Dy), 1.8% (Dx); phases within 0.024, 0.043 and 0.009 rad. M is the control (known 1/(ρζ′(ρ))). Zeros 9–12 are noisier.
- Dy: γ₁ 0.0191/0.0192, γ₄ 0.0204/0.0206 (strongest, as seen); phases within 0.03 rad up to γ₈.
- Dx (dyadic x·periodic part fitted jointly): γ₁ 0.0500/0.0499 … γ₈ 0.0091/0.0090; phases within 0.01 rad.

**The Riemann content of the physical dipole is fully predicted by the geometry**, through A(ρ) and B(ρ).

## Scattering (2026-12-01): `moments.py 1e6` (14 s) -> results/moments.json

The two-colour field φ = Σ_S sign(S)·1_S telescopes to the indicator of the even-depth visible phase.
So the scattering amplitude is F(q) = ∫φ e^{−iq·r} = F₀ − i q·P + …: small-q scattering is the signed
moments.

**Infinite packing, analytic.**
- area F₀ = 1/ζ(2) = 0.60793;
- first moments P_x = −A(2)/(ζ(2)ζ(3)) + 1/(2ζ(3)) = 0.35109, P_y = 0.32194.
- The partial sums at x = 10⁶ agree to 2·10⁻¹⁰ (area), 1·10⁻⁸ (P_x) and 1·10⁻¹⁰ (P_y).

**Finite resolution 1/x (a manufactured packing): how the moments converge.**

| quantity | tail × x^β, flat | frequencies |
|---|---|---|
| area | β = 3/2 (0.16–0.18) | γ₁…γ₈, same weights as M |
| P_y | β = 3/2 (0.07–0.09) | γ₁…γ₈, Dy weights (γ₄ strongest) |
| P_x | β = 1 (0.010–0.011) | 2π/ln2 = 9.06, 18.12 |
| P_x minus 12 dyadic harmonics | β = 3/2 (0.09–0.11) | γ₁–γ₄, γ₆, γ₈ recovered (γ₅, γ₇ fall below the peak threshold) |

**Physical reading.**
- In small-q scattering of a packing made to resolution 1/x, the area and the vertical moment approach
  their limits as x^{−3/2}·(Riemann log-periodic).
- The horizontal moment approaches its limit as x^{−1}·(shelf log-periodic, period ln2 in ln x), so it
  is anisotropic, with the Riemann term one half-power further down.
- Large q is the incoherent fractal law q^{D−4} (waves: slope −2.22 vs −2.27); signs cancel in |F|²,
  so the zeros do not show there.
- The zeros are a finite-resolution, coherent (small-q) effect.

## Prior art (2026-12-01, web search by subagent; details in this list, absence-of-evidence only)

**Known:**
- the count x^D with ζ(D) = 2 (Kalmár 1931; Hille 1936; Chor–Lemke–Mador 2000);
- even − odd = M(x) (1/ζ = 1/(1 + (ζ−1)));
- the (−1)^F reading of μ (Spector, CMP 127, 239 (1990), doi:10.1007/BF02096755; Julia's primon gas 1990);
- complex dimensions (Lapidus–van Frankenhuijsen 2013, doi:10.1007/978-1-4614-2176-4);
- RH as an inverse spectral problem for fractal strings (Lapidus–Maier, JLMS 52, 15 (1995));
- the "Möbius string" Σμ(j)δ_{1/j} with geometric zeta 1/ζ (Herichi–Lapidus, arXiv:1305.3933), which is
  1-D and signed, not a self-similar set;
- flat 1/n packings (Meir–Moser 1968; Tao arXiv:2202.03594);
- the Gauss-map transfer operator (Mayer, CMP 130, 311 (1990));
- discrete scale invariance (Sornette, Phys. Rep. 297, 239 (1998)); diffractals (Berry 1979).

**No hits found for:**
- the recursive dyadic-shelf packing;
- a self-similar 2-D packing whose two-colour count is M(x);
- det(1 + L_s) = ∏ ζ(s+d)^{d+1};
- C(s) = −A/(ζ(s)ζ(s+1)) and its continuation;
- a geometric object whose scattering shows the zeros as log-periodic frequencies.

## Open
- Short note 2026-12-01, rewritten the same day: note/note.tex (revtex PRE, 5 pp). Known results are K1–K5 in Sec. II only; new = packing, determinant, positions, moments; Sec. VII = physical examples (weight, balance point, moment of inertia, charged plate, transparency, rearrangement, size of effects). Not submitted.
- quadrupole.py (6 s): the vertical second moment's tail goes as x^{-3/2} with peaks at the zeros. Physical moments of every order are dominated by 1/ζ(s), because positions are O(1); the ζ(s+d) channels are only the self-shape corrections (corrects the earlier 'each order settles one step faster').
- Effect size: area tail ≈ 0.17 x^{-3/2}, so at x = 100 it sits in the 4th decimal place (not the 3rd).
- Direction-resolved F(q) at intermediate q (between the moment and Porod regimes): not computed.
- Citations marked UNVERIFIED by the subagent (Meir–Moser pages, Kalmár, Mayer DOI) need checking.

## Other splitting rules (2026-12-01): `lchi.py` (5 s), `sr_recursion.py` (1 s) -> results/lchi.json, sr_recursion.json

General rule: ratios r_i inside each cell, one-generation series f(s) = Σ r_i^s (or E[U^s + (1−U)^s] for random
splits, with s conjugate to the area threshold). Unsigned count 1/(1 − f), signed count 1/(1 + f).

**χ₄-signed packing** (weight (−1)^depth ∏χ₄(n_i); even n carry weight 0):
- Signed count = μ(n)χ₄(n) exactly to 10⁶, so the generating function is 1/L(s, χ₄).
- Spectra peak at the zeros of L(s, χ₄) (6.02, 10.24, 12.99, 16.34, …). 14.13 is not among the peaks.
- Predicted residues for the first eight zeros: 1/(ρL′) for the count, −B_χ(ρ)/(ρL′(ρ)L(ρ+1)) for the
  vertical dipole. Median deviation 0.7% / 0.5%, largest 3.8% / 2.5%, phases within 0.03 / 0.01 rad.
- B_χ is continued with the shelf sums written as Hurwitz differences at shifts ±1/4 mod 4.

**Scale-rich recursion, uniform splits** (Cowan; the SR model's area law): f = 2/(s+1).
- Unsigned (s+1)/(s−1): mean count 2x − 1 (MC: exact to 0.1%).
- Signed (s+1)/(s+3): mean 1/3 + (2/3)x^{-3}. MC with 3000 trees agrees within 1.5 standard errors at every x.
- A rational function: **no complex exponents, no oscillations in the mean.**
- The signed count of one realisation fluctuates with standard deviation ∝ x^{0.497}, a random walk of
  size √x. This is the "1/2" as noise, whereas Mertens has √x size deterministically, with the zeros as
  its spectrum.

**Fixed Pisot splits** (classes/: r = θ^{-p}, 1−r = θ^{-q}): u = θ^{-s}, signed 1/(1 + u^p + u^q).

| split | (Re s, frequency in ln x) of the signed count |
|---|---|
| golden (2,1) | (0, 4.352): exactly periodic, values 1, 0, 0 repeating in log_τ x (checked by direct division) |
| (3,1) | (1, 8.219), from the root u = −θ^{-1}: the signed count grows like x, alternating; (−0.5, 3.362) |
| plastic (3,2) | (0.680, 4.570), (−1.359, 11.172) |
| (4,1) | (0.523, 8.091), (−0.523, 2.822) |

- Every fixed split gives a rational function of u = θ^{-s}: finitely many exponents, repeating
  periodically in frequency, and no zeta zeros.
- The balance between even and odd generations can be perfect (golden), of size x^{0.68} or x^{0.52}
  (plastic, (4,1)), or absent (3,1).

## Synchronization / stochastic resonance (2026-12-01): `detune.py` (0.4 s) -> results/detune.json

**Locking reading.** In t = ln x the zeros are oscillators with frequencies γ and a common growth rate Re ρ = 1/2
(amplitude locked). Detune the signed rule:
- weight z per generation in place of −1: exponents are the roots of ζ(s) = 1 + 1/z, i.e. a-points of ζ, known
  (Bohr–Landau; Levinson 1975);
- or a fraction p of uniform random splits mixed into f.

Either way the locking breaks:
- z = −0.95: Re of zeros 1–8 = 0.44–0.48; p = 0.1: 0.37–0.46.
- |z| > 1 moves them right, e.g. z = −1.1: 0.54–0.62, so they grow faster than √x.
- First order, with δ = z + 1: Δρ = −δ/ζ′(ρ). The checked slopes −1.25 (zero 1) and −0.49 (zero 6) match
  the numerics.
- **The zeros loudest in M(x) (residue 1/(ρζ′(ρ))) are the most sensitive to detuning (1/ζ′(ρ)).**
- Higher zeros are displaced less (zero 50: 0.489, zero 200: 0.485 at z = −0.95), consistent with a-points
  clustering near 1/2.

**Stochastic resonance: no.**
- There is no threshold nonlinearity acting on a weak signal.
- Randomness in the rule does not add noise on top of the zeros; it moves them off the line (p above).
- The only "noise helps" analogue is dithering the resolution cut, i.e. a random cut-off per square. On average
  it is a smoothing kernel in Perron's formula, deterministic and known (smoothed explicit formulae). It
  suppresses the ringing of the sharp cut and the high zeros, and its width is a bias–resolution trade-off,
  not a resonance.

## DSP resonator bank (2026-12-01): dsp/bank.py (107 s), dsp/chirp.py (2 s), dsp/figs.py -> note/fig3.pdf
- Bank: H(ω) = Σ g_n h(ω/n), h = u²/(1 − u² + iu/Q), Q = 5 (relative displacement of a base-driven
  oscillator), N = 10⁵, ω ∈ [20, 2000], stepped sine.
- Prediction H ≈ −Σ ĥ(−ρ′)ω^{ρ′}/(zζ′(ρ′)).
- **h is causal**: ĥ(−ρ) ≈ 10⁻¹⁰ for Im ρ > 0, so each zero appears only through ρ̄, as one sign of frequency
  in ln ω. (My first fit compared the wrong sign; fixed.)
- z = −1: amplitudes of zeros 1–3 within 1% (0.966/0.966, 0.338/0.337, 0.188/0.189); envelope rates ≈ 0.
- z = −0.95: rate −0.064 predicted, −0.063 measured. z = −1.05: +0.061 predicted and measured.
- Zeros 4–6 are noisier: rates off by up to 0.08 at zero 6.
- Chirp, N = 50, κ = 0.005, ZOH state space, lock-in with a 25 s window: |Z − H̄| median 3.4% of rms|H|
  (95%: 9.5%). The deviation falls slowly with κ (7.7%, 5.6%, 4.8%, 3.9% relative for κ = 0.01 … 0.00125).

## Kuramoto reading (2026-12-01): kuramoto_zeros.py (34 s) -> results/kuramoto_zeros.json
- The zeros are a Kuramoto ensemble at zero coupling: frequencies γ, weights a = 1/|ρζ′(ρ)|, mean field M/√x.
- They are synchronized in amplitude (common growth rate), not in phase.
- Order parameter for 60 zeros:
  - incoherent value (Σa²)^{1/2}/Σa = 0.23;
  - largest excursion, excluding the trivial alignment near t = 0 (the residue phases are all ≈ −π/2):
    0.597 (t ≤ 10³), 0.624 (≤ 10⁴), 0.675 (≤ 10⁵).
- This is Kronecker recurrence: under linear independence M/√x is unbounded (Ingham 1942), and the Mertens
  conjecture fails (Odlyzko–te Riele).
- There is no coupling, hence no Kuramoto phase transition. Detuning moves growth rates, not phases.
- Added to the note, Sec. VIII, with K9.
