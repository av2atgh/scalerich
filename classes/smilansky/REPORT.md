# Smilansky's Kakutani results read as applied physics (2026-12-04)

Papers in `~/Downloads/smilanski`: arXiv:1805.02213 (uniform distribution, frequencies), arXiv:2108.05956
(JMAA 2022: explicit frequencies, gap density, Remarks 2.6 and 2.8), arXiv:2512.23079 (BD iff r_α ∈ {1, 3/2, 2, 3, 4}).
Object: 1D α-Kakutani junction sets at unit density, as a layered stack or as point masses on a string.
Splits labelled (p, q): α = θ^-p, 1 − α = θ^-q; δ = ln|λ₂| / ln θ. Control: "random stack" = the same gaps in random order.
Code `kak.py`, `run_*.py`; figure `results/smilansky_physics.pdf`; data `results/*.json`.

## Map: result → observable
| Smilansky result | Observable | Physical reading |
|---|---|---|
| BD theorem (2512, Thm 1.1; Solomon) | number variance σ²(L), S(k→0) | long-wavelength scattering, ∝ k² S(2k) at weak contrast |
| gap density (2108, Cor. 2.7) | layer thickness / span distribution | local resonances; thickness contrast bounded by 1/α |
| error terms ≥ 1/ln^k (2108, Rem. 2.6) | sample dependence of σ²(L) | reproducibility of nominally identical samples |
| Poisson-like pair correlation (2108, Rem. 2.8) | g(r), S(k) against the random stack | is a generic split just a random stack? |

## Findings
1. **Commensurable splits: σ²(L) ∝ L^2δ, S(k) ∝ k^(1−2δ).** The measured slopes match 2δ for all six
   non-Pisot splits tested (within 0.01). The four BD Pisot splits stay bounded, and (5,1) grows like ln L.
   Fig. (a), (b).
2. **The BD line is physically soft; δ = 1/2 is the sharp line.** At L = 3×10⁴, σ² of (5,1) is about 4 times
   that of (4,1), and both lie orders of magnitude below a random stack. The qualitative change is at δ = 1/2,
   where S(k → 0) goes from vanishing (transparent at long wavelength) to diverging. Among coprime pairs
   with p ≤ 40, 17 have δ < 1/2: the five Pisot splits plus (4,3), (5,2), (5,3), (7,2) and (q = 1, 6 ≤ p ≤ 13).
   δ → 1 as p grows, so this set is also finite.
3. **Generic splits are anti-hyperuniform.** For α = 0.3, σ² ∝ L^1.5 at large L, and S(k) rises as k → 0.
   This matches the discrepancy Ω(L / ln L).
4. **Generic splits do not self-average.** Over six samples (N, threshold phase), σ²(2×10⁴) spans a factor of 8
   for α = 0.3 and ±6% for (5,4). Fig. (c). Mechanism: a supertile of length ℓ holds ℓ/H (1 + ε(ℓ))
   points, with ε a few per cent. For commensurable splits ε is log-periodic and the supertiles of one level
   share a few lengths. For generic splits supertiles of one scale come in many lengths, and the spread of ε
   between them decays only like a power of 1/ln ℓ (Remark 2.6). Consequence: two nominally identical
   generic samples can differ by an order of magnitude in long-wavelength scattering.
5. **Remark 2.8 holds only coarse-grained.** Bin-averaged g(r) for α = 0.3 equals the random-stack value
   at every r; in 0.05-wide bins it stays spiky beyond 20 spacings (spread 0.4 against 0.01). Fig. (d).
   Against the random stack, S(k) of α = 0.3 is 2–4 times lower for k > 0.03 and 4–7 times higher for k < 0.01.
   A generic stack is quieter than a random one at short wavelengths and louder at long ones; the
   crossover is at wavelengths of several hundred spacings.

## Checks and caveats
- Exact transfer matrices (mass-loaded string, m = 0.2) agree with Born k² S(2k) for the random stack at
  k ≥ 0.3. At low k the localization length exceeds the sample (≈ 5×10⁶), and heavy masses (m = 10)
  renormalize the medium (k_eff = k√(1+m)), so Born fails there: low-k claims rest on S(k) only.
- Patches of one interval, not tilings of R; windows in the middle half. S(k) is log-bin averaged
  (Bragg peaks enter as weights); the (2,1) floor near 10⁻⁸ is numerical.
- 1D only. Aligned 2D grids are products, so they inherit the 1D classes; 2D shape substitutions are not done.

## For the reply to Yotam
- Incommensurable splits do have distinctive physics: anti-hyperuniformity and, above all, non-self-averaging
  long-wavelength fluctuations, a direct reading of Remark 2.6.
- Physically, the dividing line is δ = 1/2 (hyperuniform or not), a larger finite set; the BD exceptional
  set is a soft distinction inside it.
