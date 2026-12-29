# ising/ — Ising model on recursively partitioned lattices

Started 2026-12-27. Question: does a ferromagnet with coupling J inside domains and pJ (0 < p < 1) across
the walls of a recursive partition have a phase transition besides the paramagnetic-ferromagnetic one?
Convention: H = - sum J_ij s_i s_j (minus sign = ferromagnet), periodic boundaries, J = 1.
ℓ = sqrt(mean domain area); c = pℓ; Tc0 = 2.2692 (Onsager).

## Answer so far
1. Fixed ℓ, fixed p > 0: one thermodynamic transition expected (argument, not a full proof for the random case).
   All bonds are ferromagnetic: no transition in a nonzero field (Lee-Yang), and at zero field the order
   is percolation of one infinite FK cluster. The domains' own ordering is a rounded specific-heat peak that grows with
   ℓ, not with system size.
2. ℓ -> infinity at fixed c = pℓ: two transitions. Domains order internally at Tc0; the domains then act as
   superspins with K_ij = c (ℓ_ij/ℓ) m1(T)^2 / T, m1 = exact free-edge magnetisation (McCoy-Wu), and align at
   T2 < Tc0 given by c m1(T2)^2 / T2 = kappa_c. kappa_c is a property of the domain contact graph only.
   In between: ferromagnetic domains, no net magnetisation (superparamagnet of domains).
   pℓ -> 0: no global order at fixed T > 0; pℓ -> infinity: T2 -> Tc0.
3. Zero-temperature dynamics (domains >= 2 sites wide): every up/down assignment of the domains is a strict single-flip
   minimum for all p < 1 (corner spin: 2 inner bonds against 2p). The sign of the local field does not depend
   on p in (0,1), so T = 0 single-flip dynamics is identical for all p < 1 and changes only at p = 1.

## Evidence
- Code checks (`check.py`): Onsager energy, edge magnetisation within 1%, local minima in 50 random patterns per rule.
- Periodic squares, c = 1: predicted T2 = 1.683 (no free parameter). Binder crossings (64 vs 256 domains,
  read by eye/interpolation) ~1.52, ~1.61, ~1.65 for ℓ = 8, 16, 32.
- Specific heat (squares, ℓ = 16): peak 1.13 -> 1.15 when the system doubles; ~0.9 at ℓ = 8. No visible
  feature at T2: magnetisation / susceptibility is the observable.
- Random (SR) partition: kappa_c ~ 0.21-0.24 (200 samples, crossing drifts down with size) against 0.4407 for squares.
  For c = 0.5 this gives T2 ~ 1.63-1.71. Direct crossings are far lower (~1.2 at ℓ = 32): thin domains
  converge slowly. `magnify.py` settles it: same 12 partitions magnified, Binder gap to their own superspin
  model at T = 1.6 is .24, .17, .055, .017 for ℓ = 8, 16, 32, 64.
- Quench from random state (`quench.py`, 4 samples): identical frozen states for p = .1-.95.

Fig: `fig_two_transitions.pdf` (`figures.py`).

## Prior art (searches 2026-12-27; abstracts/snippets only, full texts not read)
- Ordering in two steps is known: modular networks (arXiv:0903.4529); arrays of Ising boxes joined by channels
  with an effective superlattice coupling (Abraham, Maciolek et al., arXiv:1405.5367, 1707.00458); rounded peak + lower
  critical point in Ising strips (Au-Yang & Perk, arXiv:1806.00873).
- Voronoi grains: Zheng, Gross & Li, Physica A 355, 355 (2005): exponents insensitive to the boundary fraction, Tc shifts.
- Not found: Ising on recursive partitions. The possible novelty is what the partition rule does, not the two steps.

## Next
1. Universality class of the T2 transition. SR wall lengths P(ℓ) ~ ℓ^-3 suggest wall correlations ~ r^-2, i.e. a = d = 2:
   exactly the Weinrib-Halperin borderline in 2D (scaling estimate, untested; cf. arXiv:1602.07229).
2. Rule 'cell' (uniform pick of the cell, implemented, not run): typical domain size diverges, broad contact lengths;
   candidate for a smeared or multi-step transition instead of a sharp T2.
3. Field-driven hysteresis and wall pinning (closest to real domain walls).
Real magnets also need dipolar energy/anisotropy to form equilibrium domains; this model has only pinned walls.

## Correction (2026-12-27, user's remark on finite-size scaling): the 'sr' rule drifts with L at fixed ℓ
FSS runs (scan.py, superspin.py) do iterate further as L grows, at fixed mean area ℓ^2. For 'grid' that is enough.
For 'sr' (random cut axis) it is not: `shapes_drift.py` shows the area distribution is stationary but domains get
thinner and wall length per domain / ℓ grows 3.05 -> 5.09 from 64 to 16384 domains (fitted slope 0.09; the moment
equation gives T^((sqrt5 - 2)/2) = T^0.118 asymptotically). So the wall-bond density is not constant, and the 'sr' values
kappa_c ~ 0.21-0.24 and T2 ~ 1.63-1.71 are PROVISIONAL: no size-independent kappa_c is established (it may drift to 0).
Unaffected: grid results, zero-T argument, and magnify.py (fixed 64 domains, ℓ grows; tests the superspin mapping, not FSS).
Fix: choose the cut axis by shape. 'side' (cut side w with prob w/(w+h)) and 'long' (cut the longer side)
have constant wall length, aspect ratio and thin fraction over the same range. Rerun FSS with 'side' first.

## Barkhausen jumps (2026-12-27; barkhausen.py, bark_scan.py, bark_size.py, bark_T.py, bark_H0.py, fig4.py)
T = 0, quasistatic field, Gaussian random field of std sigma, jump size S = spins reversed at one field value.
- p = 0: one domain = one jump. S follows the domain-area distribution: KS distance .010 ('side'), .005 ('cell');
  'grid' a single size. So the rule sets the law: near-exponential (area pick), broad (uniform pick), single (grid).
- p > 0: a reversed domain triggers its neighbours; mean domains per jump 1, ~2.7 (p/sigma=.4), ~4 (.5), ~7 (.6), then
  system spanning (finite-size limited). Depends on p/sigma for sigma = .2-.4 up to ~.5; sigma=.4 departs above.
  Independent of l at fixed p/sigma (l = 16, 32, 64). Reason: reversal nucleates at a corner (field 2+2p, lowered by 2p per
  reversed outer neighbour) and the spread of corner thresholds is ~ sigma.
  => avalanches are set by p/sigma, the equilibrium T2 by p*l: different parameters.
- T > 0, no random field, l=16, c=1 (one partition for the ramp, three for zero field):
  ramp, T=1.2 (<T2) and 1.9 (T2<T<T1): domains wider than 8 switch ~once (1.00, 1.15). T=2.6: no bistable domains, 'switches' are fluctuations.
  zero field: T2<T<T1 spontaneous jumps, rate falls ~exponentially with the domain SHORT SIDE, so the jump-size law is
  weighted to narrow domains and is not the area distribution. T<T2: only domains a few sites wide switch.
Known context: RFIM / Barkhausen avalanches (Sethna-Dahmen, Durin-Zapperi reviews). Not found in a brief search: jump law tied to a
partition rule. No demagnetising field in the model, so no self-organised steady-state noise.
Open: is there a sharp threshold p_c/sigma for spanning avalanches, and exponents there?

### Power-law jumps (bark_power.py, bark_demag.py; T=0, sigma=.3)
- Inherited (p=0): partition where each new daughter is frozen (never divided again) with probability q gives n(a) ~ a^-(2-2q), q<1/2
  (live moment factor per generation 2(1-q)/(s+1) = 1 at s = 1-2q). Measured jump exponents on [100,3000] sites:
  1.784(15), 1.523(15), 1.268(20) for q = .1, .25, .4 (theory 1.8, 1.5, 1.2). The 'cell' rule is broad but curved, not a power law.
- No demagnetising field, 65536 domains: p/sigma=.7 cutoff ~80 mean domains; p/sigma=1: tau ~1.2-1.5 from 3 to 1000 domains, few events (767),
  finite-size limited; p/sigma=2: one system-spanning avalanche. Threshold between .7 and 2 not located.
- EXTENSION, not in the user's model: demagnetising term +(k/2) N m^2 (H_eff = H - k m; kap = 2k/N per reversed spin). p/sigma=1: effective tau 1.2-1.4
  over 3-300 mean domains at kap=1e-6; p/sigma=2: ~1.0; cutoff grows as kap falls. Exponent drifts with window and p/sigma: no universal value claimed.

## T2 class, final numbers (2026-12-27; analyze.py, logfits.py; rule 'side', contact graph up to 256 per side)
kappa_c = 0.351(1). Pair 128-256: U .620(4), xi/L .95(4), eta .243(5), 1/nu .934(35); 1/nu rises .844 -> .934 with size.
Consistent with 2D Ising + logs; slope alone does not separate logs (chi2 2.5/3) from a power 1/nu = .91 (3.7/3); C ~ ln L rejected (14/3), lnln ok.
Two-point interpolation at 256 gave spurious eta; couplings .350 and .351 added on the same samples.
Full spins l=8, p*l=1: T=1.547(2), eta .257(8), 1/nu .95(8), U .628(4) (24 samples at the largest size, needs more).

## Barkhausen with demagnetising field (bark_2d.py). User decision 2026-12-27: keep the field, keep the division rules unmodified (no 'halted' rule).
tau (S^-tau exp(-S/S0)) near H_c at p/sigma=1: .82, 1.05, 1.10 for delta = 1e-5, 3e-6, 1e-6 ('side'); 1.04, 1.15, 1.22 ('cell'); ~.8 at p/sigma=2, <.6 at 3.
Experiments: several exponents, not one. 3D 1.50 / 1.27; 2D 1.33 (dipolar) / ~1.1 (line tension). See Table I of manuscript.tex.

manuscript.tex: first draft 2026-12-27 (numbers in numbers.tex, refs from mkbib.py + accent fixes by hand).

## Scaling collapse of the demagnetised jumps (2026-12-27; collapse_run.py, collapse.py, collapse_scan.py, fig_collapse.py)
P = S^-tau f(S delta^Delta), shape-free fit, L=2048, l=8, sigma=.3, delta 3e-7..3e-5. SUPERSEDES the exponential-cutoff fits above (.8 at p/sigma=2 was an artefact).
p/sigma=2: tau/Delta = 1.17/.74 side, 1.18/.76 cell, 1.18/.77 sr, 1.17/.72 angle -> tau partition-independent; Delta spread .72-.77 exceeds the ~.01 errors. Line tension 2D: 1.11/.75.
side vs p/sigma: tau 1.35, 1.21, 1.17, 1.12, 1.07 at 1, 1.5, 2, 2.5, 3; Delta .67-.74. L=1024 agrees with L=2048 at p/sigma=1.
Theory: tau = 2 - mu/(d_w+zeta), Delta = (d_w+zeta)/(d_w+mu) (Durin-Zapperi 2000; dipolar 2D gives 4/3 as in Vazquez & Sotolongo-Costa 2000).
Rule 'angle' = true scale-rich rule (random site, random angle): stationary (wall length/domain constant). p=0: ~2.2 jumps per domain at any sigma (.03-.3), slanted-wall
lattice geometry, so no one-to-one area law. p/sigma=1: no collapse. T2 / kappa_c NOT done for 'angle'.

Fig. 2(b) specific heat resampled for l=32, 64 (cpeak.py; 12 and 5 samples): peaks 1.37 and 1.69, conclusion unchanged.

## One drifting tau or two classes? (flow.py, front.py; results/flow.txt, front_?.txt)
Local tau below the cutoff, windows S/a 1-4,4-16,16-64,64-256: p/s=1 side .93 1.16 1.25 1.30; cell 1.08 1.21 1.28 1.32; sr .97 1.21 1.32 1.49. p/s=1.5 side .84 1.00 1.02 1.10; p/s=2 side .75 .97 1.07 .89.
Box dimension of the external wall at m=0 (b=8..256): .7: 1.11->1.49; 1: 1.07->1.26; 1.5: 1.02->1.24(6); 2: 1.01->1.07; 3: 1.0. angle 1: 1.18->1.47; angle 2: 1.02->1.08, last 1.29(12).
-> two regimes (fractal / compact front). Threshold not located; 1.5 undecided. Local slope at p/s=2 (~1.0) is below the collapse value 1.17.
CORRECTION: p/s=2.5 and 3 exponents withdrawn (0-12 jumps at delta 3e-7, local slopes .4-.8 at p/s=3 not a power law with tau 1.07).
Conjecture (unchecked at source): tau=1+(d_e-1/nu)/D, Delta=D/(D+1/nu); line d_e=1,D=9/4,1/nu=3/4 gives 1.11/.75; 2D percolation with accessible perimeter d_e=4/3,D=91/48 gives 1.31/.72.

## Threshold, larger L and 3D (bark_nd.py, run_nd.py, thr.py, thr_rules.py, exps.py, figs_bark.py; results/exps*.txt, thr.json)
Threshold = largest jump at delta=0 covers half the sample. 2D L=512..8192: .992 1.073 1.159 1.226 1.28(3); limit not reliable (1.35-1.7 or log growth).
3D L=64..384: .418 .441 .461 .475; c - A L^(-1/nu) with nu=1.41 gives .49 (nu 1-2: +-.02) -> sigma/p ~2.0, RFIM R_c=2.16. A log also fits.
By rule at L=1024: side 1.06, sr 1.05, cell 1.03, angle 1.50 (explains the failed collapse of 'angle' at p/s=1).
Collapse: 2D p/s=2 L=8192 tau 1.16(1) Delta .75; 3D p/s=1 L=384 1.36(1) .74; a=512 1.39(3) .76(2). Local slopes: 2D ~1.0, 3D 1.23-1.33 -> systematic ~.1 on tau.
Theory (Rosso 2009, checked at source): 1.115/.75 and 1.2735/.69; direct simulation 1.08(2), 1.30(2). SUPERSEDES the 'two classes' reading: p/s=1 in 2D is below/near the threshold.
Largest sizes have only 2-3 samples. Manuscript restructured (restructure.py, one-off): phase diagram + Barkhausen; T2 finite-size scaling moved to Appendix B.

## Depinning tests and roughness (rough.py, rough_test.py, width.py, width_fit.py, nucl.py, fig_depin.py)
Nucleated share of domains: <1e-3 for p/s>=1 (2D), >=.5 (3D). Delta(2-tau): 2D .30 -> .63 (theory 2/3), 3D .26 -> .52 (theory 1/2) with increasing p/s.
zeta from width ~ L^zeta, seeded contact-only front, pinned configurations, windows .25-.45 L: 2D 1.04(2)/1.02(3)/1.20(3) (envelope), .98/.98/1.18 (mass) at p/s 1/1.5/2; 3D .92(2) .89(2) .89(2) at .5 .7 1.0;
3D 1.5: 1.18(3) but pairs fall 1.44 1.15 .97 (flat front at small L, not asymptotic). Elastic: 1.26 / .753. RFIM wall in 2D: 1.14 global, .57 local (Zhou-Zheng), zeta=1 asymptotic (Drossel-Dahmen).
Spectral zeta ~.6 in 2D (overhangs). Spectral estimator reads low in 3D (.62 for true .75): not used for 3D.

## Limit sigma -> 0: disorder from the walls only (nofield.py, nofield2.py, limit.py, limit_fit.py; 2D, area-weighted; user's question)
sigma=0 strictly (ties broken at 1e-5, delta*a >> sigma): no power law. p<1/2: domains reverse one by one (jump = domain area). p>1/2: flat lattice facet, jump = one row of L spins (3D: one layer).
Limit p/sigma -> inf at fixed delta/sigma, seeded contact-only front, L=2048, 5 samples: statistics independent of sigma for p/s >= 3 and identical for p=.15 and .3: tau 1.18(4), Delta .81(4). p=.45: 1.10(2), .84(10), not clean.
Grid control (p=.3): no power law, large facets only. So recursive walls + vanishing tie-breaking field give depinning avalanches; the grid does not.
Level order changes at p=1/3 (3-p vs 2+2p) and p=1/2: p-independence holds only for p<1/3.
CHECK p/sigma as the only control parameter: p:sigma = .6:.3, .3:.15, .15:.075 -> tau 1.16 1.17 1.17, Delta .75 .72 .72; p/s=1.5: 1.23 1.23; p/s=1: 1.35 1.37. OK.
Line degree law (gamma=3, scalerich paper) is not inherited by the jumps: slopes ~1.1, not 2-3.

## zeta in 3D with more samples (n = 260, 180, 74 at L=128, 256, 384)
zeta .88(1) at p/s .7 and 1. Last pair 256-384: .78(6) in windows 2-3, .89(8) in window 4, .88(6) in window 1: the drop towards .753 is not robust.

## Vanishing-field limit in 3D and with random angles (limit_nd.py, angle_p.py, angle_pc.py)
3D side L=256 p=.1: tau 1.36 1.34 1.33 1.33(3), Delta .72 .79 .84 .77(5) at p/s 1 2 5 100. L=128: 1.30(4), .67(10); p=.1,.2 same statistics. Grid: none.
2D side p=.3 p/s=30: L=1024 1.15(6)/.82(6), L=4096 1.19(2)/.84(1).
'angle': p is a SECOND control parameter. p/s=100: p=.6 1.10(3)/.82(9); .45 1.26(5)/.66(4) (cost 1.7); .15,.3 no clean scaling (slopes 1.7-1.9, filled .35).
Threshold at sigma->0: sharp step at p=1/3 (.331 -> 1%, .336 -> 100%), all L; = crossing of 3-p (flat wall) and 2+2p (nucleation). sigma=.1: .347 .363 .368 .380; sigma=.2: .364 .390 .401 .429 (L=256..2048).
CORRECTS the earlier 'threshold p/s=1.50 for scale-rich' (that was p=.45 at sigma=.3).

## FSS collapse of xi/L and U at T2 (fsscollapse.py; Fig. 7a,b)
Joint fit, R>=32: log form kc .3508(1) B .70(28) chi2 46/16; power 1/nu .917(7) 48/16; pure Ising 98/17. R=8,16 deviate in xi/L. chi2/dof ~3: corrections remain.

## Review of text, code and data (2026-12-27)
Code: tests/test_avalanche.py (order()+jumps() = brute force, 2D+3D; no-back-flip assumption: 0 in 2D, <5e-6 of spins in 3D), test_mc.py (fss.mc = exact enumeration to .25%, statistical), test_collapse.py.
COLLAPSE BIAS: synthetic jumps: tau 1.11 -> 1.18-1.22; 1.27 -> 1.29-1.35; 1.5 -> 1.48; Delta within .02. Slopes off by -.11..+.06. So 1.16 (2D) and 1.36 (3D) are upper estimates near tension values.
Limit sigma->0, 2D: Delta .84(1) (L=4096) vs .75(1) at p/s=2; same seeded front gives .72-.75 at p/s=2, so not the geometry of the front. Text corrected ('same exponents' only for tau). Delta(2-tau)=.68, .52.
limit_nd.py now merges its json (parallel runs overwrote each other). limit_side_d3_L128 rerun: 1.26(6)/.69(5).
References: 51 DOIs match Crossref (volume, year). Puppin checked at source: 1.10(5). Ryu 2007 checked at source: tau 1.32(6), 1.28(5), 1.24(5), 1.15(5), 1.04(5) from 20 to 35 C, a continuous variation; they compare with 4/3 (dipolar) and 1 (tension).

## Prior art on Barkhausen noise without random fields (2026-12-27, both papers read)
Vives & Planes PRB 50 3839 (1994): 2D, iid Gaussian bonds (some antiferromagnetic), sigma_c=.44, power law at critical disorder. PRB 63 134431 (2001): 3D, iid anisotropy axes, frustration, consistent with 3D RFIM class.
Ours (user's framing): disorder = the structure that fragments the material; mesoscopic, correlated, not independent at each site; all bonds ferromagnetic; power law up to the demagnetising cutoff, no critical tuning. Grid with the same J,pJ: none.
Not tested: whether correlated walls differ from the same number of weak bonds placed at random.

## Control: weak bonds without the partition (null_walls.py, p/sigma=100)
2D L=4096 p=.3: side 1.21(2)/.84(1); scattered bonds 1.20(1)/.67; wall segments moved at random 1.52(1)/.67(6). 3D L=128 p=.1: side 1.26(6)/.69(5), scattered 1.26(6)/.73(1). 2D L=2048 p=.6 p/s=2: scattered 1.14(1)/.71(1).
=> the power law needs a non-periodic arrangement, NOT the partition. Partition: smallest jump (P flat below one domain; scattered goes down to a few spins), Delta in 2D, weak-coupling jumps. Segments 1.52 unexplained, one p only.

## What separates the partition from scattered weak bonds (discriminate.py; unseeded, delta 1e-5 in 2D L=1024, 3e-5 in 3D L=96, 4 samples)
Weak share of jump boundaries, partition / scattered (chance .14 in 2D, .27 in 3D): 2D p/s=.3 .98/.38; 1 .98/.28; 2 .61/.17; 3 .39/.16. 3D .3 1.00/.43; 1 .96/.35; 2 .35/.27.
Share of jumps < a/4 (count): 2D p/s=.3 .12/.83; 1 .06/.45; 2 .03/.08. 3D .04/.79; .05/.58; .05/.52.
Boundary of cycle 1 found again in cycle 2 with NEW random fields: 2D .77/.20, .33/.09, .14/.04; 3D .80/.37, .60/.29, not separated at p/s=2.

## Do repeated boundaries imply correlations in time? (spectra.py, spectra_check.py)
No. Signal dm/dH in two cycles, 2D L=256 / 3D L=48: r = 0 within .01 when 10% or 100% of the random-field variance is renewed, all frequency bands, partition and scattered. Positive control: frozen field r=1. Renewing 1e-4 of the variance (1% of the amplitude) already leaves r .01-.21, while 83-99% of boundaries return; at 1e-2: boundaries .93/.75/.49 (partition, p/s=.3,1,2), .57/.44/.35 (scattered).
Spectrum inside a cycle: weakly increasing with frequency (log slope .07-.7), similar in both; jumps are instantaneous here, so the high-frequency spectrum of an experiment (inside jumps) is NOT modelled.

## Fig. 7 of the paper (fig8.pdf; tell.py, fig_tell.py; one panel since 2026-12-27, boundary fraction only): how to detect the structure. In Sec. VI, after 'Role of the structure'. Boundary fraction reaches chance at p/s=3 (2D), ~2 (3D).

## Experiments read (2026-12-27)
Papusoi 2015 (exchange between grains tuned 1.1->.26 erg/cm2, MFM domains shrink) and Urbach 1995 (part of the avalanches repeat in a strongly pinned alloy): cited. Im 2009 (CoCrPt, single-grain nucleation, tau 1->1.47, jumps random between cycles, attributed to heat not grain boundaries) and Kim 2003 (same area, jumps differ every cycle): read; Im not cited. Wu 2008 APL 93 152514 is a SIMULATION, do not cite as experiment.
No experiment found that compares jump boundaries with the microstructure.

## Mean field for T_2 (mf_network.py)
kc^MF = <b>/<b^2>, b = perimeter/l (Leone et al. 2002 with weights). Grid .25 (exact .441), side .176 .174 .170 at L/l=16,32,64 (simulated .351). USED in the paper (Sec. on known results: .25 and about .17); the Bethe estimate is not (network has short cycles): quenched MF and Bethe thresholds drift down with size (localised on long walls). Above T_1 the MF ordering is an artefact for p<1.

## Real-space RG on the tree of cuts (rg_tree.py; inquiry, not in the paper)
Merge siblings, last cut first: t=tanh(kappa L_cut m1 m2). sqrt2 rectangles: K* = atanh(sqrt2-1) = exact K_c, a COINCIDENCE: the actual square grid gives .376 (exact .441).
side: kc .258-.260 stable from L/l=16 to 256 (simulated .351); random axis: .17 -> .14-.15, no stable value (non-stationary partition). 1/nu ~ .65 (true ~1). Spread of ln K at kc shrinks .23 -> ~.1: disorder irrelevant in this approximation.
Better than MF in value (.17), same ratio partition/grid (.69; MF .68; simulated .80). Verdict: qualitative only.

## Programmable annealer as a test bed (inquiry, not in the paper; chip_check.py)
Pelofske et al. Sci. Adv. 12, eaeb5192 (2026), doi 10.1126/sciadv.aeb5192: hysteresis on D-Wave, +-J square lattice 32x32 open edges, 15 mK, 2000 independent samples per field value, spin-resolved.
They see "corrugations and crackling noise"; no jump-size statistics. One global gain g(t) scales ALL local fields, so a static random field is not separate from the drive: disorder enters as H(1+e_i).
Our T=0 code with that disorder, 32x32, 64 cells, reversed fraction .1-.9, 400 instances: weak share of the up/down boundary 1.00 (partition) vs .33-.56 (scattered, same weak-bond density .24).
Partly reversed snapshots are common only for p <= .2 (p=.1: 98-100%; p=.3: 18%; p=.45: 3%). NOT modelled: quantum/thermal flips, chip noise, relaxation in the final quench.

## annealer.py: the Fig. 7 test written for a D-Wave chip, tested offline only (inquiry, not in the paper)
pip install dwave-system python-sat (Ocean 1.37 in a throwaway venv). One problem = layout x stopping field. Default 2x10 layouts, 23 fields in H=1.0-2.1 J (a first grid 1.4-2.7 step .07 missed the scattered reversal at H~1.1-1.2).
32x32 grid placed one qubit per site: site restricted to nearby qubits + SAT, ~1 s on simulated Zephyr Z12 with 6% of qubits missing; also Pegasus P16. minorminer.subgraph (default settings) found none in 50 s.
tests/test_annealer.py: problem read back from qubits = independent lattice dynamics 32/32 (20 partly reversed), J sign flip caught 32/32, energy, validation, D-Wave's MockDWaveSampler accepts it.
Offline sampler is CLASSICAL (field switched off before readout is included). Weak share of the boundary, partition vs scattered, p=.1 sigma=.3:
T=0: 1.00 vs .55; 3% control error 1.00 vs .55; kT=.2J 3%: .85 vs .53 (slower sweep x~7: .94 vs .52); kT=.5J 3%: .85 vs .54; p=.2 T=0 3%: 1.00 vs .51. Layout ranges never overlap.
Not tested: anything on a real chip; the --submit path needs an account. Not modelled: quantum dynamics.

### annealer.py, second version (2026-12-27): controls
PRB 114, 214425 (doi 10.1103/mcz4-xh6z): all couplings J=1 antiferromagnetic, no weak bonds; 2D runs uncalibrated; steps survive averaging (hardware pinning recurs); 2D maps at s=.7 (now our default s).
Added: uniform lattice (scored on the walls the layout would have; expected = wall density .23), zero-field calibration of flux offsets (couplings off, response sign and size measured by a probe),
2 places on the chip per layout (displaced and turned), statistics without the 2 outer rows, sweep fixed to +-3J whatever the chip's gain range, resume without paying twice.
Offline, p=.1 sigma=.3 kT=.2J, chip with static bias and coupler errors, edge cut 2, partition/scattered/uniform:
bias .15 cerr .03: .85/.52/.25 calibrated, .85/.52/.27 raw. bias .5 cerr .05: .85/.52/.25 calibrated, .83/.51/.23 raw. Edges and places change little (<=.02).
So the contrast does not depend on the calibration in the classical stand-in. The uniform score cannot measure how strong the chip's pinning is, only whether it mimics the walls; dplace is the check on position.
tests/test_annealer_submit.py runs --submit against a fake client (estimate, run, resume). Still untested on the real service.
Default: 1380 problems x 100 reads + 22 calibration x 500. Application text said a few hundred problems: start with --layouts 2 or 3.

## Exact partition function along the tree of cuts (2026-12-29; treetm.py, treetm_run.py, treetm_fit.py, treetm_l.py, treetm_spins.py, treetm_spins_fit.py, tests/test_treetm.py)
Zero field, 2D, free outer box. State of a box = matrix S of wall-end pairs on its perimeter (Pfaffian/matchgate); sisters joined along the cut, pivots >= 1. No thermal noise.
Tests: 900 contact-graph cases and 20 full-spin 4x4 cases = enumeration; Onsager free energy to 1e-10 off K_c; square-lattice crossing 64-128 .44078 (exact .44069).
Observable D = ln Z++/Z+- between fixed opposite edges. Crossings of the mean of tanh(D/2):
- lattice partitions, 16 sites per mean side (as in the paper): .3525(3), .3511(3), .3513(2) for 32-64, 64-128, 128-256. Confirms .351(1).
- continuum partitions: .3493(3), .3471(3), .3478(3): about 1% lower. Lattice spacing effect, see wall lengths and l=4 crossing below.
- 1/nu at the largest pair .921(15) lat, .937(15) cont: does not separate logs from a power.
- full spins l=8, p l=1: T2 = 1.5458(22) (mean r), 1.5446(26) (median D), pair 16-32; Monte Carlo 1.547(2).
Output of treetm_l.py (l, L/l, wall length per domain; l=0 continuum) and l=4 crossing:
4 32 inner wall length per domain / l 2.1582996826171876 0.0005405372427057205
0 32 inner wall length per domain / l 2.262258906641968 0.003572653755428546
4 64 inner wall length per domain / l 2.19044677734375 0.0005338599773804067
16 32 inner wall length per domain / l 2.230692138671875 0.002629606505113927
l=4 median D 32-64 0.3645484841951772 0.0004995794284259667
l=4 mean r 32-64 0.3645999973467786 0.00035422427253230753

Conclusion: crossing 32-64 = .3646(4), .3525(3), .3493(3) for spacing l/4, l/16, 0: shift ~ 1/l. kappa_c x (wall length per domain at L/l=32) = .787, .786, .790: the lattice loses wall length, that is the shift.
So .351(1) is the value at l=16; continuum limit about .348(1).

## Code cleanup (2026-12-29)
Figures of manuscript.tex: figs_ms.py (fig1-3), figs_bark.py (fig4, 5), fig_temperature.py (fig6, was fig4.py), fig_depin.py (fig7), fig_tell.py (fig8),
`python figs_frozen.py .031 .228 1.49 .4` (fig9, 10; needs pymatching and ../spinglass/results). Tables: collapse_run.py + collapse_scan.py (rules), limit_*.py, null_walls.py (vanishing fields), figs_ms.py + analyze.py + logfits.py (T2).
Deleted as superseded or outside the paper (in git history, last present in commit 39ef11e): fig_collapse.py (still wrote fig5.pdf over the paper's figure), figures.py, scan.py, superspin.py, magnify.py, quench.py, rg_tree.py, chip_check.py, bark_2d.py, bark_demag.py,
the 'halted' rule, tau() and the main of bark_power.py, the main of barkhausen.py; in ../spinglass flow.py. Sections above that name them are the record of the results; their files in results/ were kept.
tests/test_avalanche.py claimed to check the seeded fronts but did not; it now does (limit.py, limit_nd.py, rough.py against brute force, 2D and 3D).
