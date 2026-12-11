# classes/ — universality classes of recursive cell division (periodic, quasiperiodic, random)

Started 2026-11-15. Question: do quasiperiodic tessellations sit in the SR family with no change
of model? Answer: yes, through the split law (area fraction r of the low-side daughter).

## Code
- `qdiv.py` — exact rectangle divisions, rule (pick, split, 'perp'); pick 'largest' | 'area';
  split float r | ('side', r) | ('choice', r1, r2) | 'uniform'. Output keys = beyond/divisions.run.
- `shapes.py` (N_s vs T), `diffraction.py` (2D Bragg search), `axis_bragg.py`, `pisot.py`
  ((p,q) commensurate splits), `netq.py` (netstats features + crossing fraction chi),
  `mech.py` (framed periodic index, merged crossings, spanning lines m). Results in results/.
- `manuscript/` — manuscript.tex (revtex prl, no sections, pdflatex + bibtex), figs.py -> fig1-3.pdf.
  4 pp (2026-11-15 PRL format; abstract ~600 chars; refs abbreviated with DOIs verified via Crossref).

## Results
- largest-first + fixed r: areas r^a (1-r)^b in window [r_min A_max, A_max]. Commensurate
  r = theta^-p, 1-r = theta^-q (theta root of x^p - x^(p-q) - 1) -> finite shapes N_s
  (2 periodic, 4-5 golden, 8 plastic, 12-32 others); generic r = 0.3: N_s, areas ∝ ln T.
- Pisot (irrational) for p <= 7 only (2,1) tau, (3,1) 1.466, (3,2) plastic 1.325, (4,1) 1.380.
- Axis Bragg I_max (window q/2pi in [0.25, 2] sqrt T), T 4e3..2e6: golden 0.78 flat (peaks at
  Fibonacci q), (3,1) 0.41-0.47, (4,1) 0.19-0.27; plastic 0.11 -> 0.037 (undecided); non-Pisot
  and r = 0.3 decay to 0.01-0.03; uniform split ~1/N. Random-side golden keeps 0.63-0.71.
  (Fixed-q tracking is ill-posed: the division refines inside a fixed box; dropped.)
- Dual graph identical across orders: K^2 P(k>=64) 3.4-6.4, h/t ~ U^2 moments, C = 0 for all
  rectangle rules. What differs: crossing fraction chi (0.98 periodic, 0.79 golden, 0.85 plastic,
  0.75 r=0.3, 0.54 random side, 0 random splits) -> spanning lines m ≈ 1.4-1.9 sqrt T.
- Index (T = 1e3, alpha 0): deterministic splits <n> 1.6-1.9 at every density = pinned value
  (stretch dominated), T-independent; random side 2.8 (rho .1), ceiling 3.1/3.6/4.5 at
  T = 300/1e3/3e3 (m ~ T^0.22 -> n_max ~ T^0.14, measured 0.16); uniform split 5.5, ceiling ∝ T^1/4.
- Manuscript reframed 2026-11-15 as "Universality classes of recursive cell division": one dual-graph
  class; four order classes (periodic / quasiperiodic (Pisot) / multiscale / random); elastic classes by
  mu in m ~ T^mu, n_max ~ T^((1/2-mu)/2): mu fitted .51/.46/.50/.51 (det.), .23 (random side), 0;
  pinned-n exponents -.01 (golden), .16 (side, pred .14), .249 (uniform, pred .25).
- Message: order and high index exchanged through m. Rectangle members fourfold only (eta .6-.7).

## Open
- plastic Bragg weight at larger T; Bloch edges on Fibonacci approximants; cut angles from a
  finite set beyond the axes (pinwheel-type rotational order).
- New refs: DOI, title, journal, volume, pages verified via Crossref 2026-11-15 (not the cited statements).

## Two-layer golden chain: TBIC test (2026-11-26, `tbic_golden.py`) — prompted by double-mirror stacked TBIC Letter
Layer = 1D golden r-splitting (r = tau^-2), tight binding t_S = 1, t_L = 0.5 on split points; two identical
layers, interlayer c (even/odd sectors H1 +- c); wide-band lead (Gamma = 1) on the right end of both layers;
swap broken by layer-2 on-site detuning delta*U(-1,1). -> results/tbic_golden.json, tbic_golden_ensemble.json
- Word = Fibonacci exactly (N = 1597); four largest gaps at IDOS {m/tau} mod 1, m = +-1, +-2 (gap labels).
- Left-edge states in every main gap across phason windows (N = 300, 200 windows); energies cover
  38% (main gaps) and 8% (small gaps) of the gap: partial spectral flow, full sweep not shown.
- Edge mode E0 = -0.487 (main gap), scan c: E0 + 2c in a gap -> width 1e-17 for all delta (ordinary bound
  state); in a band -> width 0 at delta = 0 (BIC) and > 0 for delta > 0.
- 20-seed median width (band targets c = 0.24, 0.70): delta .003/.01/.03 -> 3e-8/5e-7/8e-6 and 3e-8/7e-7/2e-5,
  ~delta^2.4-2.8; at delta = 0.1 it falls (5e-7, 6e-10), probably detuning localises the odd continuum.
- Uniform scaling of layer 2 (H1 -> (1+delta) H1) commutes with H1: no leakage. Not a valid test of protection.
- Reading: the stacking mechanism carries over to the quasiperiodic class with Fibonacci gap labels in place
  of the in-plane mirror. Caveat: the Fibonacci "continuum" is singular continuous (critical states), so
  widths are small and erratic. Fibonacci edge states are known (Kraus 2012; acoustic, Apigo 2019). Novelty
  would need 2D Pisot divisions (corner/hinge analogues) and a prior-art check on quasiperiodic BICs.

## TBIC comparison across constructions (2026-11-26, `tbic_compare.py`, results/tbic_compare.json)
Same stack as tbic_golden, hopping t = (l_ref/l)^a (a = ln2/ln tau), N = 300, left-edge mode in the widest
isolated gap, target = continuum window (|dE| < .05) with the largest median width to the lead, 12 seeds.
(Exponential hopping fragments multi-length chains and the 'densest level' target picks band edges: discarded.)
  rule   edge gap/bw  continuum width   edge width at delta .003/.01/.03
  SSH       .33         1.2e-2           4e-7 / 4e-6 / 4e-5  (clean delta^2)
  golden    .21         8.7e-4           3e-6 / 1e-5 / 7e-6  (saturates)
  (3,1)     .22         2e-5             <1e-15
  (4,1)     .20         2e-5             <1e-14
  (5,1)     .19         8e-6             <1e-16
  (3,2)     .06         1e-5             1e-13..5e-12
  (4,3),(5,3) .04-.05   2-3e-4           <1e-16 / 1e-9..5e-8
  r=0.3     .12         2e-9             (continuum nearly localised)
  random    .11         5e-17            (Anderson: no continuum, no BIC)
Gaps > 5% of the bandwidth (N = 1000): (4,1) 8, (5,1) 6, golden/(3,1)/(3,2) 4, SSH 2 (one gap split by edge modes).
Reading: no splitting construction beats the periodic SSH reference on a radiating continuum + wide gap;
the quasiperiodic members trade continuum radiation (1e-3..1e-5 of SSH) for several labelled gaps. The
<1e-15 edge widths of (3,1),(4,1),(5,1) are suppressed coupling to a weakly radiating critical continuum,
not better protection. Only possible advantage: several TBIC channels in one structure ((4,1): 8 gaps).

## Smilansky papers vs classes (2026-12-03; PDFs in ~/Downloads/smilanski)
arXiv:1805.02213 (Israel J. Math. 240, 667 (2020): uniform distribution of Kakutani partitions from
multiscale substitution schemes in R^d), arXiv:2108.05956 (J. Math. Anal. Appl. 516, 126535 (2022):
exact tile frequencies and gap distribution, random Kakutani), arXiv:2512.23079 (v2 2026-11-20:
alpha-Kakutani Delone set is uniformly spread = bounded displacement (BD) of a lattice iff
r_alpha = ln a / ln(1-a) in {1, 3/2, 2, 3, 4}). r_alpha = p/q in our notation.
- Our Pisot list is complete for all p, not just p <= 7: Tverberg 1960 (trinomial irreducible up to
  cyclotomic factors) + Dubickas-Jankauskas 2014 (PV trinomials x^n - x^(n-m) - 1 = four) + Smilansky
  Prop. 5.2 (|lam2| = 1 with Pisot theta forces (5,1)).
- (5,1): theta = plastic (Pisot, Meyer, Bragg peaks stand) but x^2 - x + 1 gives |lam2| = 1 and the
  discrepancy grows ~ ln L: not BD to a lattice. The other four Pisot splits and r = 1/2 are BD;
  aligned 2D grids are products X x Y, so the aligned Pisot grids are BD to Z^2 (argued, not in Letter).
- Discrepancy ~ L^delta, delta = ln|lam2|/ln theta; hyperuniformity exponent alpha = 1 - 2 delta
  (Oguz, Socolar, Steinhardt, Torquato, Acta Cryst. A 75, 3 (2019) -- recalled, verify before citing):
  (2,1) 3; (3,1),(3,2) 2; (4,1) 1.38; (5,1) 1 (log); (6,1) .74; (5,2) .54; (4,3) .38; (5,3) .06;
  (5,4),(6,5) < 0 (anti-hyperuniform); incommensurate (r = 0.3) discrepancy Omega(L/ln L).
  Relevance: low-k scattering in the homogenised wave regime (beyond/); only aligned rules are
  substitutions, anti-aligned is neighbour-dependent and outside the theory.
- Gap formula (2108, single prototile): count density of lengths x (units of the split threshold)
  [a 1(x>a) + (1-a) 1(x>1-a)] / (H x^2), H = split entropy, total 1/H. Checked for r = 0.3
  (`smilansky_gap.py`, heap, 300 log-spaced thresholds, N up to ~1e6): matches to 3 decimals per bin
  averaged over ln(threshold); per-threshold scatter ~ +-0.05; normalising by the current largest
  cell at fixed T does NOT match (bins off by up to 0.15 in count density). Fixed-T estimates for
  incommensurate members need ln T averaging (convergence ~ 1/ln^k, Remark 2.6).
  Use: span lengths of aligned grids = gaps of the 1D factors -> exact span distribution for the
  span-mode omega1 (beyond/spanmode.py); random-side rule = random substitution system -> exact
  expected frequencies.
- Open: commensurate 2D shape substitutions (Smilansky Remark 3.6) + Solomon's d-dim criterion
  (|lam2| < lam1^((d-1)/d), recalled) could make some 2D members BD where the 1D analogue is not;
  qdiv tracks leaf shapes, so the substitution matrix is cheap. Gap labels for TBIC chains from the
  PF frequencies of each (p,q).
- Letter edits: NOT applied (Letter submitted, locked until resubmission). Drafted in
  smilansky_letter_edits.md + .patch: drop "for p <= 7" (cite tverberg1960, dubickas2014,
  smilansky2025); one sentence after the Meyer argument (BD only for 1/2 and Pisot except (5,1));
  smilansky2021 -> JMAA version. Keeps 5 pp; DOIs checked on Crossref.

## Smilansky results as applied physics (2026-12-04; `smilansky/REPORT.md`, fig results/smilansky_physics.pdf)
- 1D junction sets, unit density; control = same gaps shuffled. sigma^2(L) ~ L^{2 delta} for all commensurate
  (slopes = 2 delta within .01); BD Pisot bounded, (5,1) ~ ln L (4x (4,1) at L = 3e4).
- Physical line is delta = 1/2 (S(k->0) vanishes vs diverges): 17 of 489 coprime (p,q), p <= 40; finite.
- Generic alpha = .3: anti-hyperuniform (sigma^2 ~ L^1.5), and NOT self-averaging: sigma^2(2e4) spans 8x over
  six (N, phase) samples vs +-6% for (5,4) (Remark 2.6 error terms = spread of supertile density at one scale).
- Remark 2.8 true only coarse-grained: g(r) spiky to r > 20; S(k) 2-4x below random stack for k > .03, 4-7x above for k < .01.
- Transfer matrices: Born ok for m = .2, k >= .3; low k unresolved (L ~ 5e6; m = 10 renormalizes medium). lyap3.json = failed attempt.

## EPL resubmission (2026-12-11) — `manuscript_epl/`
PRL editorially rejected the Letter. `manuscript/` stays as the PRL record; the EPL version is in `manuscript_epl/`
(OUP template oup-authoring-template, contemporary/large, vancouver.bst; EPL went to OUP for submissions after
2026-09-29: 7 typeset pp incl. refs, abstract 120-160 words, alt text under captions, Data availability / Funding /
Conflicts of interest sections, SM standalone PDF, submit at mc04.manuscriptcentral.com/epl).
- 6 pp; abstract 159 words. Structure: Introduction / Known results / Division rules / Order / Alignment / Stiffness /
  Beyond elasticity / Conclusions. Known results collected in one section (Cowan, Deshpande, Bolker-Crapo, Pisot
  trinomials complete, Meyer diffraction, Oguz 2019 sigma^2 ~ L^{2 delta}, Smilansky BD and Remark 2.6).
- Smilansky edits applied (Pisot list complete; BD only for 1/2 and Pisot except (5,1); smilansky2021 -> JMAA).
- New: density fluctuations of the order class (Fig. 2(c),(d) from smilansky/results): slopes = 2 delta within .02
  for six non-Pisot splits; 17 hyperuniform pairs for p <= 40 (recomputed); r0 = .3 anti-hyperuniform (L^1.5) and
  not self-averaging (factor 8 over six samples vs 12% for (5,4)).
- Figs redrawn at OUP widths (figs.py): Fig. 2 and 3 now 2x2; Fig. 3(d) = stretching share vs T at rho = .1.
- Cover letter: AI used for calculations and checking. No acknowledgment (citations suffice). Referees in submission_epl.md. smilansky2025 -> DCDS 61, 105565 (2027).
