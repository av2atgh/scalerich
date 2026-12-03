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
