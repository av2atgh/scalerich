# Waves (log-periodic modes) in 2D recursive division — probe 2026-11-25, uncommitted

Largest-first = threshold rule: every cell with area > 1/x is cut. x^rho, rho roots of 2E[U^s]=1, Beta(a,a) fractions.

1. Cut count N(x): depends on areas only, so the 1D threshold (Re rho=1/2, a_c=59.55) holds for any geometry-independent
   split law, in any dimension. By construction, not a separate test.
2. Long-side cuts: E sum_leaves w^p h^q is conserved for any roots p,q of 2E[U^s]=1. With bounded aspect the modes are
   s=(p+q)/2; leading (1+rho)/2, frequency pi/ln2. Threshold a_c=29.85 (2D), 19.92 (3D, formula (rho+d-1)/d, NOT simulated).
   Seen in D = vertical - horizontal cuts; N does not couple to it. Operator (theory.py) confirms to 4 digits.
   Simulation (sim.py, dmean.py): var exponents and local Re of E[D] approach prediction; early windows are biased high
   (a=200: local Re .951 -> .929, pred .926). Mean-D single-mode fits at a=120,200 have bad chi2 (early times): do not quote.
   Conserved sum checked by MC at a=45 for long-side and coin orientation (3000 trees, +-0.02).
3. Centroid cuts (non-GIA), polygons, largest-first: random angle Re rho=.804 (iid-fraction prediction .761: correlations matter).
   Perp to major axis ('regular', first cut at random angle): effective Re .92-.95, still drifting up; NO asymptotic exponent.
   From an exact square it is plain halving (deterministic).
4. Area-weighted selection (continuous time): number of cuts is Poisson(t) exactly, no waves; for exact halving the wave in
   t*E[sum A^2] has relative peak-to-peak 1.3e-5 (gamma.py).
Files: theory.py sim.py poly.py poly2.py bal.py modes.py modes_root.py dmean.py gamma.py; results/
(poly.py stops at the deterministic balanced rule; use poly2.py.)
Prior art to check before any writing: Dean & Majumdar 2002, Janson & Neininger 2006, multidimensional/cuboid fragmentation.

## Manuscript (2026-11-25): manuscript.tex, 7 pp, revtex, pdflatex+bibtex; figures.py -> fig/fig1-3
Prior art checked by web search only: Dean & Majumdar 2002 (Re=1/2 criterion), Janson & Neininger, Chern & Hwang (areas);
no source found for side waves under longest-side cuts. 3D now simulated (sim_d.py). Beurling/Lyndon identity checked (beurling.py).
Variance of D is a scaling argument, not a proof. Open: d=3 finite-x bias, area-weighted effect on D, centroid-long-axis exponent.

## Square rule with Riemann zeros (2026-11-25), Sec. VII C, Fig. 4
Squares of side l/2, l/3, l/4,... in each square (shelves); #even depth - #odd depth with side >= 1/x = Mertens M(x) (zeta_rule.py, checked to 1e6).
Total count: roots of zeta(s)=2, D=1.729 (Kalmar). Restates RH, proves nothing. Positive-weight rule with these waves: open.
No prior source for the square construction found by web search (Lapidus 2008 proposes the search). Kalmar 1931, Julia 1990, Lapidus 2008 and
Odlyzko-te Riele 1985 bib entries are from memory, NOT checked; Spector and Meir-Moser checked on Crossref.
results/manuscript_v1.tex = version before this section. Table I now has three columns.

## Physical properties (2026-11-25), Sec. VII D, Fig. 5 (physics_rule.py, results/physics.log)
Signed sums S_alpha -> 1/zeta(alpha): area 6/pi^2 (visible dark phase), perimeter 0 (PNT), number = M(x) (RH bound). Strings: only the fundamental
survives; drums: gcd(p,q)=1 modes, no boundary term. Scattering slope -2.22 vs -2.27 (single raster). Conduction computed, left out (packing-dependent).
References: Kalmar, Julia, Lapidus 2008, Odlyzko-te Riele now checked (Crossref/search); Edwards 1974 and the RH announcement not.
results/manuscript_v2.tex = version before this section.

## Restructure (2026-11-25): Sec. II holds all known results; Secs. III-VII only new material, citing Sec. II by equation. Version before: results/manuscript_v3.tex.
