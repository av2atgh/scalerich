# Halving noise (2026-11-25) — the focused paper; ../manuscript.tex (long RH version) is archive / book material
sigma_c = sqrt(d) (ln2)^{3/2}/(4 pi) ~ 0.046 sqrt(d); orientations d, counts d=1. laws.py (exact roots, 4 laws within ~10%), sim.py, figures.py; data also from ../results/sim_d.json, poly2.json.
Two-point split law is an exception (fixed ratio). Threshold noise tau: variance factor exp(-(Im s)^2 tau^2) confirmed (results/sim.log).
Area-weighted: no exponent resolved to x=2^18 except weak rise of D at sigma=0.025. No measured sigma of a real divider found (two web searches).
Open: orientation noise, rearrangement, real data (bio/ may hold splits: Willis, Refahi), proof of limit law of D.

## Meristem measurement (2026-11-25): meristem_extract.py, meristem_sigma.py, meristem_checks.py -> results/meristem.txt
Willis 2016 SAM L1, 6 plants, 964 two-daughter divisions (of 2245; slope<.7, volume-consistent). Repeatable split noise (4 h repeat, covariance):
sigma_area .095+-.002, sigma_volume .107+-.003; segmentation noise <= .017; every plant .095-.12; every filter subset >= .095.
Critical .046 (counts), .065 (2D), .080 (3D): meristem is OUTSIDE. Exact roots from empirical area law: area Re -1.04, side 2D -0.02.
Long-axis rule is good: median angle 8 deg, 88% < 30 deg (median aspect 1.40). Growth noise over a cycle gamma=.187 (upper bound, includes
segmentation and positional rate differences; censored films) = equivalent split noise .093, NOT in the model. tau: sd ln V_div .175; size-control slope .31.
manuscript.tex still says 'no measurement of sigma in a real divider': now outdated, not edited.

## Data search (2026-11-25, web; criteria fixed first: no/known growth, cut near long axis, size threshold, published split or data, >=1e3 pieces or many replicates)
Manuscript now holds the negative meristem result (Sec. VII, Fig. 4, Table II; backup results/manuscript_v1.tex), by one agent; text reviewed.
Lead 1 parcels on the US survey grid: search snippet (paper not identified, ResearchGate 403) says forest parcel areas peak at 4,8,16,32,65 ha, attributed to
 recursive halving/quartering. Wisconsin statewide parcels V12: 3.56M records, 1.6 GB, free, yearly V1 (2015)-V12 (2026), DEEDACRES/GISACRES fields (schema PDF read).
 Control: metes-and-bounds states. Caveat: halving by law, quartering; sigma ~ trivially small, peaks need no theory.
Lead 2 opening joints/sequential infilling (d=1): Hobbs midpoint model -> multimodal, flaws -> log-normal (Narr & Suppe 1991, snippet only); Rives 1992 exp->lognormal->normal;
 Schopfer (PDF read): midpoint fracture dominates at high T/tau (spacing range factor 2), lower T/tau -> wider, bimodal. Prior art for 'noise blurs halving' in d=1: must be cited.
Lead 3 stretched brittle films / fibre fragmentation (d=1): lab-controlled; no measured break-position scatter found; fibres: break positions uniform at some stages.
Lead 4 drying cracks (Bohn 2005 I, II; 1620 domains): only abstracts readable; split position not found.
Dropped: Volvox (cleavage partly asymmetric), zebrafish/Xenopus cleavage (timer, not size, before MBT), S. aureus (no size data), droplets (designed), ice wedges (no split data).
Luck 2024 (Physica A 643, 129821): uniform splits, entropy log-periodicity; NOT prior art on noise threshold or orientations (read about half verbatim).

## Wisconsin parcels (2026-11-25): parcels/ PREREG.md, RESULT.md. H1 (area coherence decays 2x side) REJECTED: ratio 0.61 registered, 0.99 without truncated window.
Mixture (legal halving + everything else), not diffusive split noise. VT control keeps area heaping without side coherence.

## 2026-11-25 (later)
Parcels added to manuscript (Sec. VIII, Fig. 5, abstract, intro item 6, discussion); 8 pp; backup results/manuscript_v2.tex.
Mercury drops (Sotolongo-Costa, Moreno-Vega, Lloveras-Gonzalez, Antoranz, PRL 76, 42, 1996; Crossref OK; abstract only): log-normal -> scaling, Bethe percolation.
 de Oliveira et al. cond-mat/0612367 repeated it: two power laws, 4 decades (film), single impact, spheres (no orientation), plotted only. Not a size-threshold cascade; d=1-type (sizes) at best.
LEAD: index pages. Leaf of 2t keys split at median: mass fraction Beta(t+1,t+1) (uniform keys). index.py: thresholds at capacity ~118 (N), ~58 (D, 2D), ~38 (D, 3D): sim matches
 (d=2 t=44 D 1.355 vs 1.338, N 1.02; t=59 D 1.504). Own data structure + uniform points = not independent. Real clustered points (index_real.py): short range, INCONCLUSIVE.
 Known field: waves of misery (Glombiewski 2019; Xing 2022, code github luluxing/waves_of_misery_in_R-tree), 'widen, flatten'; URS remedy = uneven random splits.
 Prediction to test on their data/code (d=1): relative amplitude of mean wave ~ n^{-59/(b+3)} (b=2t). The 1D threshold b=118 is Chern-Hwang, known for search trees.
TODO cite Narr & Suppe / Rives for d=1 joints (unread).

## 2026-11-25 (index runs complete; manuscript reframed around first approximation)
Backup results/manuscript_v3.tex. T1 PASS, T2 PASS (theory rank-range bug fixed afterwards, ceil vs floor), T3 FAIL registered, replication (240 seeds) FAIL at both capacities: orientation exponent 1.19/1.17, no capacity dependence 30-94. Earlier "ordering right, effect small" withdrawn.
cap 510 +13% = fit with two harmonics only; 3-6 harmonics give 1.01-1.02.
New title/abstract/intro, Sec. Index pages (Fig. 6, Table II), Sec. The approximation system by system (Table IV), parcels and meristem as limits.
