# Index test, fixed before any run (2026-11-25). Third-party code: luluxing/waves_of_misery_in_R-tree @7a0edba (Xing et al. PVLDB 2022), XXL library, read before building.
T1 (d=1). Hilbert R-tree, defer=1, Min_max_factor 0.5, uniform points, bulk-loaded at fill 0.9 with ~300 pages, inserts to 64x. b = leaf capacity reported by the code (several block sizes).
 Observable y(n)=leaf pages/points. Fit on n in [2N0,64N0]: y=c0+c1/n+n^-k(A cos w ln n+B sin w ln n)+ second harmonic with 4k,2w. k,w free. 4 insertion seeds.
 Prediction: k=kappa(b), w=omega(b) from predict.py (no free parameter). PASS: k within 15% for every b with kappa<1, slope of ln k on ln b = -1 +- 0.15, w within 2%.
T2 (split noise). Same at b~160 and ~320 with their Unequal_random_split, m in (.45,.4): U mixture of Beta(j,n-j). PASS: k within 20% (where kappa<1). FAIL if uneven splits do not raise k.
T3 (d=2, the new part of the paper). R*-tree (axis by least margin sum, half split), start ~1 page, 60 seeds, to ~2^11 pages; one-line log of split axis added (only change to their code).
 N = leaf splits, D = (x splits)-(y splits). Reference: index.py model simulated on the same range and number of seeds. PASS: at capacity ~90 Var D/x grows over the last factor 4^2 as in the model
 (exponent within 0.15) while Var N/x does not (exponent <1.15); at capacity ~30 both exponents within 0.15 of 1. FAIL otherwise.
Known: T1 threshold/decay follows from known d=1 theory (Chern & Hwang; Yao fringe analysis); the test is of applicability to real code. Only T3 tests the paper's own result.
Deviations logged below.
- Before any run: leaf law for this code is Beta(j,b+1-j), a=(b+1)/2 (all keys stay in leaves); predict.py already uses it (an earlier text said b/2+1).
- T3 result with registered 60 seeds (seen 2026-11-25): cap 94 passes (D 1.22 vs model 1.36, N 1.02); cap 30 FAILS (D 1.18, limit 1.15). T3 as registered = FAIL (narrow).
- Replication declared after seeing this: 240 NEW seeds (61-300) at caps 30 and 94, same analysis and criteria, reported alongside; not a replacement.
- T1/T2 crashed first on decimal comma (locale); rerun with -Duser.language=en. T2 uses caps 126 and 254 (nearest available).
- User remark 2026-11-25 (during runs, after T3): judge recursive division as a first approximation. Registered verdicts stay; effect sizes and trends reported with them.
- 2026-11-25 scheduling fault: the replication (t3b) did not start for 48 min after T2 ended, because the session's watcher process matched the name the queue waited for. No run affected.
- 2026-11-25 T1 and T2 complete (4 seeds each). T1 = PASS on all three criteria (largest deviation of k +13% at cap 510; slope -0.96; w within 1%). T2 = PASS (k ratio 0.92 at m=.45, both caps; the two m=.4 cases have kappa>1, outside the criterion). Tables in RESULT.md.
- 2026-11-25 replication t3b (240 new seeds) seen. cap 30: N 1.01 [.96,1.06] (model .98), D 1.19 [1.09,1.29] (model .98 [.90,1.06]); cap 94: N 1.01 [.95,1.08] (model 1.07), D 1.17 [1.10,1.23] (model 1.38 [1.34,1.43]). FAIL on both criteria (cap 30: D 1.19 > 1.15; cap 94: D off by .21 > .15; first 60 seeds had passed at 94). Orientation exponents do not depend on capacity between 30 and 94.
- Earlier reading "ordering right, effect ~.15 too small" (60 seeds) is WITHDRAWN: it rested on 1.18 vs 1.22, which the replication does not reproduce. Seed bootstrap (t3_boot.py) added after seeing the data, descriptive only.
- 2026-11-25 CORRECTION after seeing T2: predict.py used split ranks floor(m n)..; the code uses ceil(m n)..floor((1-m) n) (Tree.java splitMinNumber/splitMaxNumber, Constant(m), Constant(1-m) in HilbertRTree). Registered theory kept in predict_registered.py. T2 ratios: registered .92 .89 .92 1.03, corrected 1.01 1.00 1.00 1.03 (126 .45; 126 .4; 254 .45; 254 .4). T2 passes either way. T1 (even) unaffected.
- 2026-11-25 diagnostic after seeing T1 (t1_510_check.py): the +13% at cap 510 is the registered fit, which has only two harmonics; with 3, 4, 6 harmonics (decay h^2 kappa) the ratio is 1.01-1.02 at any window, and cap 254 goes from 1.00 to .97. Registered numbers kept as the result; diagnostic reported with them.
