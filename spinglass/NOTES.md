# Recursive partitions with antiferromagnetic walls (p<0). Started 2026-12-27, from ../ising (p>0)
**2026-12-29: stopped, then reopened by the user the same day for one question only: the 2D glass transition near T=0 (section at the end). Jumps and 3D stay closed.**
Question: ferromagnetic cells, antiferromagnetic coupling across the walls (e.g. antiphase boundaries; to be checked in the literature). Order between cells? Barkhausen jumps?

## Rigid-cell model (cells.py; valid for T well below T1)
E = sum_walls w s_i s_j, w = wall length. Mean cell area 1, box RxR, x glued by one extra wall, open y. Needs pip install pymatching (throwaway venv).
Every junction of a recursive partition joins 3 cells -> odd number of AF walls -> every junction frustrated. Ground state = minimum-length set of walls with odd parity at each junction (matching), exact.
Periodic grid: bipartite, not frustrated; at zero field equivalent to |p| (argument, not simulated).
Tests: = enumeration for 216 small systems, both boundary conditions; areas, wall lengths, parities.
Pitfalls: np.resize repeats instead of padding; pymatching aborted in add_edge at sample R=6 seed 613441 - parallel/closed walls are now merged by hand and it runs, but that sample has none, so the cause is NOT identified.

## Domain-wall energy at T=0 (stiffness.py, fit.py, run3.sh; R=4..96)
R>=16, side-proportional rule:
- AF walls: theta -.269(16), d_f 1.282(5). unsatisfied share of wall length .172.
- same cells, random +-: theta -.264(17), d_f 1.296(6). share .143.
- 2D Gaussian spin glass: theta -.2793(3), d_f 1.27319(9) (Khoshbakht & Weigel, arXiv:1710.01670). d_f still drifts down with size here.
-> theta<0: no order between cells at T>0; consistent with the 2D spin-glass class, T_SG=0, without random signs.
Random-axis rule (R=4..96, few samples above 32): dE 1.75(3), 1.70(6), 1.78(12) at R=16, 24, 32, no clean power law; that rule is not stationary (wall length per area grows).
Prior art: Weigel & Johnston cond-mat/0701550, AF Ising on planar random graphs: T=0 spin-glass phase, quenched. So the T=0 glass is not new by itself.

## Open
Barkhausen jumps for p<0 (needs dynamics with back-flips); 3D (cells meet along edges; T_SG>0 possible; matching does not apply); finite T check on the spin model; literature on antiphase boundaries in magnetite.

## Barkhausen jumps for p<0 (jumps.py, scan_jumps.py; T=0, flips may go back)
Flip m->m+-1 feels the demagnetising field at m+-1/2; without the 1/2 a spin flips back and forth forever. Walls taken from ../ising walls() (seam included).
Tests: p>0 = ../ising code; p<0 = brute force, 36 cases, back-flips included.
Cell area 64, sigma .3, delta*N=1, reversed fraction .1-.9. Size in mean cells, flip-weighted: 2D partition p=.6: 1754, .3: 111, 0: 1.7, -.1: 1.7, -.3: 1.5, -.8: .84. Grid the same: 118 (.3), 1.0 (0), .89 (-.3), .50 (-.8).
p=-.3: 98-100% of flips in jumps touching one cell; unchanged for L=1024, delta 20x smaller, sigma=.1, cell area 256, and 3D (99%; p=.3 there: 3400 cells). Back-flips <=1.3%.
-> AF walls remove the power law; the jump law is the cell-size law, for the partition and for the grid. Jumps alone do not show the frustration.

## Literature (abstracts and search results only unless stated)
- Zhang et al., J. Alloys Compd. 749, 134 (2018), doi 10.1016/j.jallcom.2018.03.161: cluster spin glass ~27 K in Ni50Fe21Ga29 attributed to frustrated magnetic domains separated by antiphase boundaries, with some theory. CLOSEST; full text needed.
- "Room-temperature exchange bias from antiphase boundary induced exchange frustration in single-phase Fe3O4" (2026), doi 10.1016/j.revmat.2026.100262: title only.
- Moreno et al. arXiv:2001.01766: atomistic model of antiphase boundaries in magnetite; frustration/junctions not found in its text by keyword.
- Voogt et al. PRB 57, R8107 (1998): superparamagnetic behaviour of structural domains in ultrathin magnetite films.
- Coupling sign depends on the boundary type (first principles, sciencedirect S1005030221007945).
Not found: AF Ising on 3D Voronoi/partition cells; Barkhausen jumps with AF boundaries.

Read 2026-12-27 (pdfs in ~/Downloads, text searched, not read end to end):
- Zhang 2018: experiment only. "Theoretical investigations" = Vogel-Fulcher and power-law fits of the freezing temperature and stretched-exponential aging. No spin model, no geometry, no junctions. Glass attributed to random distribution of antiphase boundaries (conclusion).
- Xian et al. 2026 (Fe3O4 nanoparticles): exchange bias to 850 K; frustration argued locally, spins canted at the boundary; no model; they say conventional spin-glass behaviour is unlikely in their sample.
CONDITION for our mechanism: three mutually shifted domains must meet. With only two translation variants the domains are 2-colourable and AF walls are not frustrated. Variants (own counting, to check): B2->L21 two, A2->L21 four, spinel film on rock salt more.
sg.py 2D: R=16 NOT equilibrated below T~.9 (g and xi differ between the last two time bins); no conclusion from it yet.

## 3D glass test (sg.py, crossings.py, collapse.py; tempering on cells, periodic; T in units |p|J m1^2 per unit mean contact area) - PRELIMINARY, more samples running
Pairwise xi/R crossings, T>=1.2 runs: 4-6 2.06, 6-8 1.46, 8-10 2.17, 10-12 1.32 (found in 47% of bootstraps): scatter = too few samples (120/110/60 at R=8/10/12). R=12 not equilibrated below T~2.3.
Joint fit, one scaling function: Tc 1.4-1.85, 1/nu .3-.6 depending on window and quantity (3D Edwards-Anderson from memory: 1/nu ~ .4). Tc=0 fits worse everywhere, strongly with R=4 included; with R>=6, T<=2.4 only chi2 23/16 against 14/15: not decisive.
Random signs on the same cells: same curves within errors (R=4,6,8). 2D: crossing slides .52 -> .18, as it must (Tc=0).

### 3D, all runs in (samples 1500/500/420/220/120 at R=4/6/8/10/12) - supersedes the preliminary numbers
xi/R crossings: 2.05 (4-6), 1.58 [1.47,1.75] (6-8), 1.71 [1.56,1.87] (8-10), 10-12 unusable (R=12 equilibrated only above T~2.3; found in 24%).
Joint fit R>=6: xi/R Tc 1.58 [1.45,1.64], 1/nu .54 [.43,.62]; g Tc 1.59 [1.39,1.69]. Tc=0: chi2 47/16 against 0.9/15 (xi/R), 38/16 against 6/15 (g). R=4 has visible corrections (Tc 1.8 from xi/R, 1.45 from g).
-> finite Tc ~1.6(1) favoured. chi2 values are indicative: temperatures of one sample are correlated. Tc=0 tested only as a power law (T R^(1/nu)), not an exponential xi(T).
Needed for a paper: R=10,12 equilibrated at T<=1.6, >=500 samples each, more decades of time, random-sign control at the same sizes.

## 2D at T>0, exact (2026-12-29; exact.py, ddjoin.c, exact_run.py, exact_fit.py, tests/test_exact.py)
Tree-of-cuts partition function (../ising/treetm.py) on the cylinder of cells.py, walls counted relative to the exact ground state of each boundary condition, 32-digit arithmetic (C).
dF = F_P - F_AP. T in |p| J m1^2 per unit wall length. = enumeration in 548 cases (AF and random signs, T >= .1) to 2.5e-9.
Rounding error, from solving each system upside down: negligible at T>=.17 for R<=32 and T>=.24 for R=64 (R=64, T=.17: 20% of runs off by >1e-3; T=.12: not usable). Relative to 'all equal' instead of the ground state the entries overflow already at R=32.
Results (3000..160 samples, R=8..64, T=.17..1.36; samples with a cell around the cylinder removed: it touches itself across the seam, trivial energy; results/exact_fit_*.txt):
- <|dF|> falls with R at every T: T=.24: 1.258 -> .616, T=.96: .679 -> .014 for R=8 -> 64.
- dF/T = f(u R^(1/nu)), u = T exp(cT): T_SG free gives +.008(33) (T<1.4, R>=16), -.02(5) (R>=12); 1/nu .245(10), c -.37(2), chi2 50/31 (R>=12).
- Without the correction c: T_SG = +.05..+.13, 1/nu .32-.43, depends on the window, worse chi2 (93/31): artefact of corrections to scaling, and incompatible with theta<0.
- 1/nu over windows .22-.285 (T_SG=0): agrees with -theta = .269(16) (T=0) and .2793 (2D Gaussian glass). Not sharper than the T=0 value.
- Random signs, same cells, R=8,16,32 only: 1/nu .20-.26, same behaviour, small sizes.
-> side-proportional rule: T_SG=0, xi ~ T^-nu with nu ~ 3.7.

## Other partition rules at T=0 (theta.py, theta_fit.py; cells.partition2)
Question: is there a rule with theta >= 0 (glass at T>0 possible)? New rules = enumeration in 635 cases.
Ground states, spanning samples removed (results/theta_fit.txt), theta from the mean, R>=16; y = growth exponent of the area-weighted domain size L_a / of the length-weighted wall length L_w (scale.py, R=16..64):
- side -.261(17), y 0/0. | random axis: flat, +.05(2), bad chi2 (11/3), y 0/.62. | cell .25(3), y .64/.30. | cellrandom .25(4), y .64/.65.
- frozen q=.1 +.70(4) (median .46), y .95/.36; q=.25 and .4: 1.00(1), y ~1/.8-.95 = a few domains of size ~R, trivial scale invariance.
- Every rule with theta>=0 has a wall or domain scale that grows with R. dE/L_a falls or is constant for cell and frozen rules.
Fixed T>0 (growth.py, R=8,16,32, few samples 30-260; exact.py extended to these rules, = enumeration 538 cases):
- random axis: mean dF falls at T>=1 (T=1: 1.09(8), .82(10), .54(14); T=2: .37, .14, .07) -> no order.
- cell: grows at T=1 (2.9(2), 3.2(4), 4.6(8)), T=4 (1.3(1), 1.8(4), 2.4(6)). frozen .1: grows at T=2 (1.8(2), 3.2(5), 5.8(10)), T=4, 8. -> large domains lock together at T>0.
Reading: glassy (frustrated) frozen order at T>0 is possible in 2D for rules with broad areas, but driven by walls that lengthen with R; no size-independent T_SG shown (cell: expected to rise with R; frozen: expected order at any T<T1; both arguments, not measured). Not a cooperative transition of identical-scale moments.
Not checked: more samples, larger R at T>0, whether small q has a threshold, random signs on these rules, random angles.

## Threshold in q for the frozen rule (frozen_geom.py, theta.py, growth.py; 2026-12-29)
Counting: live area ~ R^(-4q), live-cell number ~ R^(2-4q): frozen cells cover everything for any q>0, but only beyond R ~ e^(1/4q). Question = does the live remainder contain closed loops around the cylinder (cf. Mandelbrot fractal percolation)?
P = prob. frozen cells connect bottom to top (1-P = live loop); b = bottleneck wall length of the best path. Spanning removed. Contacts = cells.walls and duality checked in 600 cases, 0 failures.
- Geometry, R up to 512-1024: q=.02 P flat .055, .03 flat .10, .04 rises slowly .154->.27(3), .05 .19->.45(5), .06 .31->.79, q>=.08 -> 1. b (median) bounded at q=.02,.03 (1.3, 1.4), ~R for q>=.1. q_c about .04, bracket .03-.06.
- T=0 (results/theta_fit_frozen.txt), theta of the MEDIAN dE: q=.02 -.07(4), .05 +.12(4), .1 +.59(9) (R>=24), .2 +.91(3). The mean misleads at small q: a fraction P of samples has a cell of size ~R, so it tends to theta=1 for any q>0.
- Exact T>0 (growth_frozen*.txt, R=8,16,32, 490-5000 samples), median dF at T=2: q=.02 .124,.015,.001; q=.05 .225,.118,.058; q=.2 2.1,4.1,8.2. T=4, 8 same directions. NaN = rounding (low T, large R).
Reading: threshold of geometric origin. q<q_c typical sample has no order at T>0; q>q_c locked at any fixed T tested (up to 8). Below q_c a finite fraction of samples stays locked (no self-averaging).
Open: q_c precise value, exponents, q=.05 undecided by the spins at R<=32 (median rises at T=0, falls at T>0), equality of the spin and geometric thresholds.

### Update 2026-12-29 (evening): full characterization; supersedes "q_c about .04" above. In ising/manuscript.tex Secs. IV E, F (figs 9, 10; ising/figs_frozen.py)
- **q_c = .031(2)**. Two-parameter problem (frozen_rc.py; 513 cases vs direct search): live cells blocked at random with prob. f. Sizes cross at f_c(q): .504(1), .480, .454, .422, .407, .391, .369, .347, .317(6) for q = 0, .005, .01, .015, .0175, .02, .0225, .025, .0275. No crossing for q >= .035. q=0: triangulation, 1/2 expected.
- q_c from the zero of the smallest slope dP/dlnR (rc_end.py): .0306-.0315 (R>=64), .029-.031 (R>=128).
- End of the line at f* ~ .25(5): sqrt + linear term chi2 2.2/6 at q_c=.031 (rc_shape.py); pure sqrt fails over the whole line (64/6); a cubic polynomial fits as well (3.5/5), so the shape alone proves nothing.
- Crossover size (crossover.py): ln R_x = c + b (q-q_c)^(-1/2), chi2 .9-1.6/2, q_c .0325(15), .0315(16), .028(2). A power law fits only with q_c .041-.044, excluded by the slopes (positive for all f at q >= .035).
- p>0 (ferro.py, enumeration 216 cases 3e-14): 1/kappa* (median D = 1), R=8,16,32,64: q=0 2.56, 2.67, 2.81; .02 2.65, 2.90, 2.99; .1 3.3, 4.0, 4.8, 6.1; .2 4.1, 6.3, 10.8, 19. Crossing of medians 16-32 at q=.02: T 3.12 -> kappa_c .32.
- First attempt, polynomial flow fit of P(R) (flow.py, deleted 2026-12-29, last in commit 39ef11e), is NOT reliable: q_c .013-.043 with the fit range.
- Prior art: krapivsky2000 (freezing exponents, no self-averaging), chayes1988, broman2010 (discontinuity). No paper found on contacts in partitions by cuts (short search).
Open: spins just above q_c (R_x too large), T_1 persistence argued not measured, 3D, whether the discontinuity is exact.
