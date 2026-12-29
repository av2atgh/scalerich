# Recursive partitions with antiferromagnetic walls (p<0). Started 2026-12-27, from ../ising (p>0)
**STOPPED 2026-12-29 by the user. Kept as a record; open lists below are not to be pursued.**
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
