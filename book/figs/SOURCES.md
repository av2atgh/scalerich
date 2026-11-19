# Figure provenance (copied; to be redrawn at book measure)
- rules_six.pdf      <- beyond/manuscript/fig1.pdf (P2 Fig. 1; beyond/manuscript/figs.py fig1)
- bst_sr.pdf         <- figs/fig2.pdf (P1 Fig. 2; figures.py)
- rules_split.pdf    <- classes/manuscript/figS1.pdf (C supp. Fig. S1; supp_fig.py)
- classes_ovals.pdf  <- classes/manuscript/figS2.pdf (C supp. Fig. S2; supp_fig2.py)
- classes_div.pdf    <- classes/manuscript/fig1.pdf (C Fig. 1)
- order_bragg.pdf    <- classes/manuscript/fig2.pdf (C Fig. 2)
- classes_mech.pdf   <- classes/manuscript/fig3.pdf (C Fig. 3)
- parallel_turnover.pdf <- bio/figs/fig2.pdf (B Fig. 2; bio/figures.py fig_theory)
- parallel_cohort.pdf   <- bio/figs/figS1.pdf (B S1 Appendix Fig. A)
# Figure provenance, Part II (copied; to be redrawn at book measure)
- p2_dual.pdf      <- figs/fig1.pdf (P1 Fig. 1; figures.py)
- p2_degree.pdf    <- figs/fig3.pdf (P1 Fig. 3; figures.py)
- p2_gamma.pdf     <- figs/fig4.pdf (P1 Fig. 4; figures.py)
- p2_paths.pdf     <- figs/fig5.pdf (P1 Fig. 5; figures.py)
- p2_mappings.pdf  <- beyond/manuscript/fig2.pdf (P2 Fig. 2; beyond/manuscript/figs.py)
# Part III figure provenance (copied; to be redrawn at book measure)
- p3_phys.pdf      <- beyond/manuscript/fig3.pdf (P2 Fig. 3; beyond/manuscript/figs.py fig3)
- p3_link.pdf      <- beyond/manuscript/fig4.pdf (P2 Fig. 4; beyond/manuscript/figs.py)
- p3_3d.pdf        <- beyond/manuscript/fig5.pdf (P2 Fig. 5; beyond/manuscript/figs.py fig5)
- p3_spinwave.pdf  <- classes/manuscript/figSW.pdf (C supp. spin-wave figure; supp_sw_fig.py)
# Part IV figure provenance (copied from bio/, to be redrawn at book measure)
- p4_wallmap.pdf   <- bio/figs/fig3.pdf (B Fig. 3; bio/figures.py fig_meristem_map)
- p4_angles_pn.pdf <- bio/figs/fig4.pdf (B Fig. 4; bio/figures.py fig_plant)
- p4_venation.pdf  <- bio/figs/fig5.pdf (B Fig. 5; bio/figures.py fig_venation)
- p4_actin.png     <- bio/figs/figS2.png (B S1 Appendix Fig. B; bio/figures.py fig_actin)

# Figures for Chapters 1-4 (book/scripts/figs_ch01-04.py; function = file name)
All drawn at 4.6 in with scripts/bookstyle.py. Fresh runs of repository engines; cache in
book/scripts/cache_ch01-04.npz (six rules, T = 2e4, seed 1, beyond/divisions.py).
- ch01_snapshots.pdf   SR division (beyond/divisions.py, seed 7) at T = 1,2,4,8,32,256
- ch01_anatomy.pdf     one SR cut on a T = 9 division (divisions.py; first seed with an interior cell)
- ch01_reference.pdf   Poisson lines, Poisson-Voronoi (scipy), Gilbert (bio/model/pargrow.py, Pi = 1e9),
                       STIT-like jump chain (perimeter selection + isotropic random line; script engine), SR
- ch01_crack.pdf       regular vs SR, T = 300 (divisions.py); schematic comparison
- ch02_step.pdf        schematic of position / angle / split on one cell (divisions._moments, _clip)
- ch02_gallery.pdf     six rules, T = 400, seed 3 (divisions.py)          [replaces rules_six.pdf]
- ch02_kappa.pdf       ('area','centroid',('perpmix',kappa)), T = 300 (divisions.py)
- ch02_split.pdf       golden split aligned / anti-aligned, first 8 cuts (classes/qdiv.py) [replaces rules_split.pdf]
- ch02_variations.pdf  angle sets, von Mises, circular field, selection A^q (script engine `div`), T = 300
- ch02_thickness.pdf   one SR division painted with lambda_t ∝ t^-alpha (divisions.py), T = 400
- ch03_uniform.pdf     offset density and F(s) (exact half-plane areas); U histograms from the cache
- ch03_linkage.pdf     T = 6 division, intervals and BST (script engine `div`, seed 12)
- ch03_arealaw.pdf     area CCDF (cache), depth mean/variance (cache), host-age ln(t/h) (fresh SR T = 2e4,
                       seed 1; mean 1.95, moments 0.666/0.497/0.329)                     [replaces bst_sr.pdf]
- ch03_equal.pdf       SR vs uniform divisions T = 500; depth and area distributions (cache)
- ch03_centroid.pdf    triangle 4/9 schematic; f histograms (cache)
- ch03_largest.pdf     golden largest-first (qdiv, T = 1000; areas 1, 0.618, 0.382 of A_max) vs SR (cache)
- ch04_corners.pdf     schematic, T junction vs side-to-side bookkeeping
- ch04_polyhedron.pdf  cube sections m = 3, 6 (schematic); m distribution from d3/results/cells.txt
- ch04_cornercut.pdf   A_lo/A_hi geometry; Eq. (4.5) for regular n-gons (1, .4413, .2318, .1362, .0866)
                       vs measured SR corner-cut frequency by n (cache; overall 0.452)
- ch04_pn.pdf          P(n) for SR, uniform, centroid, balanced, regular (cache)

# Figures for Chapters 5–8 (book/scripts/figs_ch05-08.py, bio/.venv/bin/python)
- ch05_births.pdf   — SR division by birth time with the first wall and its stems; <l_t> t^1/2; length density. Fresh runs of beyond/divisions.py (T=300; 3×2e4; 150×1e3).
- ch05_hostage.pdf  — ln(t/h) density (figs/cache_bst.npz, P1); P(h/t<=y) in 2D (fresh, 3×2e4) and 3D (values from d3/exp_degree.py, d3/NOTES.md).
- ch05_spans.pdf    — one wall cut into spans at T=30,120,600 (fresh SR); length-weighted span tails and l_* for the six rules (fresh, T=2000, 4 seeds).
- ch06_divisions.pdf — eight fixed-ratio/random divisions, T=233 (fresh classes/qdiv.py). Replaces classes_div.pdf (C Fig. 1).
- ch06_shapes.pdf   — shape sets up to similarity, T=2000 (fresh classes/qdiv.py).
- ch06_bragg.pdf    — I_max vs N (classes/results/oned.json) and vs T (bragg2.json). Replaces order_bragg.pdf (C Fig. 2).
- ch06_sq.pdf       — S(q)/N of 1D splittings, N=4096 (fresh, exact).
- ch06_shadow.pdf   — junctions vs shadows in Z[theta], exact integer arithmetic (fresh).
- ch07_crossing.pdf — schematic X-crossing vs two T junctions.
- ch07_lines.pdf    — spanning lines in golden aligned/anti-aligned divisions, T=610 (fresh classes/qdiv.py).
- ch07_mech.pdf     — m(T) with Theorem 7.3 bounds, index ceiling, stretching share (classes/results/ceiling.json, mech3.json). Replaces classes_mech.pdf (C Fig. 3).
- ch07_classes.pdf  — order × alignment table of thumbnails, T=89 (fresh). Replaces classes_ovals.pdf (C Fig. S2).
- ch08_snapshots.pdf — parallel growth, N=300, Pi=1e-2, 1e4, 1e6 (fresh bio/model/pargrow.py).
- ch08_scan.pdf     — gamma, <C>, n*, cohort curves vs Pi (bio/results/scan_N20000.json, k_N20000_Pi*.npy). Replaces parallel_turnover.pdf A–B and parallel_cohort.pdf (B Fig. 2, S1 Fig. A).
- ch08_turnover.pdf — turnover schematic; steady-state CCDFs (bio/results/turnover_nss1500_stab*.json; reference fresh pargrow N=1500). Replaces parallel_turnover.pdf C.

# Figures for Chapters 9-13 (Part II), drawn at the book measure
Script: book/scripts/figs_ch09-13.py (run with bio/.venv/bin/python; one function per figure).

- ch09_three_graphs.pdf — one SR division (T=12, seed 26; beyond/divisions.py) drawn as division, cell tree, contact network, frame graph (rg/srtree.network).
- ch09_large.pdf — SR division T=400 (seed 3) and its contact network.
- ch09_incidences.pdf — SR division T=70 (seed 11): one wall, the cells it borders, its stems and spans.
- ch10_facestep.pdf — schematic of the face-local step.
- ch10_kernel.pdf — measured kernel and degree law: lng/results/kernel_2D.npz, kernel_3D.npz (lng/exp_kernel.py).
- ch10_length.pdf — received vs predicted hits, cohort degrees, dispersion: figs/cache_main.npz (SR, T=1e5, 3 seeds; figures.py sim_main); prediction as in lng/exp_review2.py.
- ch11_closures.pdf — schematic: corner cut, cut across, closure through a link off the face.
- ch11_ck.pdf — C(k), kC(k), k_nn(k): figs/cache_main.npz; p0, p from lng/results/ck_T100000.txt.
- ch11_rulespace.pdf — clustering across rules and the cut-angle family: beyond/results/net_asym_T20000.json (beyond/network/netstats.py).
- ch12_pathdraw.pdf — fewest-turn paths for a typical pair (SR, rect; T=160) and multiplicity distribution over 300 pairs (SR, balanced, rect; T=2000); fresh runs of beyond/divisions.py.
- ch12_paths.pdf — distances, multiplicity vs baseline, excess vs triangle fraction: lng/results/paths2_scaling.csv, paths_scaling.csv, paths2_control.csv.
- ch12_gamma.pdf — exponent under design variations and orientation fields: lng/results/geometry.csv, polar.csv.
- ch12_fields.pdf — divisions under uniform angles and orientation fields (lng/srcells.py, T=500) and their degree laws (T=2e4, two seeds each).
- ch13_networks.pdf — contact networks of the six rules (T=250, seed 4); <C> from net_asym_T20000.json.
- ch13_shared.pdf — K^2 P(k>=K), host-age moments, mean distance per rule: net_asym_T20000.json.
- ch13_notseen.pdf — split fraction, elongation, span tails per rule: net_asym_T20000.json, beyond/results/net_fig.json.
- ch13_golden.pdf — aligned and anti-aligned golden divisions (classes/qdiv.py, T=89) and their degree laws (T=2e4).

# Figures of Part III (Chs. 14-17), drawn by book/scripts/figs_ch14-17.py at book measure
- ch14_maxwell.pdf     new computation: rigidity matrix of pin-jointed SR frames (beyond/divisions.py, rg/srtree.py), T=4-128, 3 seeds; floppy modes = T+1
- ch14_stretchbend.pdf schematic
- ch14_tiling.pdf      schematic beam element; SR division T=60 (beyond/divisions.py) and its 2x2 mirror supercell
- ch14_twolaws.pdf     beyond/results/pinned_all.json (pinned ceiling), beyond/results/spanmode.json (omega1 vs omega_span)
- ch15_structures.pdf  six rules, T=300, seed 3 (beyond/divisions.py)
- ch15_phys.pdf        beyond/results/psweep_T1000.json, bloch2_T1000.json, bloch2_rect.json, bloch2_more_*.json, spanmode_bloch2.json (replaces p3_phys.pdf = P2 Fig. 3)
- ch15_tradeoff.pdf    beyond/results/psweep_T1000.json (alpha = 0, per cell)
- ch15_link.pdf        beyond/results/net_fig.json, collapse_pin.json (replaces p3_link.pdf = P2 Fig. 4)
- ch15_kappa.pdf       cut-angle family, T=300, seed 3 (beyond/divisions.py, rule (area, centroid, (perpmix, kappa)))
- ch15_lens.pdf        beyond/results/lens_calib.json, lens.json (balanced tile, T=200)
- ch16_lines.pdf       classes/qdiv.py golden aligned / anti-aligned, T=233, seed 2; spanning lines by merging collinear walls
- ch16_pinned.pdf      schematic
- ch16_stiffness.pdf   classes/results/ceiling.json, mech3.json
- ch17_junction.pdf    schematic
- ch17_gauge.pdf       schematic
- ch17_spinwave.pdf    classes/results/spinwave_avgA.json, spinwave_avgB.json (replaces p3_spinwave.pdf = C supp. Fig. S3)
- ch17_3d.pdf          beyond/results/sweep3d_T300.json, skel3d_T300.json (replaces p3_3d.pdf = P2 Fig. 5)

# Figures of Chapters 18-20 (drawn by book/scripts/figs_ch18-20.py at the book measure)
Run: ~/av2atg/scalerich/bio/.venv/bin/python book/scripts/figs_ch18-20.py [name ...]
- ch18_twosenses.pdf   A: SR division, 40 cuts (beyond/divisions.py, seed 7); B: plant1 L1 label image at 76 h with walls born in the last interval (bio/data/raw/plant_willis2016, lineage as in bio/images/meristem.py)
- ch18_platestep.pdf   schematic of one division (cell plate growth, fusion, relaxation)
- ch18_lineage.pdf     plant1 wall lines at 12, 40, 76 h (same lineage logic as bio/images/meristem.py)
- ch18_wallmap.pdf     wall birth maps of plant1 and plant4 at 76 h (bio/images/meristem.run)
- ch18_cornercut.pdf   A-B schematic; C: bio/results/meristem_plant*.json (0/672), bio/results/refahi.txt (4/252), plant_predictions_N2000.json (model corner_cut)
- ch18_forcebalance.pdf schematic and Eq. (18.3) with Eq. (18.2)
- ch18_angles.pdf      bio/results/meristem_plant*.json (relax), fit_tension.json, refahi_stats.json, refahi_model.json
- ch18_sides.pdf       bio/results/meristem_topo.json, plant_predictions_N2000.json
- ch18_linked.pdf      A-B schematic; C: bio/results/refahi_stats.json (linked), refahi_model.json (phi), binomial
- ch19_veins.pdf       bio/data/venation/SLF-T111-B2SH-CLAHEm.npz (LeafVeinCNN)
- ch19_thickness.pdf   bio/data/venation/*.npz (44 samples), junction rule as in bio/figures.py fig_venation
- ch19_loops.pdf       A: SR division, 9 cuts (beyond/divisions.py, seed chosen for legibility); B: bio/results/venation_pool.npz, bio/figs/cache_hld_null.npz
- ch19_actin.pdf       A: bio/results/overlay_Cell_011.png (bitmap); B-C: bio/results/biosr_summary.json, pipeline_validation.json
- ch20_recipe.pdf      diagram of Table 20.1
- ch20_gallery.pdf     beyond/divisions.py (balanced 120 cuts seed 3; SR 220 cuts seed 5), bio/model/plantdiv.py (errera, t0 0.7, tau ln2, 90 cells, seed 4), classes/qdiv.py (largest, ('avoid', tau^-2, 'low'), 144 cuts)
Replaced and deleted: p4_wallmap.pdf, p4_angles_pn.pdf, p4_venation.pdf, p4_actin.png.

# figs_extra.py
- ch17_snapshot3d: beyond/d3/div3d.py runs (SR, balanced T=40 seed 4; SR T=1500 seed 5 mid-plane section)
- ch17_modes: classes/spinwave.py minimal model, T=1000, 60 modes nearest omega0=5.5, median-participation mode; values in scripts/figs_extra_modes.json
