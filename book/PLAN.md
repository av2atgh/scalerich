# Book plan: recursive cell division

Draft 2026-11-19. Sources are the scalerich workstreams (`lng/`, `rg/`, `d3/`, `beyond/`,
`classes/`, `bio/`, `investigations/`) and the 42 references in `~/Downloads/scalerich`.

## Working title

**Divide and Grow: Recursive Cell Division in Physics, Biology and Beyond**
(alternatives: *One Rule, Many Materials*; *Recursive Cell Division*; *Cut Until It Stops*)

## Thesis (one paragraph the whole book serves)

One generative rule, splitting a cell with a wall that ends on existing walls, applied again
and again, produces a huge family of structures, including crack patterns, plant tissues,
scale-rich metamaterials, quasicrystals and treemaps. The rule is specified by a short
*division rule* with four components: which cell is cut, where the cut passes, at what angle and with what split law.
Some properties are the same for every rule. They are the area law (binary search tree),
the Euler bookkeeping (⟨n⟩ = 4 in 2D), the contact law (k⁻³ in 2D, k⁻⁵ᐟ² in 3D) and the
host-age law. These properties cannot tell two structures apart. The rule shows up instead
in clustering, cell shapes, alignment into spanning lines and order (periodic, quasiperiodic or
random). Those features in turn set the physics: stretching against bending, the wave index and
its bandwidth, localization, and synchronization. The book derives the shared laws once and then
reads each application as the choice of a rule plus a measurement that identifies it.

## Recursive division as a cellular automaton

Ordinary cellular automata (von Neumann, Wolfram) update fixed cells on a fixed lattice in
synchronous steps. Recursive division is a cellular automaton in a different sense. The cells
are the state, and the update rewrites the lattice itself: one cell becomes two, the number of
cells grows by one per step, and the update is local, because one cell and its boundary walls
are all that change. Its formal relatives are rewriting systems:
- **L-systems**, and especially **map L-systems** (Lindenmayer & Rozenberg; Prusinkiewicz).
  Map L-systems were introduced for plant cell division, which makes them the natural bridge to
  Part V. *(Refs to fetch and check.)*
- **Substitution and self-similar tilings** (Solomyak 1997; Radin's pinwheel 1994), which are
  deterministic rewriting of all tiles at once.
- **Kakutani splitting and multiscale substitution tilings** (Smilansky & Solomon 2021;
  Smilansky 2022), which split the largest tile at a fixed ratio. This is exactly the
  "largest first, fixed r" member of `classes/`.
- **STIT and Gilbert tessellations** (Nagel & Weiss; Gilbert 1967), the continuous-time and
  all-parallel limits.

The book should use the automaton framing as its organizing language (rule → orbit →
classes) without claiming a formal equivalence. The open question to settle in Ch. 1 is
whether there is a Wolfram-like classification of division rules, as Wolfram did for elementary CA rules. `classes/` already has the
ingredients: order class × alignment class.

## Audience and style

Graduate students and researchers in statistical physics, network science, mechanics of
materials, developmental biology and computational geometry. The prerequisite is calculus and
elementary probability. Every chapter has the same arc: the rule, the exact law, a simulation
that checks it, and a data set or device. Every number comes from a script in the repository,
following the formate-book convention that numbers must be recoverable. The style is
declarative and defines symbols once.

Source layout: LaTeX `book` class (`book/main.tex`, one `.tex` per chapter, `figs/` built by
scripts), as in the earlier books. Length target: 19 chapters plus appendices, about 300–380
printed pages.

## Print format: standard monograph, Amazon KDP

The earlier books (LNG, chygraph: 5 × 8 in; formate: 12.85 × 19.84 cm) use a trade-paperback
size. That is too small for a monograph with displayed equations, tables and two-panel
figures. This book uses the standard scientific-monograph trim:

- **Trim 6.14 × 9.21 in (156 × 234 mm, "Royal").** This is the size of Springer monographs
  (155 × 235 mm) and of most university-press monographs. KDP supports it for both paperback
  and hardcover. 7 × 10 in is the fallback if figures need more width, and it is also KDP
  paperback + hardcover, but it reads as a textbook rather than a monograph.
- **Body:** 11 pt (10.5 pt minimum), single column, text block about 4.6 × 7.4 in
  (≈ 27–28 pc measure). Running heads with chapter and section; folios outside.
  ```latex
  \documentclass[11pt,twoside,openright]{book}
  \usepackage[paperwidth=6.14in,paperheight=9.21in,includehead,includefoot,
              inner=0.875in,outer=0.65in,top=0.6in,bottom=0.6in]{geometry}
  ```
- **KDP margins (no bleed):** outside at least 0.25 in. The gutter grows with page count:
  0.375 in up to 150 pp, 0.5 in to 300 pp, 0.625 in to 500 pp, 0.75 in to 700 pp. The
  0.875 in inner margin above clears every band up to the hardcover limit.
- **KDP limits:** hardcover 75–550 pages and paperback up to 828 (white paper). Keep the book
  under 550 pp so both editions are possible. Interior PDF: fonts embedded, images at 300 dpi
  or more, and a black-and-white interior unless colour is chosen. Colour raises the unit cost,
  so figures should stay legible in greyscale, with colour reserved for the ebook/PDF.
- **Monograph apparatus:** half-title, title, copyright page (ISBN, KDP or own), dedication
  optional, preface, contents, notation list; parts and chapters with numbered sections and
  equations (`chapter.section`); end-of-chapter notes and further reading; bibliography;
  index (`makeidx` or `imakeidx`); cover (spine width from KDP's calculator, set once the page
  count is known).

---

## Part I — The rule

**Ch. 1. A rule that cuts until it stops.**
- Crack patterns, plant cytokinesis and metamaterial printing as the same rule.
- The rule: pick × where × angle × split law, with thickness painting as a decoration that
  leaves the topology unchanged. The set of all rules is *rule space*.
- The automaton view, the rewriting relatives and a gallery (`illustrations/*.gif`).
- Has: README probe, `illustrations/`. New: rule table, CA/L-system history.

**Ch. 2. Stochastic geometry of divisions.**
- Random tessellations: Poisson line, Voronoi, Gilbert, STIT, Cowan's iterated division.
- Side-to-side tessellations versus T-junction tessellations.
- Refs: Cowan 2010, Cowan 2016 (geometric graphs), Cowan–Thäle 2014, Cowan 2013 (STIT
  segments), Nagel 2023, Weiss–Cowan 2011, Redenbach–Jung 2025, van Lieshout, Møller–Stoyan,
  Voss–Gloaguen–Schmidt (Cox), Matzutt 2007, Faraco 2023.

**Ch. 3. Exact laws shared by every rule.**
- Uniform split fractions for any convex cell and any angle law.
- Area-weighted choice gives a random binary search tree: Dirichlet areas, depth 2 ln t, no
  multiscaling.
- Euler bookkeeping: ⟨n⟩ = 4 in 2D; ⟨F⟩ = 2 + m̄, ⟨V⟩ = 2m̄ and ⟨E⟩ = 3m̄ in 3D, with m̄ ≈ 4.58
  a dynamical constant.
- The host-age law h = tU², an exactly marginal coupling.
- Has: `rg/NOTES.md` §§1–2, `d3/NOTES.md` §§1–2. New: unified proofs, other selection weights.

**Ch. 4. Parallel, continuous and noisy division.**
- Nucleation against growth, Π = RL³/v, and the crossover n* ~ Π²ᐟ³. Gilbert is the limit
  Π → ∞.
- Jamming and finite thickness. Turnover, with load-dependent stabilization.
- Has: `bio/model`, `lng` jamming. New: STIT as the Π → 0 continuous-time limit, stated
  exactly.

## Part II — Networks grown by division

**Ch. 5. Three graphs of one division: cell tree, contact network, frame graph.**
- Definitions and mappings. Fewest-turn paths.
- Has: `beyond/network/`, `rg/srtree.py`.

**Ch. 6. The contact law from a rate equation.**
- Face-local sampling gives the kernel (a + bk)/t, with b = 2/⟨n⟩ and the sum rule fixing a.
- p_k = 12/[k(k+1)(k+2)].
- In d dimensions b = (d−1)/d, so 3D plates have γ = 5/2.
- Preferential attachment is an effective law, not a mechanism. Length is a fitness fixed at
  birth, with no reinforcement.
- Has: root `manuscript.tex` (v3), `lng/exp_kernel.py`, `d3/` §3.
- Use the LNG book rate equation (`distance.tex`).

**Ch. 7. Corner cuts, triangles and clustering.**
- Triangle closure equals the corner-cut probability, and C(k) ≈ 2p/k is the signature of the
  local class.
- Closures through a link off the face.
- Angle sets and selection weights tune clustering from 0 to 0.45 at fixed γ.
- Has: `lng/` §§1–2, `exp_ck.py`, `exp_cornercut.py`.

**Ch. 8. What moves the exponent, and what does not.**
- What leaves γ = 3: thickness, jamming, angle sets and gradients.
- What moves it: polarized orientation fields (γ ≈ 2.4–2.5).
- Shortest-path multiplicity and the square-lattice boost. Link to the multiplicity PRE
  (c₂ = ⟨k(k−1)⟩/⟨k⟩).
- Has: `lng/` §§2, 4, `exp_polar*.py`. Open: γ(pfield) from a two-population rate equation.

## Part III — Order

**Ch. 9. Periodic, quasiperiodic and random from one split law.**
- Largest-first division with ratio r. Commensurate r = θ⁻ᵖ and Pisot numbers (Siegel 1944).
- Finite shape sets, Bragg peaks (golden weight 0.78) and the Kakutani connection.
- Refs: Shechtman 1984, Bombieri–Taylor 1986, Strungaru 2005 (Meyer sets), Solomyak 1997,
  Smilansky–Solomon, Radin 1994.
- Has: `classes/` (manuscript and supplement).

**Ch. 10. Alignment classes and spanning lines.**
- The crossing fraction χ, spanning lines m ~ T^μ, and the end-choice rule.
- Two golden quasicrystals with the same peaks and opposite mechanics.
- Random tilings as a contrast: lozenge tilings and entropy (Gorin; Richard et al. 1998).
- Has: `classes/mech*.py`, `lines_T.json`.

## Part IV — Physics of divided materials

**Ch. 11. Rigidity: stretching or bending.**
- Maxwell counting. T-junction frameworks are floppy when pin-jointed.
- Bracing rectangular frameworks (Bolker–Crapo 1979; Connelly).
- Floppy modes in fiber networks (Heussinger–Frey 2006; Broedersz–MacKintosh 2014).
- Foams: Deshpande–Ashby–Fleck 2001, Silva–Hayes–Gibson 1995, Zhu et al. 2000, Evans et al.
  2001.
- Penrose tilings as jammed solids and topological floppy modes (Stenull–Lubensky 2014;
  Zhou–Zhang–Mao 2019).
- The stretching share s ~ T⁻¹ᐟ².
- Has: `rg/` §5, `classes/` round 2, `lng/beams*.py`.

**Ch. 12. Transport and failure.**
- Exact generation flow for conductance and the fixed line Φ(α).
- Buckling cascades (delocalized; thickness is not the cause).
- Redundant load paths and multiplicity across rules.
- Has: `rg/` §§4, 6. Open: conductance and buckling across the six rules (`beyond` list).

**Ch. 13. Waves: index, isotropy, bandwidth.**
- Long-wave index from Christoffel. Bloch band edges.
- Spans set the lowest resonance, so SR wins index per density and the balanced rule wins
  bandwidth at equal index.
- GRIN, Luneburg and fish-eye lenses (Tol et al. 2017; Lefebvre et al. 2015). Shock routing,
  including the failed full-lattice check, which should be reported honestly.
- The quasiconformal reading |µ| = (1−η)/(1+η) (Atherton, arXiv:2611.22978).
- Has: `beyond/` (manuscript, `device/`), `investigations/`. Ref: Rao, *Mechanical
  Vibrations*.

**Ch. 14. Fields on wire networks: localization, spin waves, superconductivity,
synchronization.**
- Scalar waves follow the order class, while spin waves follow order and alignment.
- Harper-type localization, T_c(B) of superconducting networks, and Kuramoto oscillators on
  divisions (Garg 2021 on oscillator computing).
- Has: `classes/spinwave*.py`, `supercond.py`, `harper.py`, `kuramoto.py`, `localisation.py`.
  To do: write these results up (most are not yet in a manuscript).

**Ch. 15. Three dimensions.**
- Plates and struts: γ = 5/2 and the 3D random Apollonian network.
- Near-affine and stretch-dominated for every rule.
- Has: `d3/`, `beyond/d3/`.

## Part V — Living divisions

**Ch. 16. Plant tissues.**
- Errera's rule, observed as zero corner cuts. Junction relaxation from T to Y.
- Wall lines from lineage, the plant division model, and the parameter-free linked-host test
  in flower meristems.
- Map L-systems as the historical model.
- Only here is the rule read as a *genome*: the cell's division program, with Errera's rule
  and tension maturation as its measured components. Elsewhere the book says "rule".
- Has: `bio/` (the full PLOS/JRSI manuscript).

**Ch. 17. Veins, cytoskeleton and skin.**
- Leaf venation: thickness hierarchy and loop nesting (Katifori–Magnasco); the contact law is
  not identifiable.
- Actin is a crossing mesh. Keratin and microtubule collisions.
- Crocodile head scales and skin cracking.
- What a biological partition needs in order to be recursive (Π, turnover).
- Has: `bio/` §§4–5, `bio/lit/LIT.md`.

## Part VI — Beyond

**Ch. 18. Divisions everywhere.** Each section names the rule, the observable that
identifies it, and whether the book tests it (✓) or only maps it (○).
- Cracks: drying films, glazes and mud (Bohn et al. 2005; Tarasevich et al. 2026,
  arXiv:2603.24171). Rock fracture duals (Andresen 2013). ✓ partly.
- Cities and land: parcel subdivision, street duals (Rosvall 2005), telecom infrastructure as
  Poisson-type tessellations (Voss et al.). ○
- Computing: binary search trees and quicksort, k-d and BSP trees, nested dissection,
  guillotine cutting, slicing floorplans in VLSI, squarified treemaps. ✓ (BST and nested
  dissection exact in `rg/`), ○ for the rest.
- Design and art: origami tessellations (Lang), generative art by recursive subdivision
  (Navarro blog), Mondrian-type grids. ○
- Devices: crack-templated transparent metal-mesh electrodes, random stick networks in
  thin-film electronics, lightweight cores and packaging, multiscale filters and absorbers.
  ○ (the `beyond` applications list)

**Ch. 19. Designing in rule space.**
- Inverse problem: which rule gives a target (index, isotropy, bandwidth, stiffness per
  weight, clustering)?
- Measurement recipes that identify a rule from an image or from lineage.
- Open problems.

**Appendices.**
- A. Rate equations (the LNG kernel method).
- B. Algorithms: exact 2D/3D division engines (`d3/sr3d.c`), event-driven parallel growth,
  image-to-network pipelines.
- C. Data sets (meristems, LeafVeinCNN, BioSR) and the script → number map.

---

## What exists and what is new

| Status | Chapters |
|---|---|
| Drafted in manuscripts (adapt) | 3, 6, 7, 9–11, 13, 15, 16, 17 |
| Results in notes, not written up | 4 (partly), 8, 12, 14 |
| Mostly new writing or literature | 1, 2, 5, 18, 19 |
| New computation needed | γ(pfield) theory (8); rule scan of conductance and buckling (12); Ch. 18 ✓ items for cracks and treemaps; possibly the CA-style classification (1, 19) |

## Reference notes (`~/Downloads/scalerich`)

- Most of the 42 files are mapped above.
- `1.4937223.pdf` (CNT thin-film transistors, hysteresis) has unclear relevance. It may be the
  wrong download, or it may be meant for the stick-network section of Ch. 18.
- `Garg_2021` (Kuramoto classification) feeds Ch. 14 only if the oscillator results are
  written up.
- `preview-9781292178615` is a Rao *Mechanical Vibrations* preview (130 pp). Use it for the
  textbook background in Ch. 13.
- Not in the folder but needed: Lindenmayer/Prusinkiewicz map L-systems, Kakutani 1975,
  Wolfram on CA classes, Krapivsky–Redner–Leyvraz 2000, Gibson–Ashby *Cellular Solids*,
  Errera 1888, Besson–Dumais 2011.

## Order of work (proposed)

1. Skeleton: `main.tex` in the 6.14 × 9.21 in monograph format above, plus chapter files with section headings and a "sources" comment block
   per chapter.
2. Part I and Part II first. They carry the shared laws every later chapter cites, and most of
   the content exists (Chs. 3, 6, 7).
3. Part III and Part IV from the `classes/` and `beyond/` manuscripts. Ch. 14 needs the
   unpublished field results consolidated first.
4. Part V from `bio/`.
5. Part VI and Ch. 1 last, once the rule table is fixed.

## Decisions for the author

- Title, and whether "cellular automaton" goes in the title or stays as framing.
- Whether the book is self-contained or cites the four scalerich papers as the primary record.
  This depends on their status (PRE preprint, PRL classes, beyond, bio).
- Depth of Part VI: a survey with a few tests, or a test for every item.
- Working folder is `scalerich/book/` (decided 2026-11-19). The scalerich repo is public, so
  nothing in it is pushed until the author asks.
