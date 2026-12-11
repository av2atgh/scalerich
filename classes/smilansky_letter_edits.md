# Draft Letter edits from the Smilansky papers (2026-12-03), for resubmission

Not applied: the Letter in `manuscript/` is submitted and locked until resubmission.
Background and checks are in NOTES.md, section "Smilansky papers vs classes".
Applying the patch below keeps the Letter at 5 pp (tested before the revert).

1. Drop "For p<=7": theta is an irrational Pisot number for (2,1), (3,1), (3,2), (4,1), (5,1)
   "and for no other pair" [tverberg1960, dubickas2014, smilansky2025].
2. After the Meyer argument, add one sentence: in 1D the junction count in an interval deviates
   from its mean by a bounded amount (junction set = bounded displacement of a lattice) only for
   r0 = 1/2 and the Pisot splits other than (5,1) [smilansky2025].
3. refs.bib: add tverberg1960, dubickas2014, smilansky2025; smilansky2021 -> J. Math. Anal. Appl.
   516, 126535 (2022). DOIs checked on Crossref.

Optional if space allows (each pushed the refs onto p. 6 at the time):
- After the 25x weight sentence: "of the two, only the plastic split is a bounded displacement
  of a lattice [smilansky2025]."
- Aligned-grid paragraph: "for the four bounded Pisot splits the junction set is a bounded
  displacement of a square lattice."

Apply with `git apply smilansky_letter_edits.patch` from the repo root.

```diff
diff --git a/classes/manuscript/manuscript.tex b/classes/manuscript/manuscript.tex
index 6a735e3..1635a8f 100644
--- a/classes/manuscript/manuscript.tex
+++ b/classes/manuscript/manuscript.tex
@@ -113,9 +113,10 @@ x^{p}-x^{p-q}-1=0 .
 \end{equation}
 The order then depends on the arithmetic of $\theta$, and in particular on whether $\theta$ is
 a Pisot number: an algebraic integer larger than one whose other roots, its Galois conjugates,
-all lie inside the unit circle. The golden mean $\tau$ is the best-known example. For $p\le7$
-the only rational case is the periodic grid ($p=q=1$, $\theta=2$), and $\theta$ is an
-irrational Pisot number for $(p,q)=(2,1)$, $(3,1)$, $(3,2)$, $(4,1)$ and $(5,1)$. These give
+all lie inside the unit circle. The golden mean $\tau$ is the best-known example. The only
+rational case is the periodic grid ($p=q=1$, $\theta=2$), and $\theta$ is an irrational Pisot
+number for $(p,q)=(2,1)$, $(3,1)$, $(3,2)$, $(4,1)$ and $(5,1)$, and for no other
+pair~\cite{tverberg1960,dubickas2014,smilansky2025}. These give
 $\tau$, $1.466$, the plastic number $\rho$, $1.380$, and again $\rho$, since
 $x^{5}-x^{4}-1=(x^{2}-x+1)(x^{3}-x-1)$~\cite{siegel1944}. The five Pisot splits have between
 three and six cell shapes up to similarity. The other $(p,q)$ give non-Pisot $\theta$, and an
@@ -134,7 +135,9 @@ with a relatively dense set of Bragg peaks of positive intensity~\cite{strungaru
 substitution tilings~\cite{bombieri1986,solomyak1997}. The argument uses only the arithmetic of
 the coordinates, not where each cut was placed, so it holds for every side rule. It fails for
 non-Pisot $\theta$, whose conjugates are not all inside the unit circle, and when cells are
-picked by area, which removes the size window.
+picked by area, which removes the size window. In one dimension the junction count in an interval
+deviates from its mean by a bounded amount, making the junction set a bounded displacement of
+a lattice, only for $r_0=1/2$ and the Pisot splits other than $(5,1)$~\cite{smilansky2025}.
 
 \begin{figure*}[t]
 \includegraphics[width=\textwidth]{fig2.pdf}
diff --git a/classes/manuscript/refs.bib b/classes/manuscript/refs.bib
index 73b879d..6106933 100644
--- a/classes/manuscript/refs.bib
+++ b/classes/manuscript/refs.bib
@@ -80,15 +80,46 @@
   doi     = {10.1112/plms.12404}
 }
 
-@misc{smilansky2021,
+@article{smilansky2021,
+  author  = {Smilansky, Yotam},
+  title   = {Statistics and gap distributions in random {K}akutani partitions and multiscale substitution tilings},
+  journal = {J. Math. Anal. Appl.},
+  volume  = {516},
+  pages   = {126535},
+  year    = {2022},
+  doi     = {10.1016/j.jmaa.2022.126535}
+}
+
+@misc{smilansky2025,
   author        = {Smilansky, Yotam},
-  title         = {Statistics and gap distributions in random {K}akutani partitions and multiscale substitution tilings},
-  year          = {2021},
-  eprint        = {2108.05956},
+  title         = {An exceptional set of uniformly spread {K}akutani tilings of the line},
+  year          = {2025},
+  eprint        = {2512.23079},
   archivePrefix = {arXiv},
-  doi           = {10.48550/arXiv.2108.05956}
+  doi           = {10.48550/arXiv.2512.23079}
+}
+
+@article{dubickas2014,
+  author  = {Dubickas, Art{\=u}ras and Jankauskas, Jonas},
+  title   = {On the fractional parts of powers of {P}isot numbers of length at most 4},
+  journal = {J. Number Theory},
+  volume  = {144},
+  pages   = {325},
+  year    = {2014},
+  doi     = {10.1016/j.jnt.2014.05.003}
 }
 
+@article{tverberg1960,
+  author  = {Tverberg, Helge},
+  title   = {On the irreducibility of the trinomials $x^n\pm x^m\pm 1$},
+  journal = {Math. Scand.},
+  volume  = {8},
+  pages   = {121},
+  year    = {1960},
+  doi     = {10.7146/math.scand.a-10599}
+}
+
+
 @article{shechtman1984,
   author  = {Shechtman, D. and Blech, I. and Gratias, D. and Cahn, J. W.},
   title   = {Metallic phase with long-range orientational order and no translational symmetry},
```
