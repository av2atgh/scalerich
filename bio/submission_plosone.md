# PLOS ONE submission — Editorial Manager fields

Files to upload (all in `submission/`):
- `manuscript.tex` (references inlined; no graphics) + `manuscript.pdf`
- `Fig1.tif` … `Fig5.tif` (300 dpi, RGB, LZW)
- `S1_Appendix.pdf` (Supporting information)
- Cover letter (below)

Review copy with figures in place: `bio/manuscript_review.pdf`.

## Title
Modeling plant tissues with recursive space partitioning

## Short title (≤70 characters)
Recursive space partitioning in plant tissues

## Article type
Research Article

## Author
Alexei Vazquez, Nodes & Links Ltd, Salisbury House, Station Road, Cambridge CB1 2LA, United Kingdom.
Corresponding author: alexei@nodeslinks.com

## Author contributions (CRediT)
Alexei Vazquez: Conceptualization, Methodology, Software, Formal analysis, Visualization,
Writing – original draft, Writing – review & editing.

## Financial disclosure / Funding
Nodes & Links Ltd provided support in the form of salary for Alexei Vazquez but did not have any
additional role in the conceptualization of the study, the analysis, the decision to publish or the
preparation of the manuscript.

## Competing interests
The author is employed by Nodes & Links Ltd. This does not alter our adherence to PLOS ONE
policies on sharing data and materials. The author has declared that no other competing interests
exist.

## Data availability
All data are publicly available. Raw data: shoot meristems, doi:10.17863/CAM.7793; flower
meristems, doi:10.17863/CAM.61991; leaf veins, doi:10.5281/zenodo.4008361; actin,
doi:10.6084/m9.figshare.13264793. Code, processed results and figure scripts are available at
https://github.com/av2atgh/scalerich (folder bio/).

**Open before submitting:** `bio/` is committed locally but not pushed, so the URL above does not
yet hold it. PLOS prefers an archived copy with a DOI (e.g. Zenodo release of the repository).

## Ethics
Not applicable: the study uses only published, publicly available data.

## AI use
Stated in Materials and methods ("Code and AI assistance"): the calculations were assisted by
Claude Opus 5.5, an AI assistant developed by Anthropic.

## Cover letter

Dear Editor,

I submit the manuscript "Modeling plant tissues with recursive space partitioning" for
consideration as a Research Article in PLOS ONE.

Recursive space partitioning, in which each new wall ends on existing walls, is a classical
model of crack patterns and the basis of recently designed scale-rich metamaterials. The
manuscript asks whether living tissues are built this way. Simulations show that parallel
divisions and alternative division rules leave the contact law of the resulting wall networks
intact, while their clustering depends on the division rule and on wall mechanics.
Using published lineage-tracked time-lapse images of *Arabidopsis* meristems, I reconstruct wall
contact networks, measure the division rule and the relaxation of new junctions, and build a
division model from these measurements. Without any parameter adjusted to them, the model gives
the clustering measured in independent flower-meristem films, whereas the same model without
junction relaxation underestimates it a hundredfold. Leaf veins and cytoskeletal actin are
analyzed with the same tools.

All data are public, and all code and processed results are openly available. The manuscript
has not been published and is not under consideration elsewhere.

Yours sincerely,
Alexei Vazquez
Nodes & Links Ltd, Cambridge, UK
