# PPI Network Layout Recipes

Read this when the requested figure is a protein–protein interaction (PPI)
network, especially when the user wants a cleaner, more publication-like layout
than a default force-directed graph.

The renderer changes geometry and styling. It does not establish that an edge is
a direct physical interaction, that ring placement is causal, or that degree is
a validated biological hierarchy.

## Input contract

Before choosing a shape, establish:

1. node identifiers and displayed gene/protein labels;
2. edge source, target, interaction score, evidence type, and database version;
3. the species and identifier namespace;
4. the threshold used, including whether all nodes at that threshold are shown;
5. optional node attributes such as differential-expression effect size,
   centrality, community, or validated hub status;
6. whether rings mean a pre-specified biological class or only a visual ranking.

If the network has very few edges, first confirm the STRING/IntAct threshold and
identifier mapping. Do not lower a score threshold solely to obtain a fuller
looking figure without showing that change in the caption.

## Shape selector

| Shape | Use when | Avoid when |
|---|---|---|
| Two concentric circles | 3–8 key genes + 10–30 associated genes; two clear visual groups | A single-node core does not justify an inner ring |
| Three concentric circles | 25–80 connected nodes with a defensible three-level hierarchy | The middle/outer split has no stated rule |
| Single ring with chords | 15–35 nodes with comparable status and a centrality gradient | Dense networks where chords become unreadable |
| Center + functional ring | Outer nodes have reliable pathway/function categories | Color would imply unsupported categories |
| One hub per panel | 3–6 key hubs need separate neighborhood stories | Cross-hub topology is the main message |
| Module-aware force layout | Communities/modules are an analytical result | Clusters are created only for visual variety |

## Two-ring visual system

Confirmed preferred personal style:

- both rings are true circles with equal horizontal and vertical radii;
- inner key genes are red `#D73027`;
- outer associated genes are orange `#F28E2B`;
- all nodes on a ring have the same diameter:
  inner 86, outer 58;
- labels sit inside nodes: white on red, dark brown on orange;
- edges are yellow `#E7B416` dashed lines;
- edge width may encode interaction score;
- background is white.

Suggested starting radii: inner 185, outer 315. Keep the ring center at one
coordinate and place each ring evenly with
`x = cx + r*cos(theta), y = cy + r*sin(theta)`. Equal radii are mandatory;
using different X/Y radii creates an ellipse.

Example:

```bash
python scripts/build_ppi_rings.py \
  --edges ppi_edges.tsv \
  --out ppi_two_ring.cx2 \
  --rings 2 \
  --inner-count 5 \
  --name "PPI two-ring"
```

Use `--core-genes "GENE1,GENE2"` when the inner ring is pre-specified.
Otherwise the script puts the highest-degree nodes inside; state that rule in
the figure legend.

## Three-ring visual system

Inspired by Zhou et al., Annals of Medicine 2026, Figure 1F:

- inner ring: deep red `#D73027`, diameter 86;
- middle ring: orange `#F28E2B`, diameter 60;
- outer ring: pale yellow `#F6DF86`, diameter 42;
- all rings are true circles;
- thin gray edges `#7D8589`, width mapped to interaction score;
- suggested radii: inner 95, middle 205, outer 320;
- labels remain inside nodes with contrasting text.

Example:

```bash
python scripts/build_ppi_rings.py \
  --edges string_network.tsv \
  --node-data differential_expression.tsv \
  --out ppi_three_ring.cx2 \
  --rings 3 \
  --inner-count 4 \
  --middle-count 7 \
  --name "PPI three-ring"
```

For a three-ring design, define the partition rule in the caption. A defensible
example is “top four by STRING degree,” “next seven by degree,” and “remaining
connected genes.” Do not describe the rings as up/down expression unless color
otherwise encodes expression direction and the legend says so.

## Rendering and QA

`scripts/build_ppi_rings.py` emits Cytoscape Web CX2 with coordinates and active
style. It accepts either:

- `source`, `target`, `score`; or
- STRING API columns `preferredName_A`, `preferredName_B`, `score`.

After generation:

1. import the CX2 into Cytoscape Web;
2. verify node and edge counts;
3. verify every node in a ring has the same radius from the center;
4. verify nodes are equal-sized within the ring;
5. inspect at final display size for label collisions and clipped nodes;
6. confirm that line style, color, legend, threshold, and database version agree
   with the caption;
7. state that PPI edges are database-supported associations, not proof of direct
   interaction, mechanism, or causal direction unless separately validated.

The script prints ring counts, radii, and inner-ring members. Preserve that JSON
output with the figure manifest.

## Reference examples

Use references for visual grammar, not as evidence for a new dataset.

### Three concentric rings

Zhou L, Chen W, Li J, Chen M. *Integrated bioinformatics analysis reveals
cross-talking hub genes and therapeutic agents between sepsis and acute
myocardial infarction.* Annals of Medicine. 2026.
DOI: [10.1080/07853890.2026.2645276](https://doi.org/10.1080/07853890.2026.2645276).
Figure 1F shows an inner red group, middle orange ring, outer pale ring, and gray
thin edges.

### Single ring with chords

Hsu CH, et al. *Transcriptomic analysis reveals and validates lipid
raft-associated biomarkers and functional networks in Alzheimer's disease.* IBRO
Neuroscience Reports. 2026.
DOI: [10.1016/j.ibneur.2026.08.013](https://doi.org/10.1016/j.ibneur.2026.08.013).
Figure 4B places nodes on one perimeter and colors them by a centrality gradient;
edges cross the center.

### Center core plus functional outer ring

Zeng S, Gao H, Liang H, Zhang D. *Unveiling a dual-pathway prognostic model:
Integrating T-cell-related and ubiquitination-related genes in lung
adenocarcinoma.* Oncology Letters. 2026.
DOI: [10.3892/ol.2026.15905](https://doi.org/10.3892/ol.2026.15905).
Figure 7A places prognostic genes at the center, associated genes on an outer
ring, uses node colors for functions, and uses edge colors for network types.

### Single ring with size-coded rank

Wang Z, Chu H, Tang G, Wang L. *Identification of novel ferroptosis-associated
prognostic genes in cervical cancer using bioinformatics analysis and
experimental validation.* Oncology Letters. 2026.
DOI: [10.3892/ol.2026.15931](https://doi.org/10.3892/ol.2026.15931).
Figure 4B arranges the top 30 genes around a ring, with node size tracking MCC.

## Export defaults

- Build CX2 for editable Cytoscape Web delivery.
- Also export a plain PNG at final viewing size for review.
- Keep the edge table, node table, threshold, database version, and generator
  parameters beside the figure.
- Do not include a screenshot of Cytoscape’s editing chrome in the manuscript
  image.
