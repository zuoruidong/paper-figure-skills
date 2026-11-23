# Molecular Docking with CB-Dock2

Use this route when the user wants a receptor–ligand docking workflow, a
CB-Dock2 job, or a publication-style docking-pose figure. Keep two stages
distinct: docking is the prediction; receptor–ligand contacts and interaction
types require separate structural evidence.

## Input contract

Record before starting:

- protein identity, organism, and PDB/AlphaFold accession;
- ligand name and public identifier, preferably PubChem CID;
- ligand file and 3D-coordinate status;
- protein resolution and whether the selected chain matches the intended target;
- docking box/pocket, score, and software version;
- the exact output file used for downstream visualization.

Do not merge structures from different species or synonym variants without
checking the UniProt/PDB identifiers. Prefer an experimental X-ray structure
resolved at 3 Å or better when available. If using AlphaFold, state that the
structure is predicted.

## Structure preparation

### Ligand

1. Search PubChem by the exact compound name and verify the identifier.
2. Prefer a deposited 3D conformer.
3. Download SDF; allow MOL/MOL2/PDB only if the docking service accepts it.
4. Do not use a 2D-only depiction as a 3D docking input.

### Protein

1. Search UniProt for the exact protein and organism.
2. Inspect available PDB structures and prefer a biologically plausible,
   well-resolved structure with a usable pocket.
3. For blind docking, select one receptor chain unless the intended binding site
   requires an obligate complex.
4. Remove unrelated chains, waters, and co-crystallized ligands as appropriate.
5. Check chain breaks and missing residues. If a break intersects the candidate
   pocket, select another structure or explicitly flag the limitation.

Preserve the original coordinates. Format clean-up and chain extraction must not
translate, rotate, or rebuild the structure.

## CB-Dock2 run

Current direct entry:

`https://cadd.labshare.cn:11080/cb-dock2/php/blinddock.php`

If this returns 404, enter `https://cadd.labshare.cn/cb-dock2/` and use the Dock
navigation. Service routing and ports can change; verify the live page instead of
treating this URL as permanent API.

1. Upload one-chain protein PDB and ligand SDF/MOL2.
2. Run `Auto Blind Docking` for unknown-site screening.
3. Wait for all detected pockets to finish.
4. Compare all scores and pocket geometry. The most negative score is a ranking
   aid, not proof of biological relevance.
5. Verify that the selected row's checkbox is active. Clicking `View` opens the
   contact list but does not necessarily switch the displayed pose.
6. Download the ligand, receptor, and protein–ligand complex PDB for the selected
   pocket.
7. Report the pocket ID, score, cavity size/center when present, structure source,
   chain, and any chain-break warnings.

Use “CB-Dock2 docking score” or “Vina score reported by CB-Dock2.” Do not relabel
it as an experimentally measured ΔG.

## Contact residues

The CB-Dock2 contact table lists nearby residues. It does not, by itself, prove
the interaction type.

- Compute distances from ligand heavy atoms to receptor heavy atoms with
  `scripts/prepare_docking_view.py`.
- Use the minimum distance per residue for ranking.
- For a compact figure, show all contact residues but directly label the nearest
  10–15. Put the full contact list below the panel or in the caption.
- If exact hydrogen bonds, salt bridges, π interactions, or hydrophobic contacts
  are claimed, verify them with PLIP, PoseView, or an equivalent geometry-based
  tool and state the method.

## Figure composition

Use a two-panel layout for most docking results:

- **A — overall location:** muted cartoon receptor; ligand as a high-contrast
  orange stick-and-ball model.
- **B — contact detail:** omit the protein backbone when the user wants a clean
  molecular view; show the ligand plus all contact-residue side chains. Color
  receptor residues teal/blue and the ligand orange.

Direct labeling rules:

- center the ligand, not the full receptor, in panel B;
- use one camera orientation in which the ligand is unobscured;
- label only residues near the ligand in place;
- list every contact residue in an ordered footer when all must be retained;
- preserve a white background and avoid the webpage sequence strip, job table,
  navigation, email form, or UI panels in the exported figure.

Avoid a screenshot of the complete results page. Use the camera export for a
quick check and a renderer such as 3Dmol, PyMOL, ChimeraX, or Mol* for labels,
layout, and reproducible final export.

## Reusable helper

The helper sanitizes a CB-Dock2 complex for viewers and computes heavy-atom
contact distances:

```bash
python scripts/prepare_docking_view.py receptor_ligand_complex.pdb \
  --ligand-resname UNL \
  --receptor-chain A \
  --contact-cutoff 5.0 \
  --label-count 15 \
  --outdir prepared_docking
```

It writes:

- `complex_prepared.pdb` — same coordinates with trailing `END`/`ENDMDL` records
  normalized so viewers do not stop before the ligand;
- `contacts.csv` — every residue within the requested heavy-atom cutoff;
- `viewer_config.json` — ligand centroid, ordered contacts, and direct-label set;
- `index.html` — a local 3Dmol viewer template for the overall/contact views.

Serve the output directory over local HTTP; opening `index.html` directly with a
`file://` URL can block PDB/config fetching:

```bash
python -m http.server 8765 --bind 127.0.0.1 --directory prepared_docking
```

Pin the 3Dmol version in the template or vendor the library when offline access is
required. Do not bundle the full protein–ligand dataset into the public skill.

If the service-provided PDB places `END` before the ligand, keep the original and
use the prepared copy only for rendering. Never edit the deposited/original
coordinates silently.

## QA gate

Before delivery:

- the displayed pose belongs to the checked pocket row;
- ligand is visible, centered, and not occluded by the backbone;
- every displayed residue comes from the selected pocket's contact list;
- direct labels do not cover the ligand or each other;
- all omitted labels remain available in the footer/caption;
- interaction types are either substantiated or intentionally not claimed;
- protein resolution, chain breaks, and predicted-vs-experimental status are
  disclosed;
- the final bitmap/vector is inspected at output size.
