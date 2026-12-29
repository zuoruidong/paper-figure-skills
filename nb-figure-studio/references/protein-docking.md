# Protein–protein docking and interface figures

Use for two proteins or defined domains. Keep small-molecule docking and PPI network diagrams on their separate routes. A reference plate supplies layout only. Never transfer its residues, thresholds for Vina scores or conclusions.

## Decide what to model

- Check species, accessions, isoform, chain IDs, author versus canonical numbering, sequence agreement, coordinate coverage and missing interface loops. Record experimental versus predicted structures, template and quality, cofactors, ions, modifications, protonation and any trimming. Preserve raw coordinates.
- For membrane systems document orientation and accessible face. Screen clashes against membrane, other chains and cofactors. Vary the boundary and input structure. For enzyme hypotheses report the specified reactive atoms and their separation separately from interface contacts. Expose uncertainty due to truncation, flexibility, compartment or alternative mechanisms.
- If only a plot is supplied, limit conclusions to visible evidence. If coordinates are provided, reuse the requested run and rank. If a search is needed, use an available validated protein docking engine such as HADDOCK or ClusPro with documented settings. Record engine/version, scoring direction, restraints, sampling, seeds, clustering, refinement, retained poses and exclusions. Keep biased searches separate from blind searches. Never send unpublished structures externally without authorization.
- Retain distinct top poses, normally ten if available. Compare independent sampling batches by residue-pair Jaccard (intersection over union), both first-vs-first and best match among retained poses. Report search depth, matching ranks and sensitivity to alternative structures. Report zero-contact comparisons as undefined when the union is empty. Predefine success criteria and record post hoc choices.
- Redock a known complex with comparable settings. Report control structure, chains, receptor alignment, best recovered rank, deviation and test criterion. Keep failure visible even if rescoring favors the native pose. Missing or failed calibration limits interpretation to candidate geometry. Maintain the project's evidence ledger where applicable.

## Lock the displayed pose

Honor an explicit pose. Otherwise default to the original top-ranked pose for the specified run. Explain any alternative. Preserve original ranks even if another model predicts a more favorable affinity. Record run, rank, selection reason, source file, chain mapping and file digest. On a pose change regenerate every structure view, potential, contact map, shared-contact comparison, captions, spreadsheet highlight, viewer default and editable session from the new pose. Keep earlier versions separate. Compare against all original ranks without renumbering.

## Measure

Run from the skill directory with Python 3.10+ using a single-model, two-chain protein PDB. Resolve alternate locations and nonstandard residues before use. Supply optional matching hydrogenated PQR generated with PDB2PQR using retained chain IDs, documented force field and protonation. Do not mix changed heavy-atom coordinates.

    python3 scripts/ppi_contacts.py pose.pdb --chains A B --rank 1 --out results/pose1 --pqr pose.pqr

Use a new output directory per run. If hydrogen optimization flipped an Asn/Gln amide, review the coordinates first. Only then use `--accept-amide-flips` for paired terminal swaps within 0.5 Å of the opposite atom. All measurements then use the swapped terminal positions. Render the same prepared structure, compare against the raw result and disclose the JSON change list. Other coordinate mismatches fail.

The helper writes contacts.csv, a labeled SVG matrix, hydrogen geometry and a JSON provenance record. It inspects an existing pose. It does not search, estimate affinity or validate binding. Without PQR, hydrogen bonds remain unassessed. Verify ambiguous chemistry manually. Use documented, adjustable screening conventions:

- Count unique interchain residue pairs by minimum heavy-atom separation ≤5 Å. Keep atom names and distances. Display typed interaction distances separately when different.
- Candidate salt bridges use Asp/Glu carboxylate oxygen to Lys/Arg terminal charged nitrogen ≤4 Å. Candidate hydrophobic pairs use side-chain carbon distances ≤4.5 Å for the residue set in the script. Check charge states and aromatic or polar exceptions.
- Screen explicit N/O–H donors to oxygen acceptors at donor–acceptor distance ≤3.5 Å and D–H–A angle ≥150°. Record H identity, angle and distance. Flag dependence on hydrogen placement and test tighter thresholds. Distances alone cannot establish a hydrogen bond. Allow overlapping types, counting a doubly classified pair once in the total.
- Compute total buried solvent-accessible area in Å² with FreeSASA using identical coordinates and settings for isolated A, isolated B and AB. Report SASA(A) + SASA(B) − SASA(AB). Label division by two explicitly if reporting a one-sided convention.
- Where supported, run PRODIGY per complex. Keep its contact definition separate. Report conditional predicted ΔG (kcal/mol) and Kd (M, temperature) with tool version and limitations. No conversion from geometric scores. Missing metrics stay unavailable.
- For pose diversity align receptor Cα atoms to the stated reference and measure partner Cα RMSD without refitting the partner. For interface RMSD jointly fit matched Cα atoms of both reference interface chains (e.g. residues within 10 Å across chains). Report reference and mapping. Self-reference zeros do not validate accuracy. Do not copy Vina lower/upper bounds.

## Default A–F plate and Table 1

A. Two-color cartoon with protein names and modeled ranges. Mark the interface and link to B.
B. Enlarged sticks with chain-specific residue names, dashed distances in Å and verified interaction types. Inspect labels at final size.
C. Neutral molecular surface with contrasting partner and a matching close-up. Identify buried area convention.
D. Show separated facing surfaces on the same signed scale with units. Prefer a documented electrostatic solver. Label screened Coulomb approximations explicitly and record dielectric assumptions, ionic conditions, charge source and grid. Never substitute residue coloring for computed potential.
E. Use a protein interface diagram or residue matrix. Include all contacts, legend, chain labels and overlapping types. Avoid small-molecule cartoons for a protein partner.
F. Highlight only the displayed pose in the ranked table. Include original score, predicted affinity where available, partner and interface RMSD, and total buried area. Explain unavailable calculations in the caption.

Provide editable sources, PDF/PNG, selected PDB, interactive view when available, bilingual legend and workbook with ranks, atom-level contacts, hydrogen geometry, controls, sensitivity and methods. Verify exported files reopen, counts reconcile and all displayed residue pairs occur in the selected coordinates. Preserve failed controls and competing explanations. Never claim confirmed binding, stability or catalysis from docking alone.
