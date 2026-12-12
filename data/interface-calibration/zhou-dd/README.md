# Human death-domain pair calibration

Zhou et al. measured interaction signals between tagged human death-fold domain fragments in a cell-free ALPHA proximity assay. This panel uses their DD constructs. Each pair has one measurement per tag orientation, reported as the median of two repeats in Table S3. A self-pair has one tag orientation. [Zhou et al., 2021](https://doi.org/10.1038/s41418-021-00796-x)

## What we tried and what we found

**The current AlphaFold/Sieve workflow is too sensitive to construct boundaries and misses too many assay positives to use as a standalone DD binding assay.** This panel tested whether the DD preparation rule used for the Coral predictions would improve agreement with the human Zhou assay. The human results leave the binding probability of a high-scoring Coral pair uncalibrated. Agreement between pDockQ2 and a canonical face call describes the predicted interface. Both measurements come from the same model. [pDockQ2 calculation](../../../sieve/alphafold_pdockq2.py#L209) · [DD face rules](../../../sieve/alphafold_dd_faces.py)

### Published fragments and structure-guided constructs

We ran the same 43 pairs with the published Zhou sequences and with structure-guided DD cuts from the full-length monomer models. For the second run, we aimed to preserve approximately one native residue past each end of the packed DD and allowed the boundary to fall inside a helix that extended past the bundle. The two submitted JSON batches preserve the exact inputs for that run. The working `structured.faa` now includes follow-up variants. Both panel runs used default template settings and Sieve scoring of the top-ranked model with DSSP 4.6.1. The seeds differed between runs. [Structured batch 1](alphafold-jobs.structured.1.json) · [Structured batch 2](alphafold-jobs.structured.2.json) · [Paired scores](alphafold-paired-comparison.structured.tsv)

| Metric | Published Zhou constructs | Structure-guided constructs |
| --- | ---: | ---: |
| pDockQ2 AUROC, 36 assay pairs | 0.611 | 0.660 |
| ipTM AUROC, 36 assay pairs | 0.647 | 0.688 |
| pDockQ2 matched-set wins | 11/18 | 12/18 |
| ipTM matched-set wins | 8/18, one tie | 12/18 |
| Assay positives recovered at pDockQ2 ≥ 0.15 | 3/18 | 4/18 |
| Assay negatives flagged at pDockQ2 ≥ 0.15 | 0/18 | 1/18 |
| Both chains have six helices, assay positives | 7/18 | 10/18 |
| Both chains have six helices, assay negatives | 7/18 | 13/18 |
| Structure-backed controls with pDockQ2 ≥ 0.30 | 4/7 | 2/7 |

The structure-guided cuts modestly improved ranking against the Zhou labels. At pDockQ2 ≥ 0.15, they still missed 14 of 18 assay positives. The one flagged assay negative, ANKDD1A–TNFRSF1A, scored 0.698 and passed chemistry despite assay signals of 434 and 444 RLU. Among the structure-backed controls, NGFR–TRADD fell from 0.857 to 0.011 and IRAK2–IRAK4 fell from 0.459 to 0.011. These are confidence changes. Pose recovery requires a comparison to the reference contacts. The 36 assay pairs share 13 constructs, and their labels describe assay signal. [Panel signals](panel.tsv) · [Published-construct scores](alphafold-pair-scores.tsv) · [Structure-guided scores](alphafold-pair-scores.structured.tsv)

### TRADD–FADD full-length follow-up

FADD–TRADD was assay-positive at 1,384 and 14,500 RLU. The structure-guided DD-only model scored pDockQ2 0.281 and passed chemistry. Its contact pose was judged implausible after inspection, with the extended FADD H6 contributing to the interface. No experimental TRADD–FADD complex was identified for a direct pose check. In the full-length prediction, model 0 formed a localized DD–DD patch with pDockQ2 0.0179 and a `Variant` face call. It failed chemistry. The contact residues averaged pLDDT 92.4 and 93.3 on the two chains, while median interchain contact PAE was 17.5 and 19.4 Å. This run had high local fold confidence and weak support for the relative domain placement. The other model tied for top server rank scored pDockQ2 0.0247 on its localized DD patch and also failed chemistry. [Panel record](panel.tsv) · [DD-only scores](alphafold-pair-scores.structured.tsv) · [Published interface mutagenesis](https://pubmed.ncbi.nlm.nih.gov/16006552/)

### IRAK2–IRAK4 boundary follow-up

We added three native residues to the structure-guided constructs. IRAK2 gained N-terminal Leu8 and C-terminal Trp93, and IRAK4 gained N-terminal Leu14. An initial extended run improved pose recovery. Repeating it with the original panel seed, `1082832856`, preserved the improvement. The two extended runs at that seed used identical sequences and byte-identical MSAs when templates were toggled. We compared model 0 against 3MOP chains L/H over the same sequence-mapped core in every run, using a 4.5 Å heavy-atom contact cutoff. [3MOP coordinates](../3mop/3mop-source.cif.gz) · [Original IRAK2–IRAK4 panel score](alphafold-pair-scores.structured.tsv)

| Model 0 at seed `1082832856` | Original cuts, templates on | Extended cuts, templates on | Extended cuts, templates off |
| --- | ---: | ---: | ---: |
| ipTM | 0.08 | 0.77 | 0.80 |
| Patch pDockQ2 | 0.011 | 0.791 | 0.806 |
| Chemistry and interface call | Pass, Canonical IIa–IIb | Pass, Canonical IIa–IIb | Pass, Canonical IIa–IIb |
| 3MOP contacts recovered | 4/23 | 19/23 | 19/23 |
| IRAK4 Cα RMSD after fitting IRAK2 | 28.37 Å | 3.95 Å | 3.52 Å |

All five template-free extended models recovered 18–19 of 23 contacts. This establishes a large boundary effect for one known interface at a matched seed under default settings, and shows that the extended input can recover the pose without templates. The original cut has only been evaluated with templates enabled in this comparison. The individual contributions of the three added residues and any effect on physical binding remain unresolved.

The TRADD–FADD and IRAK2–IRAK4 follow-up values above were measured from local AlphaFold Server exports. The raw follow-up ZIPs are absent from this checkout.

## Files

| File | Contents |
| --- | --- |
| [panel.tsv](panel.tsv) | 18 assay-positive heterodimers, 18 matched assay-negative heterodimers, and 7 structure-backed controls |
| [constructs.fasta](constructs.fasta) | Published amino-acid strings. `construct_a` and `construct_b` in the panel give the two FASTA IDs for a job. For a self-pair, use two copies of its sequence. |
| [constructs.tsv](constructs.tsv) | Source IDs, printed spans, sequence lengths, expression, and negative-control signals |
| [Full-length FASTA](full-length-proteins.fasta) and [DD coordinate map](full-length-dd-map.tsv) | 17 human UniProt sequences for separate monomer folds, with the Zhou fragment and UniProt DD annotation mapped to each FASTA |
| [assay-pairs.tsv](assay-pairs.tsv) | All 666 unordered pairs of 36 construct records, including self-pairs and the original Table S3 cell addresses |
| `alphafold-jobs.1.json` and `alphafold-jobs.2.json` | Original published-construct job files, absent from this checkout |
| [Structured batch 1](alphafold-jobs.structured.1.json), [structured batch 2](alphafold-jobs.structured.2.json) | Exact structure-guided inputs for 30 and 13 jobs, in panel order |
| [af-selection.txt](af-selection.txt) | Comma-separated construct IDs used to generate the batch with `coral/notes/af_select.py` |
| [AlphaFold pair scores](alphafold-pair-scores.tsv) | One row per job with the selected patch, three Sieve scores, helix counts, and exported template IDs |
| [AlphaFold patch scores](alphafold-patch-scores.tsv) | Sieve's per-chain measurements and calls for all top-ranked model patches |
| [Structure-guided scores](alphafold-pair-scores.structured.tsv) and [paired comparison](alphafold-paired-comparison.structured.tsv) | Model 0 scores and per-pair comparisons to the published-construct runs |
| [Fixed-cutoff results](classification-at-fixed-cutoffs.tsv) and [matched-recall results](classification-at-matched-recall.tsv) | Confusion matrices for the assay panel and face-eligible subset |
| [Published supplements](sources/) | Unmodified Tables S1–S4. The Springer downloads matched the copies in the Europe PMC supplement archive byte for byte. |

## Matched assay panel

- **Positive.** Both orientations exceed 1,000 RLU. Of the 19 heterodimers meeting the raw-signal rule, 18 meet the construct-control rule below. Zhou's Table 1 cites prior association papers for 11 of the 18. Those citations vary in evidence type and can include full-protein or complex association.
- **Negative.** Both orientations are at most 950 RLU. This panel uses a 50 RLU margin below the study's 1,000 RLU cutoff. Both constructs must appear in a reciprocal positive heterodimer elsewhere in the panel. Pairs with reported interactions, documented assay conflicts, or a structural reference are ineligible as controls. Four selected negatives have a higher orientation reading above 800 RLU. Retain their original signals for a lower-signal sensitivity analysis.
- **Construct control.** For either construct, any reading of 1,000 RLU or more against DHFR or Venus in either orientation makes a pair ineligible for the matched panel. This excluded the otherwise reciprocal-positive IRAK1–UNC5D pair. The UNC5D–DHFR control reached 1,570 RLU.
- **Matching.** Each numbered set has one positive and one unique negative that shares exactly one construct with it. Among eligible assignments, minimize the total absolute per-protein difference in representation between labels, then favor lower control signals and shorter differences in the sequence lengths of the exchanged partners. FADD still occurs in four negatives versus two positives, DAPK1 in three negatives versus two positives, and RIPK1 in two negatives versus five positives. The other ten constructs are balanced by count.

These labels describe the Zhou assay. Low signals can occur for a known binder. For example, the constructs corresponding to 7CSQ gave 286 and 240 RLU. The seven structure-backed controls are available for a separate analysis of this discrepancy and future pose comparisons. Score geometry only over sequence-mapped residues shared by the AF and reference structures. The Zhou PIDD1 fragment spans isoform 2 residues 756–861, which correspond to canonical residues 773–878. It includes the 2OF5 reference contacts at canonical Asp861 and Asp864. [DD coordinate map](full-length-dd-map.tsv) · [2OF5 pose reference](../2of5/README.md)

## Sequence provenance

The FASTA preserves the exact amino-acid strings from Table S1, omitting the assay tags. IRAK2, IRAK4, and UNC5B have sequence strings of 99, 119, and 99 residues, respectively, while the printed lengths are 91, 118, and 102. The table retains both values. These discrepancies leave the actual clone boundaries uncertain. The printed sequence for construct 070, labeled `NGFR_CARD` by Zhou, exactly matches p75 death-domain residues 339–426 in the deposited 2N97 construct. `UNC5CL_DD` and `ZUD_DD` have identical published amino-acid strings and retain their distinct assay IDs. [2N97 construct](../2n97/construct.fasta)

## Full-length sequences for locating H1–H6

Fold the 17 [full-length FASTA](full-length-proteins.fasta) records as separate monomers. Every Zhou fragment in the 43-pair panel is an exact substring of its selected reviewed human sequence in UniProt release `2026_04`. IRAK1 uses isoform 3, the only reviewed exact match. PIDD1 uses isoform 2, which matches the printed Zhou coordinates as well as the sequence. For the other genes, the canonical sequence contains the exact fragment. ANKDD1A, IRAK2, IRAK4, and MYD88 map to coordinates different from the printed ranges. The map records all matching reviewed isoforms and gives both the fragment and the UniProt DD annotation in FASTA numbering. The annotated DD is a guide for inspecting the monomer when choosing one residue before H1 through one residue after H6. [Coordinate map](full-length-dd-map.tsv) · [IRAK1 UniProt entry](https://www.uniprot.org/uniprotkb/P51617/entry) · [PIDD1 UniProt entry](https://www.uniprot.org/uniprotkb/Q9HB75/entry)

## AlphaFold scoring

The published-construct exports, `alphafold-jobs.1.zip` and `alphafold-jobs.2.zip`, matched the submitted pairs and default template settings. The raw exports are absent from this checkout. Each job returned five models and at least one template hit for each chain. Model 0 had the highest reported server ranking score for every job, allowing ties. The analysis scores model 0 with `scripts/alphafold-interface.py`, chains A/B set to DD, and DSSP 4.6.1. Each job yielded a scoreable patch. For the one model with two patches, EDARADD–RIPK1, the table uses the patch with the higher pDockQ2. Feasibility and face type always refer to that same patch. [Pair scores](alphafold-pair-scores.tsv)

## Binding classification results

pDockQ2 had AUROC **0.61** on the 36 assay-labeled pairs and ranked the positive above its matched negative in **11 of 18** sets. Server ipTM had AUROC **0.65** and ranked the positive higher in **8 of 18** sets, with one tie. For the 11 matched sets where Zhou cites prior reports for the positive, pDockQ2 AUROC was **0.68**. The cited reports vary in evidence type. [Pair scores](alphafold-pair-scores.tsv)

The fixed cutoffs are Sieve's existing confidence boundaries, 0.15 (`Low` or better), 0.30 (`Medium` or better), and 0.60 (`High`). The face gate accepts `Canonical` or `Variant`. Missing face calls count as no hit for that gate in the full-panel table. A separate analysis compares scores on the 14 pairs eligible for DD face classification. [Sieve confidence rule](../../../sieve/interface/measurements.py#L15) · [Fixed-cutoff results](classification-at-fixed-cutoffs.tsv)

| Rule | TP | FP | TN | FN |
| --- | ---: | ---: | ---: | ---: |
| pDockQ2 ≥ 0.15 | 3 | 0 | 18 | 15 |
| pDockQ2 ≥ 0.15 and feasibility | 0 | 0 | 18 | 18 |
| pDockQ2 ≥ 0.15 and compatible face | 2 | 0 | 18 | 16 |
| pDockQ2 ≥ 0.15, feasibility, and compatible face | 0 | 0 | 18 | 18 |
| Feasibility alone | 3 | 9 | 9 | 15 |

Both chains had six normalized DSSP helices in **7 of 18 positives and 7 of 18 negatives**. Every eligible pair was `Canonical` or `Variant`, so the compatible-face gate adds no discrimination within that subset. A `Canonical`-only gate retains one positive and three negatives. The predicted helix counts do not establish whether the construct boundary or the prediction caused the missing or extra helices. [Pair scores](alphafold-pair-scores.tsv)

At a matched recall of **3/18**, pDockQ2 alone had **0 FP**, the feasibility gate had **5 FP** after lowering the cutoff, and the compatible-face gate had **1 FP**. Requiring both gates never recovered an assay positive. Neither individual gate reduced false positives at any attainable recall in this panel. The matched-recall sweep is descriptive and uses the scoring panel itself. The 36 pairs share 13 constructs, so these results do not validate a cutoff for new proteins. [Matched-recall results](classification-at-matched-recall.tsv)

## Structure-backed controls

Four of the seven controls scored pDockQ2 ≥ 0.30. Three of those passed chemistry. Only NGFR–NGFR and NGFR–TRADD were eligible for DD face classification, and both scored `Variant`. These controls stay outside the assay confusion matrices. A direct pose comparison for these specific AF jobs would require separate alignment to the PDB references over the shared construct positions. [Pair scores](alphafold-pair-scores.tsv)
