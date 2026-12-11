# Human death-domain pair calibration

Zhou et al. measured interaction signals between tagged human death-fold domain fragments in a cell-free ALPHA proximity assay. This panel uses their DD constructs. Each pair has one measurement per tag orientation, reported as the median of two repeats in Table S3. A self-pair has one tag orientation. [Zhou et al., 2021](https://doi.org/10.1038/s41418-021-00796-x)

## Files

| File | Contents |
| --- | --- |
| [panel.tsv](panel.tsv) | 18 assay-positive heterodimers, 18 matched assay-negative heterodimers, and 7 structure-backed controls |
| [constructs.fasta](constructs.fasta) | Published amino-acid strings. `construct_a` and `construct_b` in the panel give the two FASTA IDs for a job. For a self-pair, use two copies of its sequence. |
| [constructs.tsv](constructs.tsv) | Source IDs, printed spans, sequence lengths, expression, and negative-control signals |
| [Full-length FASTA](full-length-proteins.fasta) and [DD coordinate map](full-length-dd-map.tsv) | 17 human UniProt sequences for separate monomer folds, with the Zhou fragment and UniProt DD annotation mapped to each FASTA |
| [assay-pairs.tsv](assay-pairs.tsv) | All 666 unordered pairs of 36 construct records, including self-pairs and the original Table S3 cell addresses |
| [Batch 1](alphafold-jobs.1.json), [Batch 2](alphafold-jobs.2.json) | 43 AlphaFold Server jobs in batches of 30 and 13, one per row of `panel.tsv` |
| [af-selection.txt](af-selection.txt) | Comma-separated construct IDs used to generate the batch with `coral/notes/af_select.py` |
| [AlphaFold pair scores](alphafold-pair-scores.tsv) | One row per job with the selected patch, three Sieve scores, helix counts, and exported template IDs |
| [AlphaFold patch scores](alphafold-patch-scores.tsv) | Sieve's per-chain measurements and calls for all top-ranked model patches |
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

The [30-job ZIP](alphafold-jobs.1.zip) and [13-job ZIP](alphafold-jobs.2.zip) match the submitted construct pairs and default template settings. Each job returned five models and at least one template hit for each chain. Model 0 had the highest reported server ranking score for every job, allowing ties. The analysis scores model 0 with `scripts/alphafold-interface.py`, chains A/B set to DD, and DSSP 4.6.1. Each job yielded a scoreable patch. For the one model with two patches, EDARADD–RIPK1, the table uses the patch with the higher pDockQ2. Feasibility and face type always refer to that same patch. [Pair scores](alphafold-pair-scores.tsv)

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
