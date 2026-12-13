# Zhou human DD pair placement benchmark

Zhou et al. measured interaction signals between tagged human death-fold domain fragments in a cell-free ALPHA proximity assay. Each pair has one measurement per tag orientation, reported as the median of two repeats in Table S3. A self-pair has one tag orientation. [Zhou et al., 2021](https://doi.org/10.1038/s41418-021-00796-x)

Use [panel.tsv](panel.tsv) to test whether DD chain alignment and placement on experimental templates recover Zhou assay positives while limiting hits among matched negatives. The panel contains **18 assay positives, 18 assay negatives, and seven structure-backed controls**.

## Inputs and saved results

| File | Contents |
| --- | --- |
| [Panel](panel.tsv) | Construct IDs, matched sets, assay signals, cohort labels, and PDB references for the structure-backed controls |
| [Assay pairs](assay-pairs.tsv) | All 666 unordered pairs of 36 constructs, including self-pairs and original Table S3 cell addresses |
| [Construct FASTA](constructs.fasta) and [construct table](constructs.tsv) | Published sequences, printed spans, expression, and negative-control signals |
| [Full-length FASTA](full-length-proteins.fasta) and [DD coordinate map](full-length-dd-map.tsv) | UniProt sequences and the corresponding Zhou fragment and DD annotation in FASTA numbering |
| [Structure-guided DD sequences](structured.faa) | Working alternative construct boundaries for generating query folds |
| [Published supplements](sources/) | Unmodified Tables S1–S4 |
| [Placement parameter sweep](placement-alignment-sweep.tsv) and [pair-level results](placement-alignment-sweep-pairs.tsv) | Six-reference monomer benchmark with the alignment, overlap, and clash thresholds tested |

## Run alignment and placement

Use a manifest that identifies each query DD by its source fold and chain. In the sibling Coral checkout, the benchmark manifests are in `notes/alignments` and the experimental template library is in `notes/pdb`. The example runs one template from the Sieve repository root with Sieve installed and DSSP configured.

```sh
python scripts/alphafold-align-reference.py \
  --manifest ../coral/notes/alignments/zhou_dd_monomer_manifest.tsv \
  --reference data/interface-calibration/3mop/3mop-source.cif.gz \
  --output zhou-3mop-alignments.tsv

python scripts/alphafold-pair-reference.py \
  --alignments zhou-3mop-alignments.tsv \
  --reference data/interface-calibration/3mop/3mop-source.cif.gz \
  --output zhou-3mop-placements.tsv
```

Repeat for the chosen templates and retain the PDB ID for each placement. The baseline uses at least **70% observed Cα coverage** and at most **3.0 Å alignment RMSD** for each chain. The pairing script counts unique cross-chain residue pairs within **4.5 Å** by minimum heavy-atom distance.

To run all templates at once, pass `../coral/notes/pdb` as `--reference` to both scripts. Pass the combined alignment TSV to `--alignments` on the pairing script. Each script writes one TSV with a `reference_file` column, and the pairing script uses that column to match the alignments to their source structures.

## Score the panel

1. Match each placement to the unordered `construct_a` and `construct_b` IDs in the panel. In the saved runs, `NP_001561.3`, `NP_057207.2`, and `NP_002459.3` stand in for the Zhou IRAK2, IRAK4, and MyD88 inputs, respectively. Track these substitutions when comparing runs.
2. If using DD chains extracted from multimer folds, exclude placements that borrow a chain from a fold of the same test pair. Use the complete source-fold manifest to identify the original partners.
3. A pair passes if at least one placement across all templates is backbone-clear, is called `Canonical` or `Variant`, has at least **10 contact residue pairs**, and has at most **3 clashing residue pairs**. Report results with maximum overlap caps of **1.0 Å** and **2.0 Å**. The saved sweep also includes the earlier **0.8 Å** cap.
4. Count each assay pair once. A passing assay positive is a TP and a passing assay negative is an FP. A pair with no qualifying placement is a screen negative. Report how many pairs had any placement before filtering, since a screen negative can reflect missing coverage.
5. Report the seven structure-backed controls separately. For pose recovery, compare the placement with contacts in the cognate PDB interface. An assay-positive pair may still be retrieved by placement on a template from a different pair.

## Matched assay panel

- **Positive.** Both orientations exceed 1,000 RLU. Of the 19 heterodimers meeting the raw-signal rule, 18 meet the construct-control rule below. Zhou's Table 1 cites prior association papers for 11 of the 18. Those citations vary in evidence type and can include full-protein or complex association.
- **Negative.** Both orientations are at most 950 RLU. This panel uses a 50 RLU margin below the study's 1,000 RLU cutoff. Both constructs must appear in a reciprocal positive heterodimer elsewhere in the panel. Pairs with reported interactions, documented assay conflicts, or a structural reference are ineligible as controls. Four selected negatives have a higher orientation reading above 800 RLU. Retain their original signals for a lower-signal sensitivity analysis.
- **Construct control.** For either construct, any reading of 1,000 RLU or more against DHFR or Venus in either orientation makes a pair ineligible for the matched panel. This excluded the otherwise reciprocal-positive IRAK1–UNC5D pair. The UNC5D–DHFR control reached 1,570 RLU.
- **Matching.** Each numbered set has one positive and one unique negative that shares exactly one construct with it. Among eligible assignments, minimize the total absolute per-protein difference in representation between labels, then favor lower control signals and shorter differences in the sequence lengths of the exchanged partners. FADD still occurs in four negatives versus two positives, DAPK1 in three negatives versus two positives, and RIPK1 in two negatives versus five positives. The other ten constructs are balanced by count.

These labels describe the Zhou assay. Low signals can occur for a known binder. For example, the constructs corresponding to 7CSQ gave 286 and 240 RLU. Report the seven structure-backed controls separately and use the sequence-mapped residues shared by the query and reference when comparing contact recovery. The Zhou PIDD1 fragment spans isoform 2 residues 756–861, which correspond to canonical residues 773–878. It includes the 2OF5 reference contacts at canonical Asp861 and Asp864. [DD coordinate map](full-length-dd-map.tsv) · [2OF5 pose reference](../2of5/README.md)

## Sequence provenance

The FASTA preserves the exact amino-acid strings from Table S1, omitting the assay tags. IRAK2, IRAK4, and UNC5B have sequence strings of 99, 119, and 99 residues, respectively, while the printed lengths are 91, 118, and 102. The table retains both values. These discrepancies leave the actual clone boundaries uncertain. The printed sequence for construct 070, labeled `NGFR_CARD` by Zhou, exactly matches p75 death-domain residues 339–426 in the deposited 2N97 construct. `UNC5CL_DD` and `ZUD_DD` have identical published amino-acid strings and retain their distinct assay IDs. [2N97 construct](../2n97/construct.fasta)

## Full-length sequences for locating H1–H6

The [full-length FASTA](full-length-proteins.fasta) records 17 human sequences used to locate the DD boundaries. Every Zhou fragment in the 43-pair panel is an exact substring of its selected reviewed human sequence in UniProt release `2026_04`. IRAK1 uses isoform 3, the only reviewed exact match. PIDD1 uses isoform 2, which matches the printed Zhou coordinates as well as the sequence. For the other genes, the canonical sequence contains the exact fragment. ANKDD1A, IRAK2, IRAK4, and MYD88 map to coordinates different from the printed ranges. The map records all matching reviewed isoforms and gives both the fragment and the UniProt DD annotation in FASTA numbering. The annotated DD is a guide for inspecting the monomer when choosing one residue before H1 through one residue after H6. [Coordinate map](full-length-dd-map.tsv) · [IRAK1 UniProt entry](https://www.uniprot.org/uniprotkb/P51617/entry) · [PIDD1 UniProt entry](https://www.uniprot.org/uniprotkb/Q9HB75/entry)
