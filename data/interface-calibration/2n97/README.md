# 2N97 human p75NTR death domain homodimer

2N97 is a solution NMR ensemble of the human p75NTR death domain homodimer. Chains A and B each have six α-helices after Sieve's DSSP normalization. In conformer 1, every residue with an interchain heavy-atom contact within 4.5 Å belongs to a helix, turn, or loop. The observed oligomeric state depends on the experimental conditions, and the ten conformers describe one experimental interface. [PDB entry](https://www.rcsb.org/structure/2N97) · [Original NMR study](https://elifesciences.org/articles/11692) · [Follow-up solution study](https://pubmed.ncbi.nlm.nih.gov/37414319/)

## Experimental scores

Each conformer yields one `Variant` patch with `NULL` confidence. In the representative conformer, both chains meet the full `IIIb` face rules, with only partial matches to complementary faces. Chemistry passes in conformers 2 and 7. [Ensemble scores](ensemble-scores.tsv) · [Representative scores](scores.tsv)

| Conformer | Chemical feasibility | Summed buried area (Å²) | C/S contribution | Qualified H-bond residue pairs | Distinct donors |
| --- | --- | ---: | ---: | ---: | ---: |
| 1, representative | false | 1,111.52 | 38.79% | 5 | 4 |
| 2 | true | 1,135.89 | 41.59% | 5 | 5 |
| 7 | true | 1,071.01 | 43.28% | 2 | 2 |

The representative clears the contact veto and meets the cooperative polar contact counts. Its C/S contribution falls below the 40% floor shared by the cooperative and hydrophobic paths. Conformer 2 meets both the hydrophobic and cooperative polar paths, and conformer 7 meets the hydrophobic path. [Feasibility rule](../../../sieve/interface/domain.py#L31)

## Inputs

- The [deposited mmCIF](2n97-source.cif.gz) contains all ten conformers. The [prepared mmCIF](2n97-prepared.cif) uses representative conformer 1, chains A and B, with construct residue numbering and explicit H/D atoms removed. The [calibration command](../README.md) prepares and scores the complete ensemble.
- The [construct FASTA](construct.fasta) contains the 98-residue deposited sequence. Both experimental chains resolve construct positions 5–98. [Residue map](residue-map.tsv)
- The representative has 32 interchain residue pairs within 4.5 Å by minimum heavy-atom distance. Use contact recovery against the representative and ensemble to judge the predicted pose. [Ensemble scores](ensemble-scores.tsv)

## Trimmed AlphaFold run without templates

Seed `1604628720` produced five models of two identical 88-residue chains with structural templates disabled. Both chains map to positions **6–93** of the 98-residue deposited construct. The trim retains every interchain contact in the representative conformer. The contact comparison uses minimum heavy-atom distances of 4.5 Å, deposited construct numbering, and both possible chain assignments for each of the ten NMR conformers. [AlphaFold ZIP](fold_2n97_p75ntr_2n97_p75ntr.zip) · [Model comparison](alphafold-no-templates-comparison.tsv)

| Model | ipTM | Sieve confidence | Chemistry | Interface | Representative contacts recovered |
| --- | ---: | --- | --- | --- | ---: |
| 0 | 0.73 | Medium | true | Canonical | 0/32 |
| 1 | 0.71 | Medium | false | Canonical | 2/32 |
| 2 | 0.65 | Low | false | Canonical | 2/32 |
| 3 | 0.57 | Reject | false | Canonical | 2/32 |
| 4 | 0.45 | Reject | false | Canonical | 0/32 |

The best match to any conformer still recovers at most two contacts per model. All ten predicted chains have six normalized DSSP α-helical segments, but their independently fitted Cα RMSDs to the NMR representative are 10.3–11.4 Å over the shared positions. Model 0 passes chemistry through the `clamp` branch with 2,907.68 Å² of summed buried area and 31 nonpolar contacts. These results characterize the trimmed run. A full-construct run with otherwise matched settings would test the effect of trimming. [Model comparison](alphafold-no-templates-comparison.tsv) · [Patch scores](alphafold-no-templates-scores.tsv) · [Feasibility rule](../../../sieve/interface/domain.py#L31)

## Trimmed AlphaFold run with templates

Seed `1663651739` produced five models with templates enabled for both chains. The sequences and copies match the template-free job, and the exported paired and unpaired MSAs are byte-identical. The ZIP reports four hits, 4F42, 6HJ7, 2IB1, and 3MOP. The jobs used different seeds. A paired rerun using the same seed would isolate the template setting more directly. [Template-enabled ZIP](fold_2n97_p75ntr_2n97_p75ntr_template.zip) · [Template-free ZIP](fold_2n97_p75ntr_2n97_p75ntr.zip)

| Model | ipTM | Sieve confidence | Chemistry | Interface | Representative contacts recovered |
| --- | ---: | --- | --- | --- | ---: |
| 0 | 0.60 | Medium | true | Canonical | 3/32 |
| 1 | 0.58 | Low | true | Canonical | 1/32 |
| 2 | 0.64 | Medium | false | Canonical | 3/32 |
| 3 | 0.52 | Reject | true | Canonical | 1/32 |
| 4 | 0.56 | Low | false | Canonical | 3/32 |

No model recovers more than three contacts from any conformer under either chain assignment. The template-enabled models make 127–151 interchain contacts, compared with 68–84 in the template-free run. Independent Cα fits over the same residues give 14.2–14.8 Å RMSD to the NMR representative, compared with 10.3–11.4 Å without templates. All predicted chains still have six normalized DSSP α-helical segments. [Template-enabled comparison](alphafold-templates-comparison.tsv) · [Template-free comparison](alphafold-no-templates-comparison.tsv) · [Patch scores](alphafold-templates-scores.tsv)
