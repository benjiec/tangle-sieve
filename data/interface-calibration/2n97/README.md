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
- The representative has 32 interchain residue pairs within 4.5 Å by minimum heavy-atom distance. Use the representative and the ensemble as contact-reference coordinates. [Ensemble scores](ensemble-scores.tsv)
