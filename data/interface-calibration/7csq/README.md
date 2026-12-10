# 7CSQ human p75–TRADD standalone DD dimer

[PDB 7CSQ](https://www.rcsb.org/structure/7CSQ) is a human 1:1 complex of the p75 neurotrophin receptor death domain (chain A) and the TRADD death domain (chain B). The solution NMR study reports intermolecular NOEs and binding supported by ITC and interface mutagenesis. The NMR sample was prepared in salt-free water. TRADD has a six-helix core and a β-hairpin that contributes to binding. This case tests chemistry on an isolated DD pair. Its published footprint includes the hairpin, so use the contact map for pose recovery. [Zhang et al., 2021](https://pmc.ncbi.nlm.nih.gov/articles/PMC8318917/)

## Inputs and results

- [Deposited mmCIF](7csq-source.cif.gz) contains the ten conformers of biological assembly 1. The [prepared mmCIF](7csq-prepared.cif) uses depositor-designated representative conformer 1, chains A/B, with residue indices from `label_seq_id` and explicit hydrogens removed for consistency with the heavy-atom crystal inputs.
- [Construct FASTA](construct.fasta) contains the deposited p75 (98 residues) and TRADD (114 residues) sequences, verified against all resolved residues of the representative. For AlphaFold, use one copy of each in a single job.
- Conformer 1 gives one `Variant` patch with `true` chemical feasibility and `NULL` confidence. It has 1,169.65 Å² of summed buried area, two nonpolar residue pairs, one salt-bridge candidate at 2.77 Å, and five geometry-qualified hydrogen-bond atom pairs. The full chain pair has 26 interchain residue pairs at a 4.5 Å minimum heavy-atom distance. [Representative scores](scores.tsv)
- Across ten conformers, DSSP 4.6.1 and the existing helix normalization yielded six α-helical segments on each chain. All ten passed chemistry, and nine scored `Variant` while one scored `Canonical`. Each conformer was scored as a single model numbered 1. The ten conformers describe one experimentally observed interface. [Ensemble scores](ensemble-scores.tsv)

## Calibration comparison

Every conformer passed through the rule's `hydrophobic` branch. Burial spans 1,062.55–1,305.40 Å² and the carbon/sulfur contribution is 40.41–49.43%. Nonpolar density is 0.077–0.171 pairs per 100 Å², below the `cooperative` branch threshold even where a short salt bridge is present. This provides a standalone positive with low nonpolar density. 3MOP has comparable nonpolar contact counts but lower burial, at 956.86 Å². Use 7CSQ to check that a rule change preserves this positive call. [Feasibility rule](../../../sieve/interface/domain.py#L31) · [3MOP crystal metrics](../3mop/README.md)

## AlphaFold without templates

The ZIP contains five models from seed `1656349479`, with structural templates disabled on both chains. The job request and all models match the full deposited constructs. [AlphaFold ZIP](fold_7csq_p75ntr_a_7csq_tradd_b.zip)

All five models recover **0 of 26** representative NMR contacts. None shares a contact with any of the ten deposited conformers. Each model still has 13–30 predicted interchain contacts. Contact recovery uses the full construct numbering and a 4.5 Å minimum heavy-atom distance. [Model comparison](alphafold-no-templates-comparison.tsv)

| AF model | ipTM | pTM | pDockQ2 max | Confidence | Chemical feasibility | Interface | Predicted contacts | NMR contacts recovered |
| --- | ---: | ---: | ---: | --- | --- | --- | ---: | ---: |
| 0 | 0.08 | 0.50 | 0.01126 | Reject | false | Variant | 13 | 0/26 |
| 1 | 0.09 | 0.50 | 0.01172 | Reject | false | Variant | 25 | 0/26 |
| 2 | 0.07 | 0.49 | 0.01135 | Reject | true | Variant | 21 | 0/26 |
| 3 | 0.07 | 0.49 | 0.01055 | Reject | false | Atypical | 24 | 0/26 |
| 4 | 0.06 | 0.49 | 0.01051 | Reject | false | Canonical | 30 | 0/26 |

Across models, independently aligned Cα RMSD was 1.45–1.79 Å for p75 and 1.77–2.04 Å for TRADD, using the structured regions reported in the paper (author positions 334–420 and 201–302). After aligning p75 alone, the TRADD Cα RMSD was 23.14–48.67 Å. All five models had six α-helical segments per chain after normalization. For TRADD, helix 1 ends at construct position 28 and helix 2 starts at 32 in each model. Positions 3–6 and 9–12 form the N-terminal β-hairpin in the NMR representative and the top-ranked predicted model. [Model comparison](alphafold-no-templates-comparison.tsv) · [Structured regions and NMR evidence](https://pmc.ncbi.nlm.nih.gov/articles/PMC8318917/)

Models 2 and 4 illustrate two separate scoring behaviors on wrong poses for the deposited interface. Model 2 passes the existing `hydrophobic` branch at 1,000.49 Å² of burial with 44.51% carbon/sulfur and zero steric overlap candidates. It fails the new polar path with one qualified hydrogen-bond residue pair and one donor. Model 4 scores `Canonical` through full p75 `Ib` and TRADD `Ia` calls. Both are rejected by the confidence score. [Patch scores](alphafold-no-templates-scores.tsv)

## Reproduce the scores

From the `sieve` repository root with Sieve installed and `mkdssp` on `PATH`:

```sh
python scripts/alphafold-interface.py \
  data/interface-calibration/7csq/7csq-prepared.cif \
  --experimental --chains A B --domain A:DD --domain B:DD \
  --output data/interface-calibration/7csq/scores.tsv
python scripts/alphafold-interface.py \
  data/interface-calibration/7csq/fold_7csq_p75ntr_a_7csq_tradd_b.zip \
  --chains A B --domain A:DD --domain B:DD \
  --output data/interface-calibration/7csq/alphafold-no-templates-scores.tsv
```
