# 7CSQ human p75–TRADD standalone DD dimer

[PDB 7CSQ](https://www.rcsb.org/structure/7CSQ) is a human 1:1 complex of the p75 neurotrophin receptor death domain (chain A) and the TRADD death domain (chain B). The solution NMR study reports intermolecular NOEs and binding supported by ITC and interface mutagenesis. The NMR sample was prepared in salt-free water. TRADD has a six-helix core and a β-hairpin that contributes to binding. This case tests chemistry on an isolated DD pair. Its published footprint includes the hairpin, so use the contact map for pose recovery. [Zhang et al., 2021](https://pmc.ncbi.nlm.nih.gov/articles/PMC8318917/)

## Inputs and results

- [Deposited mmCIF](7csq-source.cif.gz) contains the ten conformers of biological assembly 1. The [prepared mmCIF](7csq-prepared.cif) uses depositor-designated representative conformer 1, chains A/B, with residue indices from `label_seq_id` and explicit hydrogens removed for consistency with the heavy-atom crystal inputs.
- [Construct FASTA](construct.fasta) contains the deposited p75 (98 residues) and TRADD (114 residues) sequences, verified against all resolved residues of the representative. For AlphaFold, use one copy of each in a single job.
- Conformer 1 gives one `Variant` patch with `true` chemical feasibility and `NULL` confidence. It has 1,169.65 Å² of summed buried area, two nonpolar residue pairs, one salt-bridge candidate at 2.77 Å, and five geometry-qualified hydrogen-bond atom pairs. The full chain pair has 26 interchain residue pairs at a 4.5 Å minimum heavy-atom distance. [Representative scores](scores.tsv)
- Across ten conformers, DSSP 4.6.1 and the existing helix normalization yielded six α-helical segments on each chain. All ten passed chemistry, and nine scored `Variant` while one scored `Canonical`. Each conformer was scored as a single model numbered 1. The ten conformers describe one experimentally observed interface. [Ensemble scores](ensemble-scores.tsv)

## Calibration comparison

Every conformer passed through the rule's `hydrophobic` branch. Burial spans 1,062.55–1,305.40 Å² and the carbon/sulfur contribution is 40.41–49.43%. Nonpolar density is 0.077–0.171 pairs per 100 Å², below the `cooperative` branch threshold even where a short salt bridge is present. This provides a standalone positive with low nonpolar density. 3MOP has comparable nonpolar contact counts but lower burial, at 956.86 Å². Use 7CSQ to check that a rule change preserves this positive call. [Feasibility rule](../../../sieve/interface/domain.py#L31) · [3MOP crystal metrics](../3mop/README.md)

## Reproduce the representative scores

From the `sieve` repository root with Sieve installed and `mkdssp` on `PATH`:

```sh
python scripts/alphafold-interface.py \
  data/interface-calibration/7csq/7csq-prepared.cif \
  --experimental --chains A B --domain A:DD --domain B:DD \
  --output data/interface-calibration/7csq/scores.tsv
```
