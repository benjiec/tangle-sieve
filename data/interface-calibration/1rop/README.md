# 1ROP interface calibration pilot

[RCSB PDB 1ROP](https://www.rcsb.org/structure/1ROP) is a 1.70 Å crystal structure. The deposited asymmetric unit contains one Rop chain. Biological assembly 1 contains two copies. `prepare.py` uses the deposited operators 1 and 2 on label chain A to produce chains A and B, respectively, and retains the deposited atomic coordinates and B-factors. The prepared coordinates agree atom for atom with the existing [1ROP regression fixture](../../../tests/fixtures/coiled_coil/README.md).

`1rop-source.cif` is the [deposited file](https://files.rcsb.org/download/1ROP.cif). The construct is 63 residues long. Positions 1–56 have resolved Cα coordinates in each copy. Positions 57–63 remain in `construct.fasta` and `residue-map.tsv`; the prepared CIF contains the observed coordinates.

## Reproduce the scores

From the `sieve` repository root with Sieve installed and `mkdssp` on `PATH`:

```sh
python data/interface-calibration/1rop/prepare.py
python scripts/alphafold-interface.py \
  data/interface-calibration/1rop/1rop-prepared.cif \
  --experimental --chains A B --domain A:coil --domain B:coil \
  --output data/interface-calibration/1rop/scores.tsv
python scripts/alphafold-interface.py \
  data/interface-calibration/1rop/fold_1rop_a_1rop_b.zip \
  --chains A B --domain A:coil --domain B:coil \
  --output data/interface-calibration/1rop/alphafold-no-templates-scores.tsv
```

Pass `--dssp /path/to/mkdssp` if needed. The saved score TSVs use DSSP 4.6.1 and repository-relative paths in their `source` columns. A new run writes the local absolute source path.

## Experimental reference

The scorer reports one patch across the two chain rows. Chemical feasibility is `true`, with 2,154.8 Å² total buried surface area, 29 nonpolar residue pairs, and zero steric clash residue pairs. The interface is `Canonical`, with antiparallel contacts between loop-linked helices at positions 3–28 and 32–55. This agrees with the existing fixture's SOCKET2 packing assignment. Confidence is `NULL` because the input has no AlphaFold confidence data. [Scores](scores.tsv) · [Fixture packing evidence](../../../tests/fixtures/coiled_coil/README.md)

## AlphaFold with templates

The job used two copies of the full deposited 63-residue sequence. The request and all five returned models match that sequence on both chains. All models came from seed `1810399796`. The original bundle contained template hits to an engineered single-chain Rop bundle and an A31P Rop mutant. The ZIP at that path now contains the template-disabled run. [1YO7](https://www.rcsb.org/structure/1YO7) · [1B6Q](https://www.rcsb.org/structure/1B6Q)

Each model yielded one interface patch with `High` confidence, `true` chemical feasibility, and zero steric clash residue pairs. Model 4 was `Variant` because the packing was classified as partial. It still recovered 76 of 80 crystal contacts. [Patch scores](alphafold-scores.tsv) · [Model comparison](alphafold-comparison.tsv)

| AF model | ipTM | pTM | pDockQ2 max | Interface | Crystal contacts recovered | Contact precision | Dimer Cα RMSD (Å) |
| --- | ---: | ---: | ---: | --- | ---: | ---: | ---: |
| 0 | 0.83 | 0.84 | 0.928 | Canonical | 69/80 (86.3%) | 97.2% | 0.26 |
| 1 | 0.79 | 0.81 | 0.774 | Canonical | 70/80 (87.5%) | 92.1% | 0.73 |
| 2 | 0.79 | 0.81 | 0.850 | Canonical | 76/80 (95.0%) | 90.5% | 0.60 |
| 3 | 0.83 | 0.84 | 0.923 | Canonical | 71/80 (88.8%) | 89.9% | 0.26 |
| 4 | 0.80 | 0.82 | 0.861 | Variant | 76/80 (95.0%) | 95.0% | 0.38 |

For contact recovery, count each interchain residue pair once if any heavy-atom pair is within 4.5 Å. Compare the full chain pair over construct positions 1–56 on both sides. The crystal dimer has 80 such contacts. Of the two equivalent homodimer chain assignments, use the one that recovers more crystal contacts. Recall divides recovered pairs by crystal pairs. Precision divides recovered pairs by predicted pairs in the same resolved region. Positions 57–63 are excluded from both denominators. Dimer Cα RMSD is calculated after one joint rigid superposition of both chains over positions 1–56, taking the lower RMSD of the two chain assignments.

Model 0 ranked highest in the server output and had the highest contact precision. Models 2 and 4 recovered the most crystal contacts. [Model comparison](alphafold-comparison.tsv)

## AlphaFold without templates

The updated ZIP has templates disabled on both chains. The five models use the same deposited construct and byte-identical paired and unpaired MSAs as the earlier run. The seed changed to `580330178`. Both runs recovered the antiparallel coiled coil, and the seed difference prevents attributing the changes in contact recovery to templates alone. [Updated AlphaFold ZIP](fold_1rop_a_1rop_b.zip)

Every model had one `High`-confidence patch and `true` chemical feasibility. Four scored `Canonical` and model 2 scored `Variant` for partial packing. Models recovered 62–71 of the 80 crystal contacts (77.5–88.8%), compared with 69–76 (86.3–95.0%) with templates. Dimer Cα RMSD was 0.469–0.563 Å without templates and 0.255–0.725 Å with templates. [Patch scores](alphafold-no-templates-scores.tsv) · [Model comparison](alphafold-no-templates-comparison.tsv)

| AF model | ipTM | pTM | pDockQ2 max | Interface | Crystal contacts recovered | Contact precision | Dimer Cα RMSD (Å) |
| --- | ---: | ---: | ---: | --- | ---: | ---: | ---: |
| 0 | 0.78 | 0.80 | 0.797 | Canonical | 62/80 | 93.9% | 0.527 |
| 1 | 0.79 | 0.81 | 0.883 | Canonical | 71/80 | 91.0% | 0.563 |
| 2 | 0.80 | 0.81 | 0.879 | Variant | 70/80 | 88.6% | 0.494 |
| 3 | 0.79 | 0.81 | 0.872 | Canonical | 66/80 | 94.3% | 0.469 |
| 4 | 0.80 | 0.81 | 0.891 | Canonical | 63/80 | 90.0% | 0.518 |
