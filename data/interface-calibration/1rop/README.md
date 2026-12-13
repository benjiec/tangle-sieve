# 1ROP experimental coiled-coil reference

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
```

Pass `--dssp /path/to/mkdssp` if needed. The saved score TSV use DSSP 4.6.1 and repository-relative paths in their `source` columns. A new run writes the local absolute source path.

## Experimental reference

The scorer reports one patch across the two chain rows. Chemical feasibility is `true`, with 2,154.8 Å² total buried surface area, 29 nonpolar residue pairs, and zero steric clash residue pairs. The interface is `Canonical`, with antiparallel contacts between loop-linked helices at positions 3–28 and 32–55. This agrees with the existing fixture's SOCKET2 packing assignment. Confidence is `NULL` because the input has no AlphaFold confidence data. [Scores](scores.tsv) · [Fixture packing evidence](../../../tests/fixtures/coiled_coil/README.md)
