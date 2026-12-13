# Experimental interface references and the Zhou placement benchmark

The [Zhou DD benchmark](zhou-dd/README.md) tests chain alignment and template-based pair placement against 36 assay-labeled pairs and seven structure-backed controls. It includes the assay data, construct sequences, and saved placement sweeps.

## Experimental interface scoring checks

Run the checked-in cases from the `sieve` repository root with Sieve installed and `mkdssp` on `PATH`:

```sh
python data/interface-calibration/check.py
```

Set `SIEVE_DSSP` or pass `--dssp /path/to/mkdssp` to select an executable. The saved expectations were established with DSSP 4.6.1.

The command scores five experimental cases covering 23 structures. These are the 1ROP, 3MOP, and 2OF5 crystal pairs and all ten conformers each from the 7CSQ and 2N97 NMR ensembles. It writes prepared ensemble CIFs and scoring output to a temporary directory.

[expectations.tsv](expectations.tsv) records one expected row per model and patch. Case, model, patch label, per-chain contact counts, interface type, and chemical feasibility must match exactly. Buried area has a tolerance of 2 Å². Experimental rows expect `NULL` confidence and an empty pDockQ2 field. The command reports mismatches and exits with status 1 if any case fails.

The 3MOP crystal pair passes chemistry through the cooperative hydrogen-bond path. The 2OF5 crystal pair and eight 2N97 conformers fail the current chemistry rules despite being experimental references. [1ROP](1rop/README.md) · [3MOP](3mop/README.md) · [7CSQ](7csq/README.md) · [2N97](2n97/README.md) · [2OF5](2of5/README.md)
