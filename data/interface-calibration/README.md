# Interface calibration checks

The [human DD binding-classification pilot](zhou-dd/README.md) records AlphaFold and Sieve results for 36 assay-labeled pairs and seven structure-backed controls.

Run the checked-in cases from the `sieve` repository root with Sieve installed and `mkdssp` on `PATH`:

```sh
python data/interface-calibration/check.py
```

Set `SIEVE_DSSP` or pass `--dssp /path/to/mkdssp` to select an executable. The saved expectations were established with DSSP 4.6.1.

The command scores 11 inputs covering 53 models. It runs the 1ROP, 3MOP, and 2OF5 crystal pairs, all ten conformers each from the 7CSQ and 2N97 NMR ensembles, the template-disabled AlphaFold ZIPs for 1ROP, 3MOP, 2N97, and 2OF5, and the template-enabled trimmed 2N97 and 2OF5 ZIPs. It writes prepared ensemble CIFs and scoring output to a temporary directory.

[expectations.tsv](expectations.tsv) records one expected row per model and patch. Case, model, patch labels, per-chain contact counts, and the three scorer calls must match exactly. The buried-area tolerance is 2 Å² and the pDockQ2 maximum tolerance is 0.005. The command reports the case, model, patch, and field for mismatches and exits with status 1 if any case fails.

The expected 3MOP crystal chemistry call is `true` through the cooperative hydrogen-bond path. The expected `false` calls for the 2OF5 crystal pair and eight 2N97 conformers capture current rule misses on experimental references. The full-construct 2OF5 AlphaFold models have an expected blank interface call because RAIDD is ineligible for DD face classification. Update the expectations explicitly when a rule change should change an answer. [1ROP](1rop/README.md) · [3MOP](3mop/README.md) · [7CSQ](7csq/README.md) · [2N97](2n97/README.md) · [2OF5](2of5/README.md)
