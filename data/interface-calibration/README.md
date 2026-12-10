# Interface calibration checks

Run the checked-in cases from the `sieve` repository root with Sieve installed and `mkdssp` on `PATH`:

```sh
python data/interface-calibration/check.py
```

Set `SIEVE_DSSP` or pass `--dssp /path/to/mkdssp` to select an executable. The saved expectations were established with DSSP 4.6.1.

The command scores five inputs covering 22 models. It runs the 1ROP and 3MOP experimental structures and current template-disabled AlphaFold ZIPs. It also prepares and scores all ten conformers of the 7CSQ NMR ensemble from the deposited mmCIF. Prepared ensemble CIFs and scoring output are written to a temporary directory.

[expectations.tsv](expectations.tsv) records one expected row per model and patch. Case, model, patch labels, per-chain contact counts, and the three scorer calls must match exactly. The buried-area tolerance is 2 Å² and the pDockQ2 maximum tolerance is 0.005. The command reports the case, model, patch, and field for mismatches and exits with status 1 if any case fails.

The expected 3MOP crystal chemistry call is `false`, a known calibration gap documented in its case notes. Update the expectations explicitly when a rule change should change an answer. [1ROP](1rop/README.md) · [3MOP](3mop/README.md) · [7CSQ](7csq/README.md)
