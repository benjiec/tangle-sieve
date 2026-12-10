# 3MOP MyD88–IRAK4 Type II control

Use [construct.fasta](construct.fasta) for one AlphaFold job with one copy each of MyD88 (110 residues) and IRAK4 (113 residues). Both sequences include the deposited C-terminal His tags. Keep the full result ZIP. [PDB 3MOP](https://www.rcsb.org/structure/3MOP)

## Crystal reference

The selected pair is MyD88 chain C and IRAK4 chain G from biological assembly 1. In Lin et al.'s Figure 2, an upstream MyD88 contributes face IIb to IRAK4 face IIa. The deposited C/G pair places the published MyD88 Asp100 and IRAK4 Arg12 charged atoms 4.68 Å apart. A later figure caption lists D/G for this contact. In the current deposition the same atoms in D/G are 33.94 Å apart, so the crystal check uses C/G. [Lin et al., Figure 2](https://wulab.tch.harvard.edu/_files/ugd/feeaaa_dde8d9122e1e4b3aafe1de0ad7d7e9bc.pdf#page=3) · [Dossang et al., Figure 7B](https://www.nature.com/articles/srep37267#Fig7) · [Deposited coordinates](3mop-source.cif.gz)

[Prepared coordinates](3mop-prepared.cif) preserve the positions of both chains in the assembly and use construct numbering. MyD88 positions 1–105 and IRAK4 positions 1–107 have Cα coordinates. Across those resolved positions, the crystal pair has 27 interchain residue pairs at a 4.5 Å minimum heavy-atom distance. Use those residue pairs to measure contact recovery when the AlphaFold results arrive. [Residue map](residue-map.tsv)

## Crystal scoring result

The scorer found one patch. It recovered the expected candidates as **MyD88 `IIb (partial)`** and **IRAK4 `IIa (partial)`**, among other candidates, and labeled the patch `Variant`. MyD88 had two selected α6 residues against a minimum of three. On IRAK4 the DD element mapper assigned zero residues to the required α4–α5 loop. [Scores](scores.tsv) · [DD face rules](../../../sieve/interface/death.py#L17)

Chemical feasibility was `false` and confidence was `NULL`. [Scores](scores.tsv) · [Feasibility rule](../../../sieve/interface/domain.py#L5)

| Feasibility input | Crystal patch | Rule outcome |
| --- | ---: | --- |
| Summed buried surface area | 956.86 Å² (491.27 MyD88, 465.59 IRAK4) | Within the cooperative and zipper ranges. Below the 1,000 Å² hydrophobic minimum. |
| Carbon/sulfur contribution to burial | 55.74% | Meets the cooperative, zipper, and hydrophobic minimums. |
| Nonpolar residue pairs | 2, or 0.209 per 100 Å² | Below the cooperative density threshold of 0.45 with a short salt bridge or 0.70 without one. |
| Salt-bridge candidates | 0 | No measured candidate distance. The rule uses a 100 Å fallback. |
| Nominal patch charge difference | −1 | Absolute difference is below the zipper minimum of 3. |
| Steric overlap candidates | 0 | Meets all overlap limits. |
| Minimum interchain Cα distance | 5.292 Å | Exceeded the former 4.5 Å `hovering` threshold. |
| Residues in interchain heavy-atom contacts ≤4.5 Å | 9 MyD88, 13 IRAK4 | Meets the current minimum of two residues per chain. |

The former `hovering` veto fired because the nonpolar density was at most 0.40, the Cα minimum exceeded 4.5 Å, and the salt distance used by the rule exceeded 4 Å. The current veto uses heavy-atom contact coverage, which this patch passes. Feasibility still returns `false` because none of the positive branches passes. The patch contains 24 interchain heavy-atom residue pairs within 4.5 Å, a 2.584 Å minimum heavy-atom distance, and four geometry-qualified hydrogen-bond atom pairs. The feasibility rule has no hydrogen-bond input. [Contact measurements](../../../sieve/patch_description_summary.py#L163) · [Feasibility rule](../../../sieve/interface/domain.py#L22)

For calibration, evaluate the contact veto and the positive chemistry rules separately. Use the cooperative branch as a candidate for testing hydrogen-bond support because the crystal pair already falls in its area range. The branch name does not establish assembly cooperativity. In 3MOP, C/G is one of three interfaces around an IRAK4 subunit. Compare published contacts from additional assemblies and isolated dimers against pose decoys before adjusting cutoffs or adding an assembly-aware rule. [Lin et al., Figure 2](https://wulab.tch.harvard.edu/_files/ugd/feeaaa_dde8d9122e1e4b3aafe1de0ad7d7e9bc.pdf#page=3)

## AlphaFold with templates

The job request and all five models matched both deposited construct sequences. All models came from seed `1122068685` with structural templates enabled. The original bundle included a template from 3MOP chain K (IRAK2) for the IRAK4 input. The ZIP at that path now contains the template-disabled run. [PDB chain assignments](https://www.rcsb.org/structure/3MOP)

All five models recovered the same 25 of 27 crystal contacts (92.6%). Dimer Cα RMSD was 0.855–0.892 Å. Each model had one patch with `High` confidence, `true` chemical feasibility, and a `Variant` interface label. Every model called MyD88 `IIb` and included `IIa (partial)` among the IRAK4 candidates. All had ipTM 0.86 and pTM 0.88. [Patch scores](alphafold-scores.tsv) · [Model comparison](alphafold-comparison.tsv)

| AF model | pDockQ2 max | Crystal contacts recovered | Contact precision | Dimer Cα RMSD (Å) |
| --- | ---: | ---: | ---: | ---: |
| 0 | 0.929 | 25/27 | 86.2% | 0.855 |
| 1 | 0.927 | 25/27 | 86.2% | 0.856 |
| 2 | 0.927 | 25/27 | 86.2% | 0.886 |
| 3 | 0.927 | 25/27 | 86.2% | 0.891 |
| 4 | 0.928 | 25/27 | 83.3% | 0.892 |

Contact recovery compares predicted and crystal interchain residue pairs at a 4.5 Å minimum heavy-atom distance, restricted to MyD88 positions 1–105 and IRAK4 positions 1–107. Precision divides recovered contacts by predicted contacts in that region. Dimer Cα RMSD uses one joint least-squares fit on those resolved positions. The comparison TSV also records IRAK4 Cα RMSD after fitting MyD88 alone.

The chemistry call changed on a closely recovered pose. The predictions had 1,037.5–1,080.3 Å² of buried area, above the rule's 1,000 Å² packing threshold. The MyD88 Glu104–IRAK4 Arg12 charged-atom distance was 2.72–3.11 Å in the predictions and 4.72 Å in the crystal. Under the current veto, substituting the crystal buried area into each predicted patch changes the call to `false`. Removing the short salt-bridge candidate alone also flipped the call under the former veto. Under the current veto, the measured heavy-atom footprint lets these patches pass without that salt bridge. The predictions also increased the published Asp100–Arg12 charged-atom separation from 4.68 Å to 5.50–5.61 Å. Residue numbers in this paragraph follow the deposition's author numbering. [Model comparison](alphafold-comparison.tsv) · [Feasibility rule](../../../sieve/interface/domain.py#L5)

## AlphaFold without templates

The updated ZIP has templates disabled on both chains and contains five models from seed `591180333`. Both construct sequences match the deposited FASTA. The paired and unpaired MSAs are byte-identical to the template-enabled run for both chains. The seed also changed, so the runs show recovery under both settings and cannot isolate the effect of templates on the small score differences. [Updated AlphaFold ZIP](fold_3mop_myd88_c_3mop_irak_g.zip)

All five models recovered the exact same set of 25 of 27 crystal contacts as the five template-enabled models. Each model again had one patch with `High` confidence, `true` chemical feasibility, and a `Variant` interface, with MyD88 `IIb` and IRAK4 `IIa (partial)` among the face candidates. ipTM was 0.86 and pTM was 0.88 in both runs. [Patch scores](alphafold-no-templates-scores.tsv) · [Model comparison](alphafold-no-templates-comparison.tsv)

| Measure | Templates enabled | Templates disabled |
| --- | ---: | ---: |
| Crystal contacts recovered | 25/27 | 25/27 |
| Contact precision | 83.3–86.2% | 83.3–86.2% |
| Dimer Cα RMSD (Å) | 0.855–0.892 | 0.878–0.939 |
| pDockQ2 max | 0.927–0.929 | 0.934–0.937 |
| Buried area (Å²) | 1,037.5–1,080.3 | 1,036.8–1,076.8 |
| Glu104–Arg12 charged-atom distance (Å) | 2.72–3.11 | 2.40–3.55 |

The chemistry discrepancy persists. Under the current veto, all five models still pass when the salt-bridge candidate is removed. Substituting the crystal buried area still flips each model to `false`. [Feasibility rule](../../../sieve/interface/domain.py#L5) · [Model comparison](alphafold-no-templates-comparison.tsv)

## Reproduce

From the `sieve` repository root with Sieve installed and `mkdssp` on `PATH`:

```sh
python data/interface-calibration/3mop/prepare.py
python scripts/alphafold-interface.py \
  data/interface-calibration/3mop/3mop-prepared.cif \
  --experimental --chains C G --domain C:DD --domain G:DD \
  --output data/interface-calibration/3mop/scores.tsv
python scripts/alphafold-interface.py \
  data/interface-calibration/3mop/fold_3mop_myd88_c_3mop_irak_g.zip \
  --chains A B --domain A:DD --domain B:DD \
  --output data/interface-calibration/3mop/alphafold-no-templates-scores.tsv
```

The saved scores used DSSP 4.6.1. A new run writes the absolute source path in the TSV.
