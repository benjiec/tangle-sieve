# 2OF5 human PIDD1–RAIDD death domain Type II interface

2OF5 is the crystal structure of the human PIDDosome death domain assembly. This case uses chain D (RAIDD) and chain K (PIDD1) from biological assembly 1. Both chains have six α-helices after Sieve's DSSP normalization. The pair includes the published Type II contacts between RAIDD Arg170 and PIDD1 Asp861 and between RAIDD Gln169 and PIDD1 Asp864, with minimum heavy-atom distances of 2.80 and 2.87 Å in the deposited pose. [PDB entry](https://www.rcsb.org/structure/2OF5) · [Park et al., Cell 2007](https://pmc.ncbi.nlm.nih.gov/articles/PMC2908332/)

## Experimental scores

The pair yields one `Canonical` patch with `IIa` on RAIDD and `IIb` on PIDD1, `false` chemical feasibility, and `NULL` confidence. It has 503.06 Å² of summed buried area, 39.71% C/S contribution, zero nonpolar residue pairs, one salt-bridge candidate at 2.80 Å, two qualified hydrogen-bond residue pairs from two distinct donors, and zero steric overlap candidates. [Patch scores](scores.tsv)

The patch clears the contact veto. Its buried area is below the 800 Å² cooperative minimum. The area falls in the lateral patch range, but the patch also needs at least 40% C/S contribution and greater nonpolar contact density to pass that branch. [Feasibility rule](../../../sieve/interface/domain.py#L31)

## Inputs

- The [prepared mmCIF](2of5-prepared.cif) retains chains D and K with construct residue numbering from the [deposited mmCIF](2of5-source.cif.gz). The [calibration command](../README.md) scores the pair in experimental mode.
- Use **one copy of PIDD1 (118 residues) and one copy of RAIDD (114 residues)** from the [construct FASTA](construct.fasta) in one AlphaFold job with structural templates disabled. The sequences include the deposited tags. The crystal resolves construct positions 1–100 in PIDD1 and 16–106 in RAIDD. [Residue map](residue-map.tsv)
- The extracted pair has 12 interchain residue pairs within 4.5 Å by minimum heavy-atom distance. The two-chain AlphaFold job tests recovery of this specific face without the neighboring subunits present in the crystal assembly. [Assembly structure](https://www.rcsb.org/structure/2OF5)

## AlphaFold without templates

Seed `693030382` produced five models with structural templates disabled on both chains. The job request and all five models match the full deposited constructs, with PIDD1 as chain A and RAIDD as chain B. [AlphaFold ZIP](fold_2of5_pidd1_k_2of5_raidd_d.zip)

All five models have ipTM **0.81** and `High` Sieve confidence. Each recovers **0 of 12** contacts from the crystal Type II pair, despite making 28–30 predicted contacts at the same 4.5 Å heavy-atom cutoff. The two published Type II residue pairs are 27.3–31.2 Å apart in the predictions. After independent Cα fits over resolved residues, PIDD1 RMSD is 0.91–0.96 Å and RAIDD RMSD is 0.59–0.62 Å. After fitting PIDD1 alone, the RAIDD RMSD is 32.2–33.0 Å. This comparison tests the selected D/K pose. Assigning the predicted pose to another PIDDosome interface would require comparing it with the other deposited PIDD1–RAIDD pairs. [Model comparison](alphafold-no-templates-comparison.tsv)

Sieve leaves the interface call blank in all five models. RAIDD has seven normalized DSSP α-helical segments, including an extra segment at construct positions 15–18. Chemistry passes in models 0, 1, 2, and 4 via the cooperative polar branch. Model 3 has two qualified hydrogen-bond residue pairs from two donors, below the minimum of three for each count. [Patch scores](alphafold-no-templates-scores.tsv) · [Feasibility rule](../../../sieve/interface/domain.py#L31)

## Trimmed AlphaFold run with templates

Seed `490125749` produced five models with templates enabled for both chains. PIDD1 A uses deposited construct positions **8–102** (95 aa), and RAIDD B uses **15–114** (100 aa), including the RAIDD C-terminal His tag. Both ranges extend beyond the crystal helix 1–6 spans (PIDD1 13–97 and RAIDD 24–103). They retain all 12 crystal contacts. The exported template hits do not include 2OF5. [Template-enabled ZIP](fold_2of5_pidd1_k_2of5_raidd_d_trimmed2_template.zip) · [Residue map](residue-map.tsv)

All five models have ipTM **0.85–0.86**, `High` Sieve confidence, and pass chemistry through the cooperative polar branch. Both chains have six normalized DSSP helices in every model, so Sieve assigns an interface type. Model 1 scores `Canonical` through PIDD1 `Ib` and RAIDD `Ia`. The other four score `Variant`. The crystal pose is `IIb` on PIDD1 and `IIa` on RAIDD. [Patch scores](alphafold-trimmed2-templates-scores.tsv)

Every model recovers **0 of 12** contacts in the crystal D/K pose. The two published Type II residue pairs are 27.3–29.8 Å apart across predictions. Each model shares 23–26 of its 26–29 contacts with model 0 of the full-construct template-free run, using deposited construct numbering and the 4.5 Å heavy-atom cutoff. The trimmed job changed sequence boundaries, template use, and the seed. A run with the same trimmed sequences and seed with templates disabled would test the template setting for this construct. [Template-enabled comparison](alphafold-trimmed2-templates-comparison.tsv) · [Template-free comparison](alphafold-no-templates-comparison.tsv)
