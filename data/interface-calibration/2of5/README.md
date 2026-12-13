# 2OF5 human PIDD1–RAIDD death domain Type II interface

2OF5 is the crystal structure of the human PIDDosome death domain assembly. This case uses chain D (RAIDD) and chain K (PIDD1) from biological assembly 1. Both chains have six α-helices after Sieve's DSSP normalization. The pair includes the published Type II contacts between RAIDD Arg170 and PIDD1 Asp861 and between RAIDD Gln169 and PIDD1 Asp864, with minimum heavy-atom distances of 2.80 and 2.87 Å in the deposited pose. [PDB entry](https://www.rcsb.org/structure/2OF5) · [Park et al., Cell 2007](https://pmc.ncbi.nlm.nih.gov/articles/PMC2908332/)

## Experimental scores

The pair yields one `Canonical` patch with `IIa` on RAIDD and `IIb` on PIDD1, `false` chemical feasibility, and `NULL` confidence. It has 503.06 Å² of summed buried area, 39.71% C/S contribution, zero nonpolar residue pairs, one salt-bridge candidate at 2.80 Å, two qualified hydrogen-bond residue pairs from two distinct donors, and zero steric overlap candidates. [Patch scores](scores.tsv)

The patch clears the contact veto. Its buried area is below the 800 Å² cooperative minimum. The area falls in the lateral patch range, but the patch also needs at least 40% C/S contribution and greater nonpolar contact density to pass that branch. [Feasibility rule](../../../sieve/interface/domain.py#L31)

## Inputs

- The [prepared mmCIF](2of5-prepared.cif) retains chains D and K with construct residue numbering from the [deposited mmCIF](2of5-source.cif.gz). The [calibration command](../README.md) scores the pair in experimental mode.
- The [construct FASTA](construct.fasta) records PIDD1 (118 residues) and RAIDD (114 residues), including the deposited tags. The crystal resolves construct positions 1–100 in PIDD1 and 16–106 in RAIDD. [Residue map](residue-map.tsv)
- The extracted pair has 12 interchain residue pairs within 4.5 Å by minimum heavy-atom distance. The deposited assembly supplies the other PIDDosome interfaces. [Assembly structure](https://www.rcsb.org/structure/2OF5)
