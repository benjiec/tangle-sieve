# AlphaFold interface evaluation

`alphafold-interface.py` writes a tall TSV of leaf patches with confidence,
chemical feasibility, and interface classification. It shares patch detection and
descriptors with the report-only `alphafold-pdockq2-patches.py`.

Supply domains explicitly to evaluate a selected pair:

```sh
alphafold-interface.py predictions.zip --chains A C \
  --domain A:DD --domain C:CARD --output interfaces.tsv
```

For batches with different chain annotations, pipe result rows and resolve names
through the manifest:

```sh
alphafold-find.py manifest.tsv names.txt |
  alphafold-interface.py - --manifest manifest.tsv \
    --domain-file sequences.tsv --output interfaces.tsv
```

The input also accepts a fold locator, extracted fold directory, or CIF
(with `--full-data`). Stdin accepts one locator per line or result rows with a
selected model. Domain mapping requires either `--chains` with a `--domain`
assignment for each selected chain or both `--manifest` and `--domain-file`.
With manifest lookup and no `--chains`, the command evaluates chain pairs
that match a registered interface profile.
Explicit chain assignments take precedence over domain-file lookup. The domain
TSV uses case-insensitive `Sequence Name` and `Domain Type` headers and exact
values. Additional columns are allowed. Missing or unknown domain assignments
and ambiguous profile matches are errors. An explicit `--chains` pair must
match a profile.

## TSV layout and shared measurements

Each patch has two rows, identified by `patch_id` and `sequence_index`.
Every export starts with the same identity, chain, shared measurement, and
call columns. Each run appends columns for the evaluated profiles in registry
order. Unavailable measurements and inapplicable profile fields are empty
TSV fields. The shared `interface`
column reports `Canonical`, `Atypical`, or `Variant` when classified, and is
empty otherwise. The shared `candidate face` column gives the profile's
face or pose on the corresponding chain row. All profiles use `High`,
`Medium`, `Low`, or `Reject` for `confidence`, and `true` or `false` for
`chemical feasibility`. Both fields use `NULL` for unavailable calls.

All profiles use the unrounded `pDockQ2 max` for `confidence`. The shared
thresholds are `High` at 0.60 or higher, `Medium` from 0.30 to below 0.60,
`Low` from 0.15 to below 0.30, and `Reject` below 0.15.

Shared measurements include per-partner burial, tight-contact residue counts
at 4.5 Å, region mean pLDDT, and Cα distance summaries. `contact basis`
identifies the residue pairs used for the Cα summaries. TRAF selects pairs
by heavy-atom distance. Death and TIR select pairs by Cα distance.
`pDockQ2 contact count` and `pDockQ2 distance cutoff` describe the
independent scoring selection. Interface structure comes from DSSP, with
unassigned positions marked in the summary.

The shared domain–domain feasibility rule vetoes a patch when nonpolar contact
density is at most 0.4 pairs per 100 Å², either partner has fewer than two
residues in 4.5 Å interchain heavy-atom contacts, and there is no salt bridge
candidate within 4 Å. Three or more steric overlap candidates independently
veto the patch. An unavailable heavy-atom footprint leaves feasibility
unavailable unless the steric veto already applies.

The cooperative branch accepts polar support when buried area is at least
800 Å² and below 1,400 Å², the carbon/sulfur contribution is at least 40%, and
there is at most one steric overlap candidate. The polar path also requires
at least two tight-contact residues per partner, three geometry-qualified
hydrogen-bond residue pairs, and three distinct donor residues. Donor residues
are counted by chain and residue number. The TSV reports both counts alongside
the qualified atom pairs.

Hydrogen-bond candidates are counted by atom pair. The shared qualified
bond columns use a donor–hydrogen–acceptor angle of at least 120° and
report unresolved donor geometry separately. The new nonpolar, salt, and
clash residue-pair columns use only the measured selection. Clash pairs
exclude geometry-qualified hydrogen-bond atom overlaps. The legacy contact
columns retain their existing counting rules, including the death profile's
expanded salt-candidate neighborhood. In the death profile, burial is
measured in the full chain-pair context and summed over patch residues. In
TRAF, burial, tight-contact counts, and chemistry use the selected receptor
region and `traf_chemistry_window`. Contact counts and Cα distances,
structure, hydropathy, and confidence summarize the original geometry window
reported in `region`.

## TIR profile

Use `--domain A:TIR --domain B:TIR` for two TIR-domain chains. The profile uses
the same 10 Å Cα patch extraction and chemical feasibility rule as Death, and
the shared pDockQ2 confidence function. For face calls, DSSP and the input
coordinates must yield a unique parallel sheet with βB–βA–βC–βD–βE adjacency.
`tir_strands` gives the inferred strand ranges. `tir_alpha_contacts` counts
residues in the intervals after βA through βE that make tight heavy-atom
contacts (4.5 Å) in the patch. The last interval runs to the chain end, so use
domain-only chains. Each interval groups its helices and loops without merging
helices. The BB loop ends at the start of the longest DSSP α-helix in the
βB–βC interval, with ties using the first helix. An isolated β-bridge within
that interval can contribute to the BB footprint. The CD loop still uses the
last DSSP α-helix before βD.

`candidate face` reports BB, EE, BC, or CD per chain. A full call needs at least
two residues covering a majority of that chain's tight-contact footprint.
Tied leading faces are listed as comma-separated partial calls, such as
`BB (partial), BC (partial)`.
Face and pair calls exclude contacts to residues outside the mapped TIR region.
Full BC calls require αC contact evidence. A uniquely leading BC footprint
with at least two contacts from distinct αB residues can yield `BC (partial)`
when αC contacts are absent. The pair call is blank if either chain has a
blank face call. With two full faces and direct contacts involving at least
two distinct residues per face, BE (BB–EE) and BCD (BC–CD) are `Canonical`,
and BC–BC is `Variant`. With partial or tied faces, a recognized mode is
`Variant` when it meets the same direct-contact minimum and accounts for
more than half of all tight residue-pair contacts used in face calling.
Other pairings with two face calls are `Atypical`, including exact contact
ties and explicitly mapped `none` faces. These provisional calls describe
face pairing. Different docked poses with the same face pairing can receive
the same call.

Face definitions follow the [MyD88 assembly study](https://doi.org/10.1038/s41467-021-22590-6).
The BC–BC assignment follows the [antiparallel MyD88 study](https://doi.org/10.1038/s41467-026-71836-8).

## RING–Ubc13 profile

Use `--domain A:RING --domain B:Ubc13`, or assign those domain types through
the manifest and domain TSV. The `ring_ubc` profile uses TIR's 10 Å Cα patch
extraction, pDockQ2 confidence, and chemical feasibility. Its topology calls
use heavy-atom residue-pair contacts at 4.5 Å within the current patch.

Ubc13 α1 is the unique DSSP α helix before the first β strand. The modeled
prefix must have uninterrupted DSSP assignments. The RING core requires a
unique pair of neighboring antiparallel β strands with an upstream `CxxC`
and a following α helix. The loop starts one residue before the first
cysteine and ends just before β1. The first cysteine is four to nine positions
before β1. The central helix has at least five residues and starts within
five sequence positions of the end of β2. A downstream strand paired with
either core strand is reported when present. Additional secondary structure
around the core is allowed.

`Canonical` requires at least two distinct Ubc13 α1 residues contacting at
least two distinct RING loop-1 residues, plus at least two distinct RING
central-helix residues contacting Ubc13 outside α1 in the same patch. `Variant`
requires two distinct α1 residues contacting the RING chain when the complete
RING footprint is unresolved or unsupported. `Atypical` requires a resolved
α1 with zero contacts and at least two contacting residues on each chain.
Unresolved α1 or sparse contacts without a verified α1 footprint yield a blank
interface call.

`candidate face` reports `Ubc alpha1` and `RING loop 1 + central alpha` on
the supported chain rows. `face status` reports assignment or the reason a
face is blank. `ring_ubc_spans` lists inclusive residue ranges.
`ring_ubc_contacts` counts distinct residues. On the RING side, `loop1` and
`alpha1_to_loop1` count the two partners of the loop-1 contact, and `alpha`
counts central-helix residues contacting Ubc13 outside α1. On the Ubc13
side, `alpha1` counts residues contacting the RING chain.

The reference footprint occurs in [3HCT](https://www.rcsb.org/structure/3HCT)
chains A/B and [3HCU](https://www.rcsb.org/structure/3HCU) chains A/B and C/D.

## Loop-linked coiled-coil profile

Use `Domain Type` value `coil` for both chains. The exported `interface_family`
is `loop_linked_coiled_coil`. Each discovery patch has two rows. The
`candidate face` lists participating DSSP α-helices by model residue number.
On a multi-helix face, the connector must have continuous peptide bonds and
be assigned as a loop, turn, bend, or polyproline II. A resolved intervening helix, strand, or
β-bridge fails the connector rule. `face status` gives the assignment or reason
for failure and lists the contacting helix partners, directions, and angles.

Each substantial helix pair requires at least 14 residues per helix, four
contacting residues per side at 4.5 Å heavy-atom distance, and 10 Å of contact
span per helix. Directions are parallel at 30° or less and antiparallel at
150° or more. The profile groups connected contacts with at least 10 Å of
common axial overlap. Contacts on separate stretches can belong to the same
discovery patch.

`Canonical` requires repeated complementary knobs-into-holes packing in
each region and a qualifying connector wherever one is needed. In a shared
region, the packing must connect all participating helices. `Variant` covers
partial complementary packing on a single region or a mixture of complete and
incomplete packing across regions. Resolved off-axis contacts, structured
connectors, or inadequate packing can yield `Atypical`. Sparse contacts and
missing assignments or atoms that could change the call leave it blank.

The profile discovers patches at 10 Å Cα distance, then scores pDockQ2 at
8 Å Cα distance on the combined helical contact footprint. It calculates
domain–domain chemical feasibility on that footprint with full-chain burial
context. Confidence and chemistry are independent of the interface label.

## monoUb–NZF profile

Use `Domain Type` values `mono_Ub` for one ubiquitin moiety and `TAB2_NZF`
for a TAB2/3-like NZF. The exported `interface_family` is `monoub_nzf`.
TAB2 may be an isolated domain or a full-length protein.

```sh
alphafold-interface.py predictions.zip --chains A B \
  --domain A:mono_Ub --domain B:TAB2_NZF --output monoub_nzf.tsv
```

The profile discovers patches at 10 Å Cα distance and scores pDockQ2 at 8 Å
using the mapped domains within each patch. The pose call uses minimum
heavy-atom residue-pair distances to identify a face. Sequence alignment maps
the reference positions to the input, and the four NZF cysteines are required.
DSSP codes are recorded when available.

- `Canonical` requires both TAB2-equivalent anchors (674/44 and 675/44)
  within 4.5 Å and at least half of the 17 recurrent distal-face pairs.
- `Variant` includes an assigned proximal-like face. It requires at least
  half of its 17 recurrent pairs and one tight contact from each proximal
  anchor group (678/44 or 681/44, and 685/46 or 685/47). A distal footprint
  with the same minimum recovery and one tight anchor also qualifies if the
  other anchor is within 5.5 Å. Its status is `partial footprint`.
- `Atypical` requires at least five tight pairs across three residues per
  domain, zero tight anchors, and less than one quarter of the recurrent pairs
  for each known face.
- Blank covers unresolved mappings, missing anchor atoms that prevent a call,
  sparse footprints, competing face assignments, and patches confined to TAB2
  flanking regions.

An assigned distal pose reports `NZF distal` and `Ub Ile44 patch (distal-like)`
on the respective chain rows. An assigned proximal pose reports `NZF proximal`
and `Ub Ile44 patch (proximal-like)`. Audit fields include mapped spans and
secondary structure, the reference set, anchor distances, and contact recall
for both faces. Matched and missing pairs refer to the assigned face or, for
unassigned rows, the face with higher recall. If those recalls tie, the list
describes the distal face. Core pairs use reference numbering. Flanking pairs
use input numbering. Both list the NZF residue first.

The shared chemical feasibility rule runs on the mapped patch. Burial retains
each full chain as its own structural context and counts occlusion by the
mapped partner selection. Flanking contacts are available for audit. The
reference contacts come from both faces of bound diubiquitin.
`Canonical` describes distal face agreement. MonoUb affinity and K63 linkage require
separate evidence.

The recurrent pairs come from
[3A9J](https://www.rcsb.org/structure/3A9J), [2WWZ](https://www.rcsb.org/structure/2WWZ),
and two copies in [2WX0](https://www.rcsb.org/structure/2WX0).
[3A9K](https://www.rcsb.org/structure/3A9K) is a held-out TAB3 structure.

## Death-family profile

The death profile accepts DD, DED, and CARD on either side. It detects patches at
10 Å, and normalizes helices for classification with a one-residue maximum
connector and an angle strictly below 75°. The interface field comes from the
face classifier. Chemical feasibility uses unrounded metrics. The
electrostatic predicate uses the magnitude of the signed
charge difference. Feasibility uses 100 Å when the minimum salt-bridge candidate
distance is unavailable. The raw distance column is empty.

DSSP discovery uses `--dssp`, then `SIEVE_DSSP`, then `mkdssp` on PATH. When DSSP
assignments are unavailable, the interface result is empty and the face status
records the reason.

The Python rule table in `sieve.interface.death` contains the DD, DED, and
CARD coverage heuristics transcribed from `coral/notes/interactome/dd_face_rules.tsv`.
Elements are `alpha1` through `alpha6` and `loop1-2` through `loop5-6`.
Faces are Ia, Ib, IIa, IIb, IIIa, IIIb. A domain may specify a subset of faces.
Duplicate domain/face/element rows are errors. Active minimum counts must be
positive integers; optional counts may be zero.

- `mandatory`: all such rows must pass.
- `alternative_or`: one OR group per domain/face; at least one must pass.
- `optional`: descriptive only; does not affect calling or ranking.
- `notes`: descriptive only. Motifs and conditional statements are not executed.

A full call meets all mandatory requirements and its OR group, if present.
Otherwise any contact with an active element gives `(partial)`. Optional-only
contacts give no face. Full calls rank first; within each group rank by minimum,
then mean fractional element coverage, using all mandatory elements and the
best-covered alternative. Ties follow Ia, Ib, IIa, IIb, IIIa, IIIb. Rank order
is not a probability and does not affect interface classification.

Exactly six DSSP H segments are numbered sequentially. G is permitted in the
intervening connectors with -, T, S. Other connector structures contribute zero
coverage. Missing DSSP assignments in the six-helix span or a different number
of H segments produce `NA` and a status reason. These assumptions do not validate
canonical topology or relative orientation; compare against known structures
before interpreting labels biologically.

Each side uses its own domain rules. Complementary pairs Ia/Ib, IIa/IIb, IIIa/IIIb
work in either orientation, including DD/DED: any full pair yields `Canonical`,
otherwise any complementary partial pair yields `Variant`. Other candidates
produce `Atypical`; either side `none` produces `None`; ineligibility produces
`NA` with precedence over `None`.

## Output

The first columns retain the [patch TSV layout](pDockQ2.md). There are two rows
per leaf patch, in chain order. The rows also include the family, chain domain,
face and status, model confidence scores, rule and normalization settings,
and the three evaluation results. Pair-level results repeat on both rows.

Output is replaced atomically. Model and pair errors are reported on stderr and
return a nonzero exit status. Successful rows are still written if available.

## Kink normalization

Only H segments separated by 1 through the configured maximum residues, all
assigned -, T, or S, qualify. G, I, E, B, P, and missing assignments do not.
The local N→C axes use the last four Cα positions of the first helix and the
first four of the second. For successive coordinate differences d0,d1,d2,
the axis is the normalized cross product (d1−d0) × (d2−d1), oriented N→C.
Missing/nonfinite coordinates, short helices, and degenerate axes prevent a merge.
No pLDDT threshold is used.

Original adjacent pairs are evaluated once. Connected qualifying pairs become
one H element, including connector residues; elements are then renumbered.
Exactly six resulting H elements are still required: a six-to-five merge yields
NA. Accepted original ranges/angles and geometry failures appear in `status 1/2`.
The TSV records `merge kinked helices`, `kink connector length`, and `kink angle`.

Raw DSSP summaries, patch membership, patch IDs, and patch metrics are unchanged.
These thresholds are uncalibrated heuristics. Review normalized assignments
against known domain structures before treating face labels as biological evidence.

## TRAF–SLiM interfaces

Annotate the receptor chain as `TRAF_MATH`, `TRAF2`, `TRAF3`, `TRAF5`,
`TRAF6`, or `MATH`, and the peptide chain as `SLiM`. The paralog
annotation is independent of pose classification.

```sh
python scripts/alphafold-interface.py fold.zip --output traf.tsv \
  --chains A B --domain A:TRAF_MATH --domain B:SLiM
```

Without `--math-window`, use an input construct with a complete MATH domain
at its C terminus. The evaluator scans DSSP β segments backward from the
last strand and checks their order and antiparallel Cα contacts to assign the
MATH landmarks. It can join short interruptions in a strand and scan past
terminal helices and loops. If DSSP has no assignments for the receptor,
the backbone hydrogen-bond detector is used instead. Use
`--math-window A:50-201` for known boundaries, tags, or extensions.

If automatic MATH assignment is unresolved, the evaluator searches the full
annotated receptor chain and reports the measured contacts, burial, pLDDT,
PAE, and pDockQ2 whenever the inputs support them. `region` records the
scoring span and `traf_status` identifies the full-chain fallback. Confidence
and chemical feasibility describe the selected patch and use the usual
thresholds when the inputs support them. The inferred MATH window and pose
classification are empty.

Use `--motif-window B:24-32` to supply an inclusive peptide interval for
scoring, pose determination, and chemistry. Otherwise the evaluator finds
peptide contacts within 6 Å and selects a compact five- or six-residue
`traf_motif_window` for scoring. `traf_scoring_sequence` records that window's
sequence on both patch rows, including when no motif rule matches. Pose
determination uses all peptide residues
in those 6 Å heavy-atom contacts and records their ranges in `traf_pose_window`.
Separated contacting runs are assessed independently. Competing poses or
registers leave the MATH face unresolved.

Pose classes use backbone and side-chain geometry from the input model.
`traf6` requires an ordered antiparallel β7 backbone ladder with at least
three hydrogen bonds spanning at least four sequence steps on both partners.
`traf2/3` requires a packing anchor followed by a β6–β7 loop polar anchor
within a five-residue span. A polar anchor can be supported by a qualified
hydrogen bond, a salt bridge, or two compatible side-chain contacts within
3.8 Å. The last case supplies pose evidence only. The MATH row puts
`traf6` or `traf2/3` in `candidate face` when the pose is assigned.
The SLiM row puts the strongest matching rule per family in `candidate face`.
The patch column `traf_motif_matches` records each of those matches as
`rule:chain:start-end:sequence`. Multiple entries are separated by semicolons.
`traf_motif_candidates` lists competing scoring windows when present.
The sequence check starts one residue before the TRAF6 β7 register or
at the TRAF2/3 packing anchor. It can read adjacent sequence outside the
scored window. For an unresolved pose with a selected contact site, a unique
motif supported by contacts can still appear on the SLiM row.

| SLiM rule | Pattern | Interface label with a matching MATH pose |
| --- | --- | --- |
| `traf6_binding_strict` | `P[^P]E[^P][^P][FYWDE]` | `Canonical` |
| `traf6_binding_permissive` | `P.[QE]..[FYWHDEILVKR]` | `Variant` |
| `traf2_binding_strict` | `P.[QE].[ST]` | `Canonical` |
| `traf2_binding_major_consensus` | `[PSAT].[QE]E` | `Canonical` |
| `traf2_binding_variant` | `P.[QEN].[STEDAG]` | `Canonical` |
| `traf2_binding_permissive` | `P.{1,2}[QEN].{1,2}[STEDAG]` | `Variant` |

Rules are checked in the order shown within each family. An atypical pose
or a named pose without a same-family motif exports `Atypical` when there
is enough evidence for the call. Unresolved poses, no-contact results, and
insufficient sequence evidence for a named pose leave `interface` empty.
See `traf_status` and `traf_pose_evidence` for the structural diagnostics.

The automatic selector evaluates feasibility on the geometry window first.
After pose selection, a match in the same family sets `traf_chemistry_window`
to the exact motif span and recalculates feasibility and its input metrics.
For a rule with multiple matching lengths, the shortest matching span is
used. An explicit `--motif-window` is used as supplied for chemistry.

Both directional pDockQ2 scores use the existing 8 Å Cα scoring contacts.
Chemical feasibility uses summed buried area and geometric contacts.
The provisional area floors are 250 Å² for mixed support, 400 Å² for
packing-only support, and 150 Å² for backbone pairing, with no upper area
bound. Override these floors using `--traf-threshold NAME=VALUE` with
`mixed_area`, `packing_area`, or `paired_area`.

With manifest-driven evaluation of all annotated pairs,
`traf_other_protomers` lists other evaluated MATH chains contacting the same
motif. Reference structures are stored only under `tests/fixtures/traf_slim`.
