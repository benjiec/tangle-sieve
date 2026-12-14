# Sieve

Untangle protein sequences curated using the Tangle schema.


## Setup

Requires Python 3.13 (3.14 won't work because pyarrow issues).

Create a virtual env and run the following to install dependencies

```
python -m pip install --only-binary=:all: pyarrow==20.0.0
pip install -e .
```

You will need the following two external tools

  * TargetP: e.g. you can use a docker image, by default it is assumed to be "local-targetp:2.0"
  * Gimme: installed via pip

Aliase `sieve-py` to the python executable in the virtualenv. E.g.

```
alias sieve-py='venv-sieve/bin/python3'
```


## Finding proteins with Pfam domains

`pfam-find-matches.py` searches the configured curated Pfam detection table
(`Defaults.area_protein_pfam_tsv()`); it does not take an input filename.
Provide one or more accession expressions:

```bash
sieve-py sieve/scripts/pfam-find-matches.py PF07714 PF00069 PF00531
sieve-py sieve/scripts/pfam-find-matches.py 'PF00069?' PF00531 --ordered
sieve-py sieve/scripts/pfam-find-matches.py 'PF00069{3,5}' PF00531 --ordered --allow-overlap
```

By default, output is headerless TSV containing protein accession and genome
(database) accession, sorted by database then protein. Hits from different
query databases are never combined. Additional domains not named in the
request are ignored, including for overlap checking.

### Counts and architecture

Quote expressions containing quantifiers so the shell passes them literally.
These operators repeat whole domain hits, not characters in accession names;
this is not a general regular-expression interface.

| Expression | Required number of hits |
| --- | --- |
| `PF00069` | At least one |
| `'PF00069+'` | At least one |
| `'PF00069?'` | Zero or one |
| `'PF00069*'` | Zero or more |
| `'PF00069{3,5}'` | Three through five, inclusive |
| `'PF00069{3}'` | Exactly three |
| `'PF00069{0}'` | None |

Bounds apply to **all** distinct hits for requested domains after E-value
filtering. A protein with six copies fails `{3,5}`; two copies fail `?`, with
or without `--ordered`. Versions are removed before counting unless
`--exact-match` is used. Duplicate rows with the same normalized accession and
coordinate interval count once.

Without `--ordered`, domain order is unrestricted. Repeating an identical
expression is redundant; different expressions for the same normalized
accession contribute summed count bounds.

With `--ordered`, hits are sorted by their lower query coordinate and must
match the entire requested architecture after unrequested domains are removed.
Each expression consumes a consecutive block of matching hits, subject to its
bounds. For example, `A B` accepts `A A X B B`, but rejects `A B A` and `B A`;
`A B A` explicitly requests separate A blocks. Here A, B, and X stand for
Pfam accessions. Optional blocks may consume no hits. Different requested
domains with identical start coordinates fail ordered matching because their
order is unresolved, even with `--allow-overlap`.

By default, requested-domain hits must not overlap: each interval must end
strictly before the next starts (coordinates are inclusive). Sharing an
endpoint counts as overlap. `--allow-overlap` permits overlaps in either mode;
ordering still uses interval starts. Reversed coordinate pairs are normalized
to their lower and upper endpoints.

If every expression permits zero hits, proteins represented in the detection
table after E-value filtering can match even without any requested domain.
Proteins absent from that table are not candidates.

### Arguments and options

| Argument | Behavior |
| --- | --- |
| `pfam_accession [pfam_accession ...]` | One or more accession expressions, with optional repetition bounds. Plain accessions mean at least one in either mode. |
| `--ordered` | Require the architecture in argument order; default is unordered. |
| `--allow-overlap` | Permit overlapping requested-domain hits; default is false. This is a flag, not an option taking `True` or `False`. |
| `--exact-match` | Compare full accessions, including versions. By default, both requested and detected accessions are truncated at the first dot. |
| `--max-evalue FLOAT` | Only count detections with E-value less than or equal to this threshold. No threshold is applied by default. |
| `--taxon VALUE` | Require an exact, case-insensitive match to a taxonomy value from domain/superkingdom through species in the configured genome taxonomy table. Missing taxonomy does not match. |
| `--sequence-source VALUE` | Require an exact, case-sensitive `sequence_source` value in the configured sequence manifest, matching protein accession, database, and protein type. Missing entries or source values are excluded. |
| `-o PATH`, `--output PATH` | Write full protein FASTA instead of TSV, using `CuratedProtein.sequence()`. Proteins missing from the manifest are skipped with a message on stderr. |
| `--match-only` | With `--output`, write each matching domain region instead of the full protein. Requires exactly one accession expression; multiple expressions raise an argument error. Architecture/count filters are applied before regions are emitted. Headers contain protein accession, requested expression, start, and end. A zero-hit match emits no region. |
| `-h`, `--help` | Show command-line help. |

Filters combine: a protein must satisfy domain counts, ordering/overlap rules,
and any taxonomy/source restrictions. TSV matching consults the sequence
manifest only when `--sequence-source` is supplied; FASTA retrieval also uses
it.

```bash
# Exact versions, source and taxonomy filters, full-length FASTA
sieve-py sieve/scripts/pfam-find-matches.py PF00069.27 PF00531.19 \
  --exact-match --taxon cnidaria --sequence-source ncbi \
  --max-evalue 1e-10 --output matches.faa

# Individual regions for one domain expression
sieve-py sieve/scripts/pfam-find-matches.py 'PF00069+' \
  --match-only --output regions.faa
```


## Random Tools

Use this to look at the composition of a NCBI protein accession in terms of exons

```
sieve-py sieve/scripts/protein-exons.py <accession>
```

Use this to convert HMMer domtbl format to a TSV

```
python3 sieve/scripts/domtbl-tsv.py
```

Use this to create FASTA with unique entries

```
tangle-py tangle/scripts/fasta-unique-sequences.py input.faa unique.faa
```

The AlphaFold patch-analysis command is `scripts/alphafold-pdockq2-patches.py`.

For automatic spatial contact-patch detection and recursive bridge splitting,
use `alphafold-pdockq2-patches.py`. See the [algorithm specification and usage](docs/pDockQ2.md)
for input mapping, equations, parameters, output columns, and a reusable Methods paragraph.


### External executable configuration

DSSP (`mkdssp`) is the only external executable used by the AlphaFold patch-analysis
pipeline. Configure its installed location in your shell (for persistence, add to
`~/.zshrc`):

```sh
export SIEVE_DSSP="/path/to/dssp/bin/mkdssp"
```

Discovery order is `--dssp PATH`, then `$SIEVE_DSSP`, then `mkdssp` on `$PATH`.
Paths containing spaces are supported; the value names an executable, not a
shell command with arguments. Invalid or empty explicit settings cause an error
instead of falling back. `--no-dssp` overrides all discovery and retains the other
descriptors. If no executable is configured or found, secondary structure is
reported as unassigned. There is no repository-local installation fallback.

Install DSSP with its required runtime dictionaries; pointing to the executable
alone does not configure or relocate those dictionaries. Sieve does not install,
move, or delete DSSP when this variable is set.


## HMM scan on genome

Use the following to run HMM detection on a genome, add `--target-accession` to limit to a contig

```
needle-py needle/scripts/hmmsearch-genome.py \
  nfkb_ikb.hmm \
  ncbi/ncbi_dataset/data/GCF_002042975.1/genomic.fna \
  output.search.tsv

needle-py needle/scripts/export-protein-results.py \
  --query-database-name GCF_002042975.1 \
  ncbi/ncbi_dataset/data/GCF_002042975.1/genomic.fna output.search.tsv \
  output.fragments.tsv output.proteins.faa

heap-py heap/scripts/hmmscan.py \
  --query-database-name GCF_002042975.1 \
  --target-database-name nfkb_ikb \
  output.proteins.faa output.hmm.tsv
```

The `output.hmm.tsv` file contains final HMM scores on detected proteins.


## Artifacts/Filtering based workflows

Define rules for proteins using abstractions in `sieve/rules.py`.

In a Tangle setup (see `tangle/README.md` for environment variables and
directory structure), use the following to select HMM-detected and NCBI
curated proteins matching a specific KO (K04564 is an example), then build an
artifact directory containing the original and leader-candidate sequences:

```
sieve-py sieve/scripts/ko-find-matches.py K04564 --taxon cnidaria | \
  PYTHONPATH=coral sieve-py sieve/scripts/build-protein-artifacts.py \
    -r coral.rules.mt_MnSOD_cnidaria.rule \
    --artifacts-dir res-mt_MnSOD_cnidaria
```

`build-protein-artifacts.py` reads tab-separated protein and genome accessions
from standard input, so it can be composed with `ko-find-matches.py` or
`pfam-find-matches.py`. It uses curated Pfam detections when a leader rule is
anchored to a Pfam domain.

An artifact directory contains:

* `input.faa`: original protein sequences.
* `sequences.faa`: discovered candidate sequences.
* `sequences.tsv`: candidate-to-original associations, candidate start
  metadata, and the candidate's start coordinate on the original protein.
* `genomic_loci.tsv`: genomic locus metadata for curated inputs, written when
  required by the rule or requested with `--write-loci`.

`sequences.tsv` also records an inclusive `end aa 1b` when candidate sequences
are C-terminally bounded.

Builders are incremental. Re-adding identical sequences and metadata is
idempotent, and newly discovered candidates are added. An accession that has a
different sequence is rejected. If a curated protein accession occurs in more
than one genome with the same sequence, the first genome is retained and later
genomes are ignored; their candidates and locus rows are not added.

`build-protein-artifacts.py` skips genomic-locus collection unless the selected
rule requires it. Genomic rules such as `TFMotifs` enable it automatically.
Pass `--write-loci` to create `genomic_loci.tsv` for other downstream uses.

If using DeepLoc to classify leaders, then submit the FASTA in
`res-mt_MnSOD_cnidaria/sequences.faa` to DeepLoc and download results to
`deeploc.csv`.

`ko-find-matches.py --sequence-source VALUE` keeps only matches with that
exact, case-sensitive `sequence_source` in the configured sequence manifest.
The lookup requires matching protein accession, database, and protein type;
missing entries or source values are excluded. This filter combines with all
existing filters and applies to TSV, full FASTA, and `--match-only` output.
Without this option, TSV matching does not consult the manifest.

```bash
sieve-py sieve/scripts/ko-find-matches.py K04564 --sequence-source ncbi
```

`ko-find-matches.py --taxon` filters KO matches by an exact,
case-insensitive taxonomy value at any supported rank before candidate
discovery and rule evaluation. Genomes without a matching taxonomy row are
excluded.

Use `--match-starts-before POSITION` to require the KO hit to start at or
before a 1-based protein position (`query_start <= POSITION`). Use
`--match-ends-before POSITION` to require the hit to end at or before a
position (`query_end <= POSITION`). When both options are supplied, the same
hit must satisfy both constraints. A protein with multiple hits is included if
any one hit satisfies all supplied constraints. For example:

```
sieve-py sieve/scripts/ko-find-matches.py K04564 \
  --taxon cnidaria \
  --match-starts-before 50 \
  --match-ends-before 200
```

Pass `-o OUTPUT.faa` to write the full matched protein sequences as FASTA
instead of printing the protein and genome accessions as tab-separated rows.

Use `--max-evalue-rank VALUE` to retain only detection rows whose e-value rank
is at most `VALUE`. Ranks are calculated separately for each protein after
excluding hits whose bit score is below an available bit-score threshold. Hits
without a bit-score threshold remain eligible. The default maximum rank is `1`.
Position constraints are applied to these same rows. For example, this requires
one hit to have e-value rank at most 3 and start at or before protein position
50:

```
sieve-py sieve/scripts/ko-find-matches.py K04564 \
  --max-evalue-rank 3 \
  --match-starts-before 50
```

Evaluate the completed artifact directory with fresh Pfam, KO, and HMM
alignment results:

```
PYTHONPATH=coral sieve-py sieve/scripts/check-artifacts-by-rules.py \
  -r coral.rules.mt_MnSOD.rule \
  --artifacts-dir res-mt_MnSOD_cnidaria \
  --pfam-hmm assets/pfam.hmm \
  --ko-hmm assets/k04564.hmm \
  --ko-thresholds assets/k04564_threshold.tsv \
  --cpus 8 \
  --deeploc-csv deeploc.csv
```

Rule evaluation never discovers leaders. It uses only the candidates recorded
by the build step. Pfam searches use HMMER gathering thresholds (`--cut_ga`).
KO searches disable gathering thresholds and require the model-specific
threshold file supplied with `--ko-thresholds`.

Use `--cpus N` to pass `--cpu N` to both Pfam and KO `hmmsearch` processes.
When omitted, Sieve leaves HMMER's CPU setting unspecified.

Dump sequences (original protein sequence plus discovered leaders, if leader
discovery was performed) that passed all the rules to a FASTA file

```
sieve-py sieve/scripts/rule-results-to-fasta.py \
  --artifacts-dir res-mt_MnSOD_cnidaria --output mt_MnSOD_cnidaria.faa --taxon cnidaria
```

The --taxon option can filter results by taxonomy (this can be the literal
value - not just a word - matching any of domain, phylum, family, class, order,
genus)

Construct MSA and HMM profiles

```
docker run --platform linux/amd64 \
  --rm -v .:/app pegi3s/muscle \
  -in /app/mt_MnSOD_cnidaria.faa -out /app/mt_MnSOD_cnidaria.msa

hmmbuild mt_MnSOD_cnidaria.hmm mt_MnSOD_cnidaria.msa
```

Use the following to search every candidate in an artifact directory and
compute a threshold for a new HMM profile. Candidate rows whose `pass all`
value is `true` are labeled positive; all other rows are labeled negative.
Threshold discovery deliberately searches without `--cut_ga`.
Thresholds use HMMER full-sequence bit scores rather than domain bit scores.
The output appends the HMMER `--domtblout` used for scoring as comment-prefixed
lines under `# hmmsearch domtblout`, so individual domain scores remain
available without making the threshold TSV invalid.

```
PYTHONPATH=coral sieve-py sieve/scripts/hmmsearch-threshold.py \
  --hmm mt_MnSOD_cnidaria.hmm \
  --artifacts-dir mt_MnSOD_cnidaria \
  --output mt_MnSOD_cnidaria_thresholds.tsv
```

Alternatively, supply positive and complete FASTA files. Accessions in the
positive FASTA are labeled positive; all other accessions in the complete
FASTA are labeled negative. Repeated accessions are ignored after their first
occurrence. This mode also uses full-sequence bit scores.

```
PYTHONPATH=coral sieve-py sieve/scripts/hmmsearch-threshold.py \
  --hmm mt_MnSOD_cnidaria.hmm \
  --positive-fasta mt_MnSOD_cnidaria.faa \
  --all-fasta cn_PF00061.faa \
  --output mt_MnSOD_cnidaria_thresholds.tsv
```

Bound FASTA sequences between one N-terminal and one C-terminal profile-HMM
domain hit. Both searches use `--cut_ga`, then `hmmalign` maps the requested HMM
positions to exact sequence coordinates. A sequence is omitted with a report on
stderr unless it has exactly one hit from each model and both hits span their
requested model positions. Output accessions record the inclusive source
coordinates as `X_bounded_A-B`:

```
PYTHONPATH=coral sieve-py sieve/scripts/bound-fasta-by-hmms.py \
  --n-hmm n-terminal.hmm \
  --c-hmm c-terminal.hmm \
  --fasta proteins.faa > bounded.faa
```

Use `--n-position 2` or `--c-position 197` to require alternative HMM
alignment endpoints. Use `--acc-desc DESC` to append `|DESC` to every output
accession; for example, `X_bounded_A-B|DESC`. Descriptions cannot contain
whitespace. For an existing pipe-delimited accession such as
`X|species|label`, the boundary is inserted before the first pipe:
`X_bounded_A-B|species|label`.

Build the same artifact format from a protein FASTA. Supply `--pfam-hmm` when
Pfam detections are needed for anchored leader discovery:

```
PYTHONPATH=../coral sieve-py ../sieve/scripts/build-fasta-artifacts.py \
  --fasta transcript_proteins.faa \
  -r coral.rules.mt_MnSOD_cnidaria.rule_fasta \
  --artifacts-dir tmp \
  --pfam-hmm assets/pfam.hmm
```

If the construction rule contains `KO.matches("K04564", bound_cterm=True)`,
also supply `--ko-hmm`. The builder searches without `--cut_ga` or a threshold
file and truncates candidates at the greatest matching inclusive `query_end`:

```
PYTHONPATH=../coral sieve-py ../sieve/scripts/build-fasta-artifacts.py \
  --fasta transcript_proteins.faa \
  -r coral.rules.mt_MnSOD_cnidaria.rule_fasta \
  --artifacts-dir tmp \
  --ko-hmm assets/k04564.hmm
```

The FASTA and curated builders can add records to the same artifact directory.
Candidate accessions must remain globally unique; repeated protein accessions
follow the first-genome policy described above.

To use DeepLoc, submit `tmp/sequences.faa` after all build steps and download
the results to a file such as `deeploc.csv`. Then evaluate the artifacts:

```
PYTHONPATH=../coral sieve-py ../sieve/scripts/check-artifacts-by-rules.py \
  -r coral.rules.mt_MnSOD_cnidaria.rule_fasta \
  --artifacts-dir tmp \
  --pfam-hmm assets/pfam.hmm \
  --ko-hmm assets/k04564.hmm \
  --ko-thresholds assets/k04564_threshold.tsv \
  --deeploc-csv deeploc.csv
```

The Pfam and KO HMM files are also registered for `HMMAlignment(...)` rules
that refer to their basenames. Additional alignment profiles can be supplied
through repeatable, non-recursive `--hmm-dir` options.


## Align transcripts to locus CDS sequences

Align every nucleotide transcript against every exon-only locus CDS, testing
both the transcript and its reverse complement:

```sh
python scripts/align-transcripts-to-loci.py loci.fasta transcripts.fasta scores.tsv
```

Existing output TSV files are appended to; the header is written only for new
or empty files. Repeated runs append repeated results without deduplication.

Stdout also reports `transcript_accession: locus_accession, score`, one result
per line with no header. The score is normalized. Every rank-1 locus is printed, including ties
and zero-score results when no positive alignment exists.

Defaults are `--match 2 --mismatch -3 --gap-open -5 --gap-extend -1`.
A gap of length k scores `gap_open + (k - 1) * gap_extend`. All four parameters
are configurable; match must be positive and other scores nonpositive and finite.
The primary `score` is `100 * raw_score / (match * transcript_length)`.
It ranges from 0 to 100: 100 means an exact, uninterrupted full-transcript match
under the default penalties. This is a similarity score, not a probability.
Unaligned locus flanks are free. Local alignment can select just one region if
joining multiple regions would reduce the score; it never reports negative scores.

The TSV contains every pair, grouped in transcript input order and ranked by
descending raw score, then descending transcript coverage, then fewer gap bases.
Exact ties on these three values share a competition rank (1, 1, 3) and preserve
locus input order. Both orientations use the same selection criteria; a remaining
orientation tie favors `+`. Only Biopython's first optimal alignment per orientation
is inspected, so secondary metrics are not optimized across equivalent tracebacks.

`transcript_coverage` is the fraction of transcript bases paired with locus bases
(including mismatches, excluding insertions). `identity` is the fraction of paired
bases that are identical A/C/G/T bases. Both are fractions from 0 to 1. Gap counts
and gap bases include internal insertions and deletions. Coordinates are zero-based,
end-exclusive, and refer to the original input sequences even on the `-` strand.
No positive alignment produces score 0, strand `.`, and blank coordinates.

FASTA IDs must be unique within each file. Empty files, empty sequences, and
invalid nucleotide characters are rejected. Lowercase is accepted and U becomes T.
IUPAC ambiguity symbols are accepted but always receive the mismatch score, even
when identical; ambiguous bases therefore cannot inflate exact-match scores.
The script loads both FASTAs and computes alignments sequentially.

These defaults need calibration against your biological examples. In particular,
legitimate exon omissions may incur the same penalties as an undesired scattered
match. Compare known locus assignments while varying gap-open and gap-extension
scores before treating the ranking as evidence of transcript origin.

## Calling External Tools

Some of the above scripts call the following tools.

Use targetP for leader classification,

```
docker run --rm --platform linux/amd64 -v .:/data local-targetp:2.0 -fasta query.faa -org non-pl -format short -stdout
```

Use gimmemotifs to detect TF motifs

```
gimme scan locus.fna -b -c 0.85
```

## AlphaFold sequence manifest

Use `scripts/alphafold-manifest.py INPUT_DIRECTORY candidates.faa manifest.tsv`
with `sieve-py` to inventory chain identities and copy counts across directories
and nested ZIPs. Successful folds are checkpointed in the TSV for later runs.
See [manifest format and cache behavior](docs/alphafold-manifest.md).

List model confidence scores for one manifest sequence ID:

```sh
sieve-py scripts/alphafold-list-results.py manifest.tsv b911edee
sieve-py scripts/alphafold-list-results.py manifest.tsv b911edee --highest
```

Output is headerless TSV: `fold_locator`, `fold_id`, `model_id`, `ipTM`, `pTM`.
Omitting `--highest` lists all models. Bare `--highest` selects the highest
`0.8*ipTM+0.2*pTM`; explicit choices are `ipTM`, `pTM`, and `ipTM8_pTM2`.
See [selection rules and examples](docs/alphafold-manifest.md#select-the-highest-scoring-model).

### AlphaFold Rosetta interface analysis

Use `scripts/alphafold-rosetta-interface.py` to score a locator or piped
list-results model with Dockerized Rosetta. Requires `--interface A:B`; optionally preserve files with
`--output DIRECTORY`. Add `--tsv` for a headered summary with one row per model.
See [usage and protocol](docs/alphafold-rosetta-interface.md).

### AlphaFold Rosetta fold integrity

Pipe list-results into `scripts/alphafold-rosetta-integrity.py -` for complex and
isolated-chain exposure, packing, buried-polar, and energy diagnostics.
Use `--tsv` for headered rows and optional `--output DIRECTORY` to retain
atom/residue tables and provenance. See [usage and metric definitions](docs/alphafold-rosetta-integrity.md).
