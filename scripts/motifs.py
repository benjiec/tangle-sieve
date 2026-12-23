import argparse
from collections import defaultdict
import csv
import re
import sys
from typing import Literal, NamedTuple

from sieve.interface.traf_motif import TRAF6_BINDING_STRICT
from tangle import open_file_to_read, unique_batch
from tangle.detected import DetectedTable
from tangle.sequence import read_fasta_as_dict

class Motif(NamedTuple):
    pattern: str
    name: str
    pfam: Literal["outside"] | tuple[str, ...] | None = None


KINASE_PFAMS = ("PF00069", "PF07714")
CASPASE_PFAMS = ("PF00656",)
PFAM_ACCESSION = re.compile(r"(PF[0-9]{5})(?:\.[0-9]+)?")

MOTIFS = (
    Motif(r"P[^P]E[^P][^P][FYWDE]", TRAF6_BINDING_STRICT, pfam="outside"),
    Motif(r"P.[QE].[ST]", "traf2_binding_strict", pfam="outside"),
    Motif(r"P.[QEN].[STEDAG]", "traf2_binding_variant", pfam="outside"),
    Motif(r"[VIL][AILV][ILV]K", "kinase_beta3_lysine", pfam=KINASE_PFAMS),
    Motif(r"HRD", "kinase_hrd", pfam=KINASE_PFAMS),
    Motif(r"DFG", "kinase_dfg", pfam=KINASE_PFAMS),
    Motif(r"QAC[QR]G", "caspase_catalytic_cysteine", pfam=CASPASE_PFAMS),
    Motif(r"QAC[GSEKN]G", "caspase_catalytic_alt1", pfam=CASPASE_PFAMS),
    Motif(r"[SP]AC[QR]G", "caspase_catalytic_alt2", pfam=CASPASE_PFAMS),
    Motif(r"[^Q][^A]C[QR]G", "caspase_catalytic_alt3", pfam=CASPASE_PFAMS),
    Motif(r"[DEILVWP].{2}DA[VITKMA]P[FYIWVSAL]", "caspase_bir_strict", pfam=CASPASE_PFAMS),
    Motif(r"[DEILVWP].{2}D[ASG].[PAVEG].", "caspase_bir_relaxed", pfam=CASPASE_PFAMS),
)


def read_pfam_domains(path, sequences):
    domains = defaultdict(list)
    mismatched_accessions = set()
    required = {"query_accession", "target_accession", "query_start", "query_end"}
    with open_file_to_read(path) as stream:
        reader = csv.DictReader(stream, delimiter="\t")
        missing = required.difference(reader.fieldnames or ())
        if missing:
            raise ValueError(f"{path}: missing Pfam TSV columns: {', '.join(sorted(missing))}")
        for row in reader:
            location = f"{path}:{reader.line_num}"
            query = row["query_accession"]
            target = row["target_accession"]
            if not query or not target:
                raise ValueError(f"{location}: missing query or target accession")
            family = PFAM_ACCESSION.fullmatch(target)
            if family is None:
                continue
            try:
                start = int(row["query_start"])
                end = int(row["query_end"])
            except (TypeError, ValueError):
                raise ValueError(f"{location}: Pfam query coordinates must be integers") from None
            if start < 1 or end < start:
                raise ValueError(f"{location}: invalid Pfam query interval {start}..{end} for {query}")
            sequence = sequences.get(query)
            if sequence is not None:
                if end > len(sequence):
                    mismatched_accessions.add(query)
                else:
                    domains[query].append((family[1], start - 1, end))
    return domains, mismatched_accessions


def matches_pfam(rule, start, end, domains):
    if rule is None:
        return True
    if rule == "outside":
        return not any(start < right and left < end for _, left, right in domains)
    return any(family in rule and left <= start and end <= right
               for family, left, right in domains)


def main(argv=None):
    parser = argparse.ArgumentParser(
        description="Scan protein FASTA for candidate TRAF, kinase, and caspase motifs.",
        epilog="Query coordinates are zero-based and half-open.",
    )
    parser.add_argument("input")
    parser.add_argument("output")
    parser.add_argument(
        "--pfam-tsv",
        help="Filter motifs using a Pfam DetectedTable TSV with 1-based inclusive query coordinates. "
             "All input proteins must have been scanned. Proteins with hits beyond the FASTA length "
             "are skipped. Omitting this option runs a regex-only scan.",
    )
    args = parser.parse_args(argv)
    if args.input == args.pfam_tsv == "-":
        parser.error("FASTA and --pfam-tsv cannot both read from standard input")

    sequences = read_fasta_as_dict(args.input)
    pfam_domains = None
    mismatched_accessions = set()
    if args.pfam_tsv is not None:
        try:
            pfam_domains, mismatched_accessions = read_pfam_domains(args.pfam_tsv, sequences)
        except (OSError, ValueError, csv.Error) as error:
            parser.error(str(error))
    batch = unique_batch()

    motifs = [(re.compile(motif.pattern), motif) for motif in MOTIFS]
    rows = []

    for accession, sequence in sequences.items():
        if accession in mismatched_accessions:
            print(f"Warning: skipping {accession}: Pfam hit extends past the FASTA sequence "
                  f"({len(sequence)} residues)", file=sys.stderr)
            continue
        domains = pfam_domains.get(accession, ()) if pfam_domains is not None else ()
        for pattern, motif in motifs:
            for match in pattern.finditer(sequence):
                if pfam_domains is not None and not matches_pfam(motif.pfam, *match.span(), domains):
                    continue
                rows.append(dict(
                    detection_type="sequence",
                    detection_method="other",
                    batch=batch,
                    query_accession=accession,
                    query_database="_",
                    target_accession=motif.name,
                    target_database="Motif",
                    target_model=match.group(),
                    query_start=match.start(),
                    query_end=match.end(),
                    target_start=1,
                    target_end=len(match.group()),
                ))

    DetectedTable.write_tsv(args.output, rows)


if __name__ == "__main__":
    sys.exit(main())
