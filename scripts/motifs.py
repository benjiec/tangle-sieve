import argparse
import re
import sys

from tangle import unique_batch
from tangle.detected import DetectedTable
from tangle.sequence import read_fasta_as_dict

MOTIFS = (
    (r"P.E..[FYWDE]", "traf6_binding_strict"),
    (r"P.[QE]..[FYWHDEILVKR]", "traf6_binding_permissive"),
    (r"P.[QE].[ST]", "traf2_binding_strict"),
    (r"P.[QEN].[STEDAG]", "traf2_binding_variant"),
    (r"P.{1,2}[QEN].{1,2}[STEDAG]", "traf2_binding_permissive"),
    (r"[VIL][AILV][ILV]K", "kinase_beta3_lysine"),
    (r"HRD", "kinase_hrd"),
    (r"DFG", "kinase_dfg"),
    (r"QAC[QR]G", "caspase_catalytic_cysteine"),
)


def main(argv=None):
    parser = argparse.ArgumentParser(
        description="Scan protein FASTA for candidate TRAF, kinase, and caspase motifs.",
        epilog="Query coordinates are zero-based and half-open.",
    )
    parser.add_argument("input")
    parser.add_argument("output")
    args = parser.parse_args(argv)

    sequences = read_fasta_as_dict(args.input)
    batch = unique_batch()

    motifs = [(re.compile(pat), motif) for pat, motif in MOTIFS]
    rows = []

    for accession, sequence in sequences.items():
        for pattern, motif in motifs:
            for match in pattern.finditer(sequence):
                rows.append(dict(
                    detection_type="sequence",
                    detection_method="other",
                    batch=batch,
                    query_accession=accession,
                    query_database="_",
                    target_accession=motif,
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
