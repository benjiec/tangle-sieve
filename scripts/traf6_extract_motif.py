"""Extract strict TRAF6 hits using the scanner's zero-based, half-open query coordinates."""
import argparse
import csv
import sys

from tangle import open_file_to_read
from tangle.sequence import read_fasta_as_dict
from sieve.interface.traf_motif import TRAF6_BINDING_STRICT

HEADER = ('Protein Accession', 'Consensus Start', 'Consensus End', 'Motif',
          'Upstream', 'Downstream')


def extract(stream, sequences, upstream=3, downstream=0):
    reader = csv.DictReader(stream, delimiter='\t')
    required = {'target_accession', 'query_accession', 'query_start', 'query_end'}
    missing = required.difference(reader.fieldnames or ())
    if missing:
        raise ValueError(f"missing columns: {', '.join(sorted(missing))}")
    for row in reader:
        if row['target_accession'] != TRAF6_BINDING_STRICT:
            continue
        acc = row['query_accession']
        location = f'line {reader.line_num}, {acc}'
        if acc not in sequences:
            raise ValueError(f'{location}: missing FASTA sequence')
        sequence = sequences[acc]
        try:
            start, end = int(row['query_start']), int(row['query_end'])
        except (TypeError, ValueError):
            raise ValueError(f'{location}: invalid query coordinates') from None
        if start < 0 or end - start != 6 or end > len(sequence):
            raise ValueError(f'{location}: invalid six-residue interval [{start}, {end})')
        if row.get('target_model') and row['target_model'].upper() != sequence[start:end].upper():
            raise ValueError(f'{location}: target_model disagrees with FASTA [{start}, {end})')
        left = max(0, start - upstream)
        right = min(len(sequence), end + downstream)
        yield (acc, row['query_start'], row['query_end'], sequence[left:right],
               start - left, right - end)


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('motifs', help='motif DetectedTable TSV or -')
    parser.add_argument('--fasta', required=True, help='protein FASTA or -')
    parser.add_argument('--upstream', type=int, default=3)
    parser.add_argument('--downstream', type=int, default=0)
    args = parser.parse_args(argv)
    if args.motifs == args.fasta == '-':
        parser.error('only one input can use stdin')
    if min(args.upstream, args.downstream) < 0:
        parser.error('flank lengths must be nonnegative')
    try:
        sequences = read_fasta_as_dict(args.fasta)
        with open_file_to_read(args.motifs) as stream:
            writer = csv.writer(sys.stdout, delimiter='\t', lineterminator='\n')
            writer.writerow(HEADER)
            writer.writerows(extract(stream, sequences, args.upstream, args.downstream))
    except (ValueError, OSError, csv.Error) as exc:
        parser.error(str(exc))


if __name__ == '__main__':
    main()
