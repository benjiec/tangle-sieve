#!/usr/bin/env python3
"""Run the interface calibration cases and compare them with expected answers."""
import argparse
import csv
import gzip
import math
from collections import defaultdict
from pathlib import Path
from tempfile import TemporaryDirectory

from Bio.PDB import MMCIFIO, MMCIFParser
from Bio.PDB.PDBExceptions import PDBConstructionException

from sieve.alphafold_interface import run
from sieve.alphafold_patch_metrics import ERRORS, jobs_for
from sieve.alphafold_result_format import PatchInput
from sieve.alphafold_secondary import find_dssp


DIRECTORY = Path(__file__).resolve().parent
EXPECTATIONS = DIRECTORY / 'expectations.tsv'
CASES = {
    '1rop-crystal': ('1rop/1rop-prepared.cif', ('A', 'B'), 'coil'),
    '1rop-af': ('1rop/fold_1rop_a_1rop_b.zip', ('A', 'B'), 'coil'),
    '3mop-crystal': ('3mop/3mop-prepared.cif', ('C', 'G'), 'DD'),
    '3mop-af': ('3mop/fold_3mop_myd88_c_3mop_irak_g.zip', ('A', 'B'), 'DD'),
    '7csq-nmr': ('7csq/7csq-source.cif.gz', ('A', 'B'), 'DD'),
    '2n97-nmr': ('2n97/2n97-source.cif.gz', ('A', 'B'), 'DD'),
    '2n97-af': ('2n97/fold_2n97_p75ntr_2n97_p75ntr.zip', ('A', 'B'), 'DD'),
    '2n97-af-templates': ('2n97/fold_2n97_p75ntr_2n97_p75ntr_template.zip', ('A', 'B'), 'DD'),
    '2of5-crystal': ('2of5/2of5-prepared.cif', ('D', 'K'), 'DD'),
    '2of5-af': ('2of5/fold_2of5_pidd1_k_2of5_raidd_d.zip', ('A', 'B'), 'DD'),
    '2of5-af-trimmed2-templates': ('2of5/fold_2of5_pidd1_k_2of5_raidd_d_trimmed2_template.zip', ('A', 'B'), 'DD'),
}
EXACT_FIELDS = ('confidence', 'chemical feasibility', 'interface')
TOLERANCES = {'total buried surface area': 2.0, 'pDockQ2 max': 0.005}
CONTACT_FIELDS = ('tight-contact residues 1', 'tight-contact residues 2')


def expectations(path):
    required = {'case', 'model', 'patch label', *EXACT_FIELDS, *TOLERANCES, *CONTACT_FIELDS}
    expected = defaultdict(dict)
    with path.open(encoding='utf-8', newline='') as stream:
        reader = csv.DictReader(stream, delimiter='\t', strict=True)
        columns = reader.fieldnames or []
        if set(columns) != required or len(columns) != len(required):
            raise ValueError(f'{path}: unexpected expectation columns')
        for row in reader:
            if None in row or None in row.values():
                raise ValueError(f'{path}:{reader.line_num}: incomplete expectation row')
            case = row['case']
            key = row['model'], row['patch label']
            if case not in CASES or not all(key) or key in expected[case]:
                raise ValueError(f'{path}:{reader.line_num}: invalid or duplicate case/model/patch {case} {key}')
            expected[case][key] = row
    if set(expected) != set(CASES):
        raise ValueError(f'{path}: missing expectations for {", ".join(sorted(CASES.keys() - expected.keys()))}')
    return expected


def prepare_ensemble(source, target):
    """Write each deposited NMR conformer as a single-model heavy-atom CIF."""
    entry = source.name.removesuffix('-source.cif.gz')
    parser = MMCIFParser(auth_chains=False, auth_residues=False, QUIET=True)
    with gzip.open(source, 'rt') as stream:
        ensemble = parser.get_structure(entry.upper(), stream)
    prepared = {}
    for model in ensemble:
        conformer = str(model.serial_num)
        model.serial_num = 1  # DSSP reads the first model of each prepared CIF.
        for residue in model.get_residues():
            for atom in list(residue):
                if atom.element in ('H', 'D'):
                    residue.detach_child(atom.id)
        path = target / f'{entry}-conformer-{conformer}.cif'
        writer = MMCIFIO()
        writer.set_structure(model)
        writer.save(str(path))
        prepared[str(path.resolve())] = conformer
    if not prepared:
        raise ValueError(f'{source}: no conformers found')
    return prepared


def compare(case, chains, actual, expected):
    def label(key):
        model, patch = key
        return f'{case} model {model} patch {patch}'

    for key in sorted(expected.keys() - actual.keys()):
        yield f'{label(key)}: missing patch'
    for key in sorted(actual.keys() - expected.keys()):
        yield f'{label(key)}: unexpected patch'
    for key in sorted(actual.keys() & expected.keys()):
        rows = actual[key]
        if sorted(row['chain'] for row in rows) != sorted(chains):
            yield f'{label(key)}: expected one row per chain {chains}, got {[row["chain"] for row in rows]}'
            continue
        if len({row['patch_id'] for row in rows}) != 1 or not rows[0]['patch_id']:
            yield f'{label(key)}: expected a shared patch ID on both chain rows'
        reference = expected[key]
        for row in rows:
            chain = row['chain']
            values = {field: row[field] for field in EXACT_FIELDS}
            values[CONTACT_FIELDS[chains.index(chain)]] = row['tight-contact residues']
            for field, observed in values.items():
                if observed != reference[field]:
                    yield f'{label(key)} chain {chain}: {field} expected {reference[field]!r}, got {observed!r}'
            for field, tolerance in TOLERANCES.items():
                observed, target = row[field], reference[field]
                if observed == target == '':
                    continue
                if observed and target and math.isclose(float(observed), float(target), rel_tol=0, abs_tol=tolerance):
                    continue
                yield f'{label(key)} chain {chain}: {field} expected {target!r} ± {tolerance}, got {observed!r}'


def check_case(case, expected, target, dssp):
    filename, chains, domain = CASES[case]
    source = DIRECTORY / filename
    experimental = source.suffix != '.zip'
    if source.suffix == '.gz':
        conformers = prepare_ensemble(source, target)
        requests = [PatchInput(locator) for locator in conformers]
    else:
        conformers = {str(source.resolve()): '1'} if experimental else {}
        requests = [PatchInput(str(source))]
    if experimental:
        available_models = set(conformers.values())
    else:
        discovery_errors = []
        models = [str(model) for _, model in jobs_for(requests[0], discovery_errors.append)]
        if discovery_errors:
            return [f'{case}: {error}' for error in discovery_errors]
        available_models = set(models)
        if len(available_models) != len(models):
            return [f'{case}: duplicate input model numbers']

    expected_models = {model for model, _ in expected}
    model_errors = [f'{case} model {model}: missing from input' for model in sorted(expected_models - available_models)]
    model_errors += [f'{case} model {model}: unexpected input model' for model in sorted(available_models - expected_models)]
    if model_errors:
        return model_errors

    output = target / f'{case}.tsv'
    if run(requests, output, chains=chains, domains=tuple(f'{chain}:{domain}' for chain in chains),
           experimental=experimental, dssp=dssp):
        return [f'{case}: interface scoring failed']
    actual = defaultdict(list)
    with output.open(encoding='utf-8', newline='') as stream:
        for row in csv.DictReader(stream, delimiter='\t', strict=True):
            model = conformers[row['source']] if experimental else row['model']
            actual[(model, row['patch label'])].append(row)
    return list(compare(case, chains, actual, expected))


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--dssp', help='mkdssp executable (or set SIEVE_DSSP)')
    args = parser.parse_args(argv)
    try:
        dssp = find_dssp(args.dssp)
        if dssp is None:
            raise ValueError('mkdssp is required; put it on PATH or set --dssp')
        expected = expectations(EXPECTATIONS)
    except (OSError, ValueError, csv.Error) as exc:
        parser.error(str(exc))

    failed = 0
    with TemporaryDirectory(prefix='sieve-calibration-') as directory:
        for case in CASES:
            try:
                errors = check_case(case, expected[case], Path(directory), dssp)
            except (*ERRORS, csv.Error, PDBConstructionException) as exc:
                errors = [f'{case}: {exc}']
            if errors:
                failed += 1
                for error in errors:
                    print(f'FAIL {error}')
                continue
            models = len({model for model, _ in expected[case]})
            print(f'PASS {case} ({models} {"model" if models == 1 else "models"})')
    print(f'{len(CASES) - failed}/{len(CASES)} calibration cases passed')
    return int(failed > 0)


if __name__ == '__main__':
    raise SystemExit(main())
