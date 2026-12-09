import csv
import io
import json
import math
import os
import re
import zipfile
from dataclasses import dataclass
from itertools import combinations
from statistics import mean, median

from Bio.PDB import MMCIFParser
from Bio.Data.PDBData import protein_letters_3to1

from sieve.alphafold_files import model_number


PDOCKQ2_PARAMETERS = (1.31034849, 84.7326239, 0.0747157696, 0.00501886443)
OUTPUT_COLUMNS = [
    "source", "model", "scope", "chain 1", "chain 2", "region 1", "region 2",
    "contact count", "interface residues 1", "interface residues 2",
    "interface pLDDT 1", "interface pLDDT 2", "normalized PAE 1 to 2",
    "normalized PAE 2 to 1", "pDockQ2 1 to 2", "pDockQ2 2 to 1",
    "pDockQ2 max",
]


@dataclass(frozen=True)
class Residue:
    chain: str
    number: int
    token_index: int
    plddt: float
    ca: tuple[float, float, float]
    token_indices: tuple[int, ...] = ()


def parse_region(value):
    match = re.fullmatch(r"([^:]+):(\d+)-(\d+)", value)
    if not match:
        raise ValueError(f"invalid region {value!r}; expected CHAIN:START-END")
    chain, start, end = match.group(1), int(match.group(2)), int(match.group(3))
    if start < 1 or end < start:
        raise ValueError(f"invalid region {value!r}; require 1 <= START <= END")
    return chain, start, end


def collect_regions(values):
    regions = {}
    for value in values:
        chain, start, end = parse_region(value)
        if chain in regions:
            raise ValueError(f"more than one region specified for chain {chain}")
        regions[chain] = [(start, end)]
    return regions


def region_label(ranges):
    return "all" if ranges is None else ",".join(f"{start}-{end}" for start, end in ranges)


def _selected(number, ranges):
    return ranges is None or any(start <= number <= end for start, end in ranges)


def _distance(first, second):
    return math.sqrt(sum((a - b) ** 2 for a, b in zip(first, second)))


DISTANCE_STATS = {'min': min, 'max': max, 'median': median, 'mean': mean}


def ca_distance_metrics(distances):
    """Summarize the Cα distances of the supplied interface contact pairs."""
    values = list(distances.values())
    metrics = {f'contact distance {name}': stat(values) if values else ''
               for name, stat in DISTANCE_STATS.items()}
    for index in (0, 1):
        nearest = {}
        for pair, distance in distances.items():
            key = pair[index]
            nearest[key] = min(nearest.get(key, math.inf), distance)
        metrics.update({f'nearest contact distance {name} {index + 1}':
                        stat(nearest.values()) if nearest else ''
                        for name, stat in DISTANCE_STATS.items()})
    return metrics


def region_confidence(first, second):
    metrics = {}
    for side, selection in enumerate((first, second), 1):
        values = [r.plddt for r in selection]
        metrics[f'region mean pLDDT {side}'] = mean(values) if values and all(
            v is not None and math.isfinite(v) and 0 <= v <= 100 for v in values
        ) else None
    return metrics


def _mean(values):
    return sum(values) / len(values) if values else 0.0


def _pdockq2(normalized_pae, interface_plddt):
    if normalized_pae == 0.0 or interface_plddt == 0.0:
        return 0.0
    length, midpoint, slope, intercept = PDOCKQ2_PARAMETERS
    x = normalized_pae * interface_plddt
    return length / (1.0 + math.exp(-slope * (x - midpoint))) + intercept


def parse_model(cif_text, full_data):
    if full_data.get('_experimental'):
        from sieve.interface.experimental import load_prepared_model

        model = load_prepared_model(cif_text)
        return {
            chain.id: [Residue(chain.id, residue.id[1], -1, None, tuple(map(float, residue['CA'].coord)))
                       for residue in chain if 'CA' in residue]
            for chain in model
        }, None
    if '_assembly' in full_data:
        metadata = full_data['_assembly']
        structure = MMCIFParser(QUIET=True).get_structure('assembled', io.StringIO(cif_text))
        residues = {}
        for chain in structure[0]:
            known = metadata['chains'][chain.id].get('plddt_known', False)
            residues[chain.id] = [Residue(chain.id, int(r.id[1]), -1,
                float(r['CA'].bfactor) if known else None, tuple(float(x) for x in r['CA'].coord))
                for r in chain if 'CA' in r]
        return residues, None
    chain_ids = full_data.get("token_chain_ids")
    residue_ids = full_data.get("token_res_ids")
    pae = full_data.get("pae")
    if not isinstance(chain_ids, list) or not isinstance(residue_ids, list):
        raise ValueError("full-data JSON lacks token_chain_ids or token_res_ids")
    if len(chain_ids) != len(residue_ids):
        raise ValueError("token_chain_ids and token_res_ids have different lengths")
    token_by_residue = {}
    for index, key in enumerate(zip(chain_ids, residue_ids)):
        key = (str(key[0]), int(key[1]))
        token_by_residue.setdefault(key, []).append(index)
    if not isinstance(pae, list) or len(pae) != len(chain_ids) or any(
        not isinstance(row, list) or len(row) != len(chain_ids) for row in pae
    ):
        raise ValueError("PAE matrix dimensions do not match token metadata")

    structure = MMCIFParser(QUIET=True).get_structure("alphafold", io.StringIO(cif_text))
    residues = {}
    observed_tokens = set()
    for chain in structure[0]:
        chain_residues = []
        for residue in chain:
            if "CA" not in residue:
                continue
            number = int(residue.id[1])
            key = (chain.id, number)
            if key not in token_by_residue:
                raise ValueError(f"CIF residue {chain.id}:{number} has no token mapping")
            atom = residue["CA"]
            indices = token_by_residue[key]
            if len(indices) > 1:
                if residue.resname in protein_letters_3to1:
                    raise ValueError(f"duplicate token mapping for chain {chain.id} residue {number}")
                heavy_atoms = [a for a in residue if a.element not in ('H', 'D')]
                if len(indices) != len(heavy_atoms):
                    raise ValueError(f"PTM token count does not match heavy atoms for {chain.id}:{number}")
            if any(i in observed_tokens for i in indices):
                raise ValueError(f"ambiguous CIF residue mapping for {chain.id}:{number}")
            observed_tokens.update(indices)
            chain_residues.append(Residue(
                chain.id,
                number,
                indices[0],
                float(atom.bfactor),
                tuple(float(value) for value in atom.coord),
                tuple(indices),
            ))
        residues[chain.id] = chain_residues
    missing = sorted(set(chain_ids) - set(residues))
    if missing:
        raise ValueError(f"CIF lacks chains present in token metadata: {', '.join(missing)}")
    missing_tokens = sorted(set(range(len(chain_ids))) - observed_tokens)
    if missing_tokens:
        index = missing_tokens[0]
        raise ValueError(
            f"token mapping {chain_ids[index]}:{residue_ids[index]} has no CIF C-alpha atom"
        )
    return residues, pae


def validate_regions(regions, residues):
    for chain, ranges in regions.items():
        if chain not in residues:
            raise ValueError(f"region refers to unknown chain {chain}")
        known = {residue.number for residue in residues[chain]}
        for start, end in ranges:
            absent = next((number for number in range(start, end + 1) if number not in known), None)
            if absent is not None:
                raise ValueError(f"region {chain}:{start}-{end} includes absent residue {absent}")


def score_pair(chain1, chain2, residues, pae, regions, cutoff=8.0):
    selected1 = [r for r in residues[chain1] if _selected(r.number, regions.get(chain1))]
    selected2 = [r for r in residues[chain2] if _selected(r.number, regions.get(chain2))]
    return score_selections(chain1, chain2, selected1, selected2, pae,
                            regions.get(chain1), regions.get(chain2), cutoff)


def score_selections(chain1, chain2, selected1, selected2, pae, ranges1, ranges2, cutoff=8.0):
    """Score independent selections, preserving original PAE indices even on one chain."""
    contacts = [(r1, r2) for r1 in selected1 for r2 in selected2 if _distance(r1.ca, r2.ca) <= cutoff]
    interface1 = {r1.number: r1 for r1, _ in contacts}
    interface2 = {r2.number: r2 for _, r2 in contacts}
    plddt1 = _mean([residue.plddt for residue in interface1.values()]) if all(r.plddt is not None for r in interface1.values()) else None
    plddt2 = _mean([residue.plddt for residue in interface2.values()]) if all(r.plddt is not None for r in interface2.values()) else None
    def confidence(first, second):
        # Normalize each token pair before averaging; every residue pair has equal weight.
        return _mean([1.0 / (1.0 + (float(pae[i][j]) / 10.0) ** 2)
                      for i in (first.token_indices or (first.token_index,))
                      for j in (second.token_indices or (second.token_index,))])
    norm12 = _mean([confidence(r1, r2) for r1, r2 in contacts]) if pae is not None else None
    norm21 = _mean([confidence(r2, r1) for r1, r2 in contacts]) if pae is not None else None
    score12 = _pdockq2(norm12, plddt1) if pae is not None else None
    score21 = _pdockq2(norm21, plddt2) if pae is not None else None
    return {
        "chain 1": chain1,
        "chain 2": chain2,
        "region 1": region_label(ranges1),
        "region 2": region_label(ranges2),
        "contact count": len(contacts),
        "interface residues 1": ",".join(str(number) for number in sorted(interface1)),
        "interface residues 2": ",".join(str(number) for number in sorted(interface2)),
        "interface pLDDT 1": plddt1,
        "interface pLDDT 2": plddt2,
        "normalized PAE 1 to 2": norm12,
        "normalized PAE 2 to 1": norm21,
        "pDockQ2 1 to 2": score12,
        "pDockQ2 2 to 1": score21,
        "pDockQ2 max": max(score12, score21) if pae is not None else None,
    }


def score_model(cif_text, full_data, regions=None, cutoff=8.0, *, comparisons=None, expected_chains=None):
    if cutoff <= 0:
        raise ValueError("distance cutoff must be greater than zero")
    regions = regions or {}
    residues, pae = parse_model(cif_text, full_data)
    if expected_chains is not None and set(residues) != set(expected_chains):
        raise ValueError(f"expected chains {sorted(expected_chains)}, got {sorted(residues)}")
    validate_regions(regions, residues)
    if comparisons is not None:
        rows = []
        for chain1, ranges1, chain2, ranges2 in comparisons:
            validate_regions({chain1: ranges1}, residues)
            validate_regions({chain2: ranges2}, residues)
            selected1 = [r for r in residues[chain1] if _selected(r.number, ranges1)]
            selected2 = [r for r in residues[chain2] if _selected(r.number, ranges2)]
            if not selected1 or not selected2:
                raise ValueError("comparison has an empty residue selection")
            if chain1 == chain2 and {r.number for r in selected1} & {r.number for r in selected2}:
                raise ValueError("same-chain comparison selections overlap")
            row = score_selections(chain1, chain2, selected1, selected2, pae, ranges1, ranges2, cutoff)
            row["scope"] = "regional"
            rows.append(row)
        return rows
    return score_pairs(residues, pae, regions, cutoff)


def score_pairs(residues, pae, regions=None, cutoff=8.0):
    regions = regions or {}
    rows = []
    for chain1, chain2 in combinations(residues, 2):
        full_row = score_pair(chain1, chain2, residues, pae, {}, cutoff)
        full_row["scope"] = "full"
        rows.append(full_row)
        if chain1 in regions or chain2 in regions:
            regional_row = score_pair(chain1, chain2, residues, pae, regions, cutoff)
            regional_row["scope"] = "regional"
            rows.append(regional_row)
    return rows


def score_zip(path, regions=None, cutoff=8.0, *, comparisons=None, expected_chains=None, expected_models=None):
    rows = []
    with zipfile.ZipFile(path) as archive:
        names = archive.namelist()
        models = {model_number(name): name for name in names if model_number(name) is not None}
        if len(models) != sum(model_number(name) is not None for name in names):
            raise ValueError(f"archive contains duplicate model numbers: {path}")
        if expected_models is not None and len(models) != expected_models:
            raise ValueError(f"expected {expected_models} models, got {len(models)}: {path}")
        if not models:
            raise ValueError(f"archive contains no *_model_N.cif files: {path}")
        for number, cif_name in sorted(models.items()):
            prefix = cif_name.removesuffix(f"model_{number}.cif")
            data_name = f"{prefix}full_data_{number}.json"
            if data_name not in names:
                raise ValueError(f"model {number} lacks matching {data_name}")
            cif_text = archive.read(cif_name).decode("utf-8")
            full_data = json.loads(archive.read(data_name))
            for row in score_model(cif_text, full_data, regions, cutoff,
                                   comparisons=comparisons, expected_chains=expected_chains):
                row["source"] = os.path.basename(path)
                row["model"] = number
                rows.append(row)
    return rows


def read_model_files(cif_path, full_data_path, regions=None, cutoff=8.0):
    with open(cif_path, encoding="utf-8") as stream:
        cif_text = stream.read()
    with open(full_data_path, encoding="utf-8") as stream:
        full_data = json.load(stream)
    rows = score_model(cif_text, full_data, regions, cutoff)
    number = model_number(os.path.basename(cif_path))
    for row in rows:
        row["source"] = os.path.basename(cif_path)
        row["model"] = "" if number is None else number
    return rows


def write_rows(rows, output):
    writer = csv.DictWriter(output, fieldnames=OUTPUT_COLUMNS, delimiter="\t", lineterminator="\n")
    writer.writeheader()
    for row in rows:
        formatted = dict(row)
        for column in OUTPUT_COLUMNS:
            if isinstance(formatted.get(column), float):
                formatted[column] = f"{formatted[column]:.6f}"
        writer.writerow(formatted)


def best_row(rows, scope=None):
    candidates = rows if scope is None else [row for row in rows if row["scope"] == scope]
    return max(candidates, key=lambda row: row["pDockQ2 max"]) if candidates else None


def best_rows_by_pair(rows):
    grouped = {}
    for row in rows:
        key = (row["chain 1"], row["chain 2"])
        grouped.setdefault(key, []).append(row)
    return [
        (key, best_row(grouped[key], "full"), best_row(grouped[key], "regional"))
        for key in sorted(grouped)
    ]


def best_full_scores_by_pair(rows):
    return {
        key: full["pDockQ2 max"]
        for key, full, _regional in best_rows_by_pair(rows)
        if full is not None
    }


def full_scores_by_model_and_pair(rows):
    scores = {}
    for row in rows:
        if row["scope"] != "full":
            continue
        key = (row["model"], row["chain 1"], row["chain 2"])
        if key in scores:
            raise ValueError(
                f"duplicate full score for model {row['model']} pair "
                f"{row['chain 1']}-{row['chain 2']}"
            )
        scores[key] = row["pDockQ2 max"]
    return scores


def score_column_name(row):
    if row["scope"] == "full":
        return f"{row['chain 1']}_{row['chain 2']}_pDockQ2_max"
    return (
        f"{row['chain 1']}_{row['region 1']}_"
        f"{row['chain 2']}_{row['region 2']}_pDockQ2_max"
    )


def scores_by_model_and_column(rows):
    scores = {}
    for row in rows:
        key = (row["model"], score_column_name(row))
        if key in scores:
            raise ValueError(f"duplicate score for model {key[0]} column {key[1]}")
        scores[key] = row["pDockQ2 max"]
    return scores
