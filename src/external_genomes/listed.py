"""Genomes listed by hand: sources too small or too irregular for a reader of their own.

data/external_genomes_listed.tsv holds one row per assembly in the catalog's
own columns: BIPAA's chromosome-scale arthropod assemblies, single Dryad
deposits, and portal assemblies whose files could not be listed by a script.
Each row says where its level comes from (level_evidence) and what reuse terms
the source states. The duplicate check treats these rows like any other source.
"""
import csv
from pathlib import Path

from .catalog import COLUMNS, empty_row

DEFAULT = Path(__file__).resolve().parents[2] / "data" / "external_genomes_listed.tsv"


def catalog(path=DEFAULT):
    with open(path, newline="") as handle:
        rows = list(csv.DictReader(handle, delimiter="\t"))
    unknown = set(rows[0]) - set(COLUMNS) if rows else set()
    if unknown:
        raise ValueError(f"{path}: columns not in the catalog: {', '.join(sorted(unknown))}")
    return [empty_row(**{k: v for k, v in row.items() if v}) for row in rows]
