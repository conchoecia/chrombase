import io
import sys
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
sys.path.insert(0, str(ROOT / "scripts"))
from select_coverage import decisions

from chromosome_coordinates import placements, to_chromosome, to_records
from chromosome_inventory import inventory
from nuclear import exclusion


def record(name, length, unit="Primary Assembly", role="assembled-molecule"):
    return {
        "assembly_accession": "GCF_019279795.1",
        "refseq_accession": name,
        "assembly_unit": unit,
        "chr_name": name,
        "length": length,
        "role": role,
        "assigned_molecule_location_type": "Chromosome",
    }


def test_lungfish_membership_and_organelles():
    rows = [
        record("1.part0", 2000000000),
        record("1.part1", 2000000000),
        record("1.part2", 1260428656),
        record("mitochondrial_genome", 16000),
    ]
    summary, _, parts = inventory("GCF_019279795.1", rows, 5260444656)
    assert (
        summary["retained_fasta_records"],
        summary["assembly_supported_chromosomes"],
    ) == (3, 1)
    assert sum(p["length_bp"] for p in parts) == 5260428656
    assert exclusion(rows[-1]) == "organelle"


def test_fly_coverage_and_denominator():
    rows = [
        record("4", 2568912),
        record("unloc", 265443244, role="unlocalized-scaffold"),
    ]
    summary, groups, _ = inventory("GCF_019279795.1", rows, 268012156)
    assert round(summary["retained_fraction"] * 100, 2) == 0.96
    assert len(groups) == 2 and not next(decisions([summary], 0.5))["included"]
    assert (
        inventory("GCF_019279795.1", rows, 20)[0]["coverage_status"]
        == "exceeds denominator"
    )


def test_units_split_coordinates_and_unknown_gaps():
    rows = [record("1.part0", 8), record("1.part1", 5)]
    other = dict(rows[0], refseq_accession="hap2_record", assembly_unit="haplotype 2")
    summary, _, allparts = inventory("GCF_019279795.1", rows + [other], 21)
    assert summary["assembly_supported_chromosomes"] == 2
    agp = "chr\t1\t8\t1\tW\t1.part0\t1\t8\t+\nchr\t9\t10\t2\tN\t2\tscaffold\tyes\tmap\nchr\t11\t15\t3\tW\t1.part1\t1\t5\t-\n"
    layout = placements(allparts[:2], io.StringIO(agp), "chr")
    for rid in layout:
        lo, hi = to_chromosome(layout[rid], 1, 3)
        assert to_records(layout, lo, hi)[0][:3] == (rid, 1, 3)
    assert to_records(layout, 7, 12) == [
        ("1.part0", 7, 8, "+"),
        (None, 8, 10, None),
        ("1.part1", 3, 5, "-"),
    ]
    with pytest.raises(ValueError):
        placements(allparts[:2], io.StringIO(agp.replace("\tN\t", "\tU\t")), "chr")
    with pytest.raises(ValueError):
        placements(allparts, io.StringIO(agp), "chr")


def test_unsplit_id_and_agp_alias_preserve_coordinates():
    row = record("1", 500)
    row.update(genbank_accession="CM000111.2", refseq_accession="NC_000111.1")
    _, _, parts = inventory(row["assembly_accession"], [row], 500)
    assert parts[0]["coordinate_status"] == "deposited record"
    agp = "one\t1\t500\t1\tW\tCM000111.2\t1\t500\t+\n"
    layout = placements(parts, io.StringIO(agp), "one")
    assert to_chromosome(layout["NC_000111.1"], 0, 500) == (0, 500)
    assert to_records(layout, 1, 4) == [("NC_000111.1", 1, 4, "+")]


def test_unplaced_scaffolds_without_reported_length():
    # NCBI omits "length" for the unplaced scaffolds of some assemblies (GCA_000233375.4).
    unplaced = record("Un", None, role="unplaced-scaffold")
    del unplaced["length"]
    unplaced["refseq_accession"] = "NW_1.1"
    summary, groups, parts = inventory("GCF_019279795.1", [record("1", 100), unplaced], 100)
    assert summary["retained_bp"] == 100 and summary["excluded_bp"] == 0 and len(parts) == 1
    assert any(g["disposition"].endswith("length not reported") for g in groups)
    chromosome = record("2", None)
    del chromosome["length"]
    with pytest.raises(ValueError, match="No reported length"):
        inventory("GCF_019279795.1", [chromosome], 100)
