import csv
import gzip
from pathlib import Path
import sys

import pytest

ROOT = Path(__file__).resolve().parents[1]
sys.path[:0] = [str(ROOT / "src"), str(ROOT / "validation/paired_routes")]
from projected_markers import collect_hits, filter_projected_markers
from compare import annotation_assignments, colocalized, linkage


def paf_line(query, target, target_bp, start, score):
    fields = [query, "150", "0", "90", "+", target, str(target_bp), str(start),
              str(start + 90), "85", "90", "60", "np:i:100", f"ms:i:{score}", "AS:i:50"]
    return "\t".join(fields) + "\n"


def test_ties_before_length_tiebreak_and_unobserved_families(tmp_path):
    raw = tmp_path / "hits.paf.gz"
    with gzip.open(raw, "wt") as out:
        out.write(paf_line("M_X", "short", 500, 10, 130))
        out.write(paf_line("M_X", "long", 900, 25, 130))
        # Two homologous reference proteins at the same locus count once.
        out.write(paf_line("M_Y", "long", 900, 25, 130))
        out.write(paf_line("M_X", "long", 900, 100, 110))
        out.write("N_X\t10\t0\t0\t*\t*\t0\t0\t0\t0\t0\t0\n")
    reference, filtered, support = (tmp_path / name for name in ("ref.fa", "out.paf", "support"))
    reference.write_text(">M_X description\nAA\n>M_Y\nAA\n>N_X\nAA\n")
    filter_projected_markers(raw, reference, filtered, support)
    with support.open() as stream:
        m, n = csv.DictReader(stream, delimiter="\t")
    assert (m["family"], m["top_loci"], m["target_records"], m["status"]) == ("M", "2", "long|short", "ambiguous")
    assert (n["family"], n["top_loci"], n["status"]) == ("N", "0", "unobserved")
    selected = [line.split("\t") for line in filtered.read_text().splitlines()]
    assert [(row[0], row[5], row[-1]) for row in selected] == [("M_Y", "long", "130"), ("M_X", "long", "130")]
    reference.write_text(">M_X\nAA\n")
    with pytest.raises(ValueError, match="Query missing"):
        filter_projected_markers(raw, reference, filtered, support)
    raw = tmp_path / "bad.paf"
    raw.write_text(paf_line("M_X", "long", 900, 25, 130).replace("ms:i:130", "xy:i:130"))
    with pytest.raises(ValueError, match="missing AS or ms"):
        collect_hits(raw)


def test_rank_cutoff_and_reciprocal_ties(tmp_path):
    def hit(gene, family, score):
        return f"{gene} - {family} - 0 {score}\n"
    with gzip.open(tmp_path / "annotation.tbl.gz", "wt") as out:
        for gene in "abcdef":
            out.write(hit(gene,"family1",100))
        # A single winner with equally good assignments to two families.
        out.write(hit("x","family2",200))
        out.write(hit("x","family3",200))
        out.write(hit("x","weaker",190))
        out.write(hit("z","missing",95))
    with gzip.open(tmp_path / "coordinates.tsv.gz", "wt") as out:
        for i, gene in enumerate("abcdefx"):
            record = "two" if gene == "f" else "one"
            out.write(f"{gene}\t{record}\t+\t{i*100}\t{i*100+50}\n")
    result, historic = annotation_assignments(tmp_path, {"one","two"})
    assert historic["family1"] == {"one"}
    assert (result["family1"].status, result["family1"].loci, result["family1"].chromosome) == ("tied loci",6,None)
    assert result["family2"].status == result["family3"].status == "tied families"
    assert result["family2"].loci == 1
    assert result["weaker"].status == "no reciprocal assignment"
    assert result["missing"].status == "missing coordinates"
    with pytest.raises(ValueError, match="outside the retained FASTA"):
        annotation_assignments(tmp_path,{"one"})


def test_strict_threshold_and_colocalization():
    markers = {str(i): ("A" if i<10 else "B") for i in range(20)}
    hits = {f: ("one" if int(f)<10 else "two") for f in markers}
    assert linkage(hits,markers,.005) == {("A","one"),("B","two")}
    assert linkage(hits,markers,.000001) == set()
    assert colocalized({("A","one"),("C","one"),("B","two")}) == {("A","C")}
