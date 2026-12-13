"""Offline checks for the public source survey. Never follow a file link."""

import csv
import runpy
from pathlib import Path
import re
import sys
from urllib.parse import urlsplit

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
from external_genomes import catalog

SURVEY = ROOT / "validation" / "genome_sources"


def test_survey_tables_are_public_metadata():
    for path in SURVEY.glob("*.tsv"):
        with path.open(encoding="utf-8", newline="") as handle:
            reader = csv.DictReader(handle, delimiter="\t")
            assert len(reader.fieldnames) == len(set(reader.fieldnames))
            for record in reader:
                assert None not in record and None not in record.values()
                assert record["source"] and (record.get("entry_url") or record.get("landing_url"))
                for field, value in record.items():
                    assert not value.startswith(("=", "+", "-", "@"))
                    assert not re.search(r"[\t\r\n]|;jsessionid=|[\w.+-]+@[\w.-]+\.\w+", value, re.I)
                    if value and field.endswith(("_url", "_urls")):
                        for url in value.split(" | "):
                            parts = urlsplit(url)
                            assert parts.scheme in {"http", "https"} and parts.hostname
                            assert not parts.username and not parts.password
                            assert not re.search(r"signature=|token=|credential=", parts.query, re.I)


def test_survey_catalogs_keep_assemblies_separate():
    files = catalog.read(SURVEY / "assembly_files.tsv")
    portals = catalog.read(SURVEY / "portal_records.tsv")
    ids = set()
    for row in files + portals + catalog.read(SURVEY / "coraldb.tsv"):
        assert row["catalog_id"].startswith(row["source"] + ":")
        assert row["catalog_id"] not in ids
        ids.add(row["catalog_id"])
        assert row["organism_name"]
        if row.get("total_length"):
            assert int(row["total_length"]) > 0

    for row in files:
        assert row["metadata_url"] and row["genome_file"]
        assert int(row["genome_bytes"]) > 0
        assert bool(row["genome_md5"]) != bool(row["genome_sha256"])
        digest = row["genome_md5"] or row["genome_sha256"]
        assert re.fullmatch("[0-9a-f]+", digest)
        assert len(digest) == (32 if row["genome_md5"] else 64)
        if row["access"] == "PURGED":
            assert not row["genome_url"]
        else:
            assert row["genome_url"]
        if row["level"]:
            assert row["level_evidence"]

    shrimp = [r for r in files if r["source_doi"] == "10.5281/zenodo.19852443"]
    assert {r["genome_file"] for r in shrimp} == {
        "qbLepArct1.1.hap1.fa.gz", "qbLepArct1.1.hap2.fa.gz",
    }
    for row in shrimp:
        assert row["annotation_file"] == row["genome_file"].replace(".fa.gz", ".gff.gz")


def test_survey_guide_tracks_the_tables():
    guide = (SURVEY / "README.md").read_text(encoding="utf-8")
    for name in ("assembly_files", "portal_records", "coraldb", "deposit_leads", "sources"):
        path = SURVEY / f"{name}.tsv"
        with path.open(encoding="utf-8", newline="") as handle:
            records = list(csv.DictReader(handle, delimiter="\t"))
        assert records
        assert f"]({path.name}) | {len(records):,} |" in guide
        if name == "portal_records":
            for row in records:
                if row["source"] in {"Echinobase", "SIMRbase"}:
                    label = f"{row['organism_name']}, {row['assembly_name']}"
                    assert f"[{label}]({row['landing_url']})" in guide
                if row["source"] == "SIMRbase":
                    assert f"`{row['genome_file']}`" in guide


def test_coraldb_keeps_host_releases_and_matches_annotations():
    records = runpy.run_path(str(SURVEY / "coraldb.py"))["records"]

    def folder(name, *children):
        return {"name": name, "directory": True, "children": list(children)}

    def file(version, name):
        return {"name": name, "path": f"example_{version}/{name}", "size": 123, "source": "coral"}

    v1 = folder("V1", file(1, "a.genomic.fa"), file(1, "a.gff3"), file(1, "a.cds.fa"))
    v2 = folder("V2", file(2, "a_genome_v2_soft.fa"), file(2, "a_v2_pep.fa"))
    genus = folder("Example", folder("Example_species", v1, v2), folder("All_species_UCE"))
    hosts = folder("Coral Genome", folder("Family", genus))
    tree = [folder("Symbiodiniaceae Genome"), hosts]
    first, second = records(tree)
    assert first["catalog_id"] != second["catalog_id"]
    assert first["genome_url"].endswith("example_1%2Fa.genomic.fa")
    assert first["gff_url"].endswith("example_1%2Fa.gff3")
    assert second["genome_file"] == "a_genome_v2_soft.fa"
    assert not second["gff_url"]
