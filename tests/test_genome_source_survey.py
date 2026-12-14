"""Offline checks for the public source survey. Never follow a file link."""

import csv
import runpy
from pathlib import Path
import re
import sys
from urllib.parse import parse_qs, urlsplit

import pytest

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
    for row in files + portals + catalog.read(SURVEY / "coraldb.tsv") + catalog.read(SURVEY / "oceanomics.tsv"):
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
    for name in ("assembly_files", "portal_records", "coraldb", "deposit_leads", "sources",
                 "searches", "oceanomics", "archive_links", "taxon_reports"):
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


def test_site_log_is_reproducible_and_linked():
    module = runpy.run_path(str(SURVEY / "source_guide.py"))
    sites, searches = module["tables"]()
    page = (SURVEY / "SITES.md").read_text(encoding="utf-8")
    assert page == module["render"](sites, searches)
    assert set(re.findall(r'<a name="site-([a-z0-9-]+)">', page)) == set(sites)
    guide = (SURVEY / "SEARCH.md").read_text(encoding="utf-8")
    assert set(re.findall(r"SITES.md#site-([a-z0-9-]+)", guide)) <= sites.keys()
    assert {"web search", "metadata", "object listing"} == {r["method"] for r in searches}
    for path in SURVEY.glob("*.md"):
        for url in re.findall(r"\]\((https?://[^)]+)\)", path.read_text(encoding="utf-8")):
            assert module["domain"](url), url


def test_discovery_outputs_hosts_only():
    module = runpy.run_path(str(SURVEY / "source_guide.py"))
    sites = {"known": {"entry_url": "https://known.example.org", "evidence_url": "",
                       "policy_url": "https://policy.example.org/terms"}}
    payloads = [
        {"data": [{"attributes": {"url": "https://www.new.example.org/item/1",
                                  "relatedIdentifiers": [
                                      {"relatedIdentifierType": "URL",
                                       "relatedIdentifier": "https://policy.example.org/info"},
                                      {"relatedIdentifierType": "DOI", "relatedIdentifier": "10.0000/1"},
                                  ]}}]},
        {"results": [{"locations": [{"landing_page_url": "https://known.example.org"},
                                    {"landing_page_url": None}]}]},
        {"resultList": {"result": [{"abstractText": "See https://new.example.org/release). "
                                                    "and https://doi.org/10.0000/2."}]}},
        {"message": {"items": [{"URL": "https://dx.doi.org/10.0000/3",
                                "resource": {"primary": {"URL": "https://dept.new.example.org/home"}}}]}},
    ]
    assert module["unlisted"](sites, payloads) == [("new.example.org", 2), ("dept.new.example.org", 1)]
    for url in ("file:///record", "https://intranet", "http://192.0.2.1", "http://bad.local",
                "https://host.example.org:9876", "https://host.example.org/?X-Amz-%53ignature=test",
                "https://host.example.org/#access%20token=test", "https://host.example.org/?apiKey=test",
                "https://user" + "@host.example.org"):
        assert not module["domain"](url)
    with pytest.raises(ValueError):
        list(module["metadata_links"]({"error": "bad response"}))


def test_oceanomics_paginated_listing_and_exact_statistics():
    module = runpy.run_path(str(SURVEY / "oceanomics.py"))
    stem = "species/Genus_species/fSample1"
    stem += "/assembly_curated/fSample1.hap1.cur.20250301"
    other = stem.replace("hap1", "hap2")
    pages = [
        ([(stem + ".fasta", 145), (stem + ".gfastats.txt", 130)], "a+b/="),
        ([(stem + ".fasta.gz", 85), (other + ".fasta", 0), (other + ".fasta.gz", 82),
          (other.replace("20250301", "20240101") + ".gfastats.txt", 120)], ""),
    ]
    calls = []

    def listing(url, limit):
        calls.append(parse_qs(urlsplit(url).query))
        items, token = pages[len(calls) - 1]
        children = "".join(f"<Contents><Key>{k}</Key><Size>{v}</Size></Contents>" for k, v in items)
        return (f'<ListBucketResult xmlns="{module["NS"][1:-1]}"><Prefix>species/</Prefix>'
                f'{children}<IsTruncated>{str(bool(token)).lower()}</IsTruncated>'
                f'<NextContinuationToken>{token}</NextContinuationToken></ListBucketResult>').encode()

    sizes = module["inventory"](listing)
    assert calls == [{"list-type": ["2"], "prefix": ["species/"]},
                     {"list-type": ["2"], "prefix": ["species/"], "continuation-token": ["a+b/="]}]
    report = (b"Total scaffold length 110\n# scaffolds 2\nScaffold N50 80\n"
              b"Total contig length 100\nTotal gap length in scaffolds 10\nScaffold N50 80\n")
    stats = module["read_metrics"](report)
    snapshot = {"sizes": sizes, "reports": {stem + ".gfastats.txt": stats}, "reviewed_on": "2026-01-01"}
    a, b = module["records"](snapshot)
    assert a["genome_url"].endswith(stem + ".fasta.gz")
    assert a["alternate_url"].endswith(stem + ".fasta")
    assert a["total_length"] == 110 and a["scaffold_n50"] == 80
    assert b["genome_bytes"] == 82 and not b["alternate_url"]
    assert not b["total_length"] and not b["stats_url"]
    with pytest.raises(ValueError, match="conflicting"):
        module["read_metrics"](report + b"Scaffold N50 50\n")
    stats["Total scaffold length"] += 1
    with pytest.raises(ValueError, match="Inconsistent"):
        list(module["records"](snapshot))
    with pytest.raises(ValueError, match="No nonempty"):
        module["groups"]({stem + ".fasta": 0})


def test_oceanomics_public_report_keeps_conflicts_separate():
    module = runpy.run_path(str(SURVEY / "oceanomics.py"))
    add_links = module["add_project_links"]
    rows = [{"organism_name": "Genus species", "assembly_name": "sample", "total_length": 110},
            {"organism_name": "Genus other", "assembly_name": "sample", "total_length": 100}]
    project = {"accession": "PRJNA1046164"}
    record = {"accession": "GCA_000000001.1", "organism": {"organism_name": "Genus species"},
              "assembly_info": {"bioproject_lineage": [{"bioprojects": [project]}],
                                "assembly_name": "sample", "assembly_level": "Chromosome"},
              "assembly_stats": {"total_sequence_length": "100"}}
    page = {"reports": [record], "total_count": 1}
    add_links(rows, [page])
    assert rows[0]["name_length_conflicts"] == rows[0]["same_name_accessions"] == record["accession"]
    assert not rows[0]["same_length_accessions"]
    assert not rows[1]["archive_details"]
    assert all("level" not in row and "insdc_mentions" not in row for row in rows)
    with pytest.raises(ValueError, match="all pages"):
        add_links(rows, [dict(page, next_page_token="more")])
    project["accession"] = "PRJNA1"
    with pytest.raises(ValueError, match="lineage"):
        add_links(rows, [page])



def test_archive_link_inventory_and_accession_batches():
    module = runpy.run_path(str(SURVEY / "archive_links.py"))
    inputs = catalog.read(SURVEY / "assembly_files.tsv") + catalog.read(SURVEY / "portal_records.tsv")
    requests = list(module["requests_for"](inputs))
    expected = {(row["catalog_id"], acc): (basis, row) for row, acc, basis in requests}
    links = catalog.read(SURVEY / "archive_links.tsv")
    assert len(links) == len(expected)
    assert {(r["catalog_id"], r["accession"]) for r in links} == set(expected)
    for row in links:
        basis, source = expected[row["catalog_id"], row["accession"]]
        assert row["basis"] == basis or (basis == "candidate" and row["basis"] == "same label")
        if row["basis"] == "same label":
            assert row["archive_organism"] == source["organism_name"]
            assert row["archive_assembly"] == source["assembly_name"]
        assert row["entry_url"] == module["BASE"] + row["accession"] + module["OPTIONS"]
        assert row["name_check"] == module["compare"](source["organism_name"], row["archive_organism"])
        assert row["taxid_check"] == module["compare"](source["source_taxid"], row["archive_taxid"])
        assert row["length_check"] == module["compare"](source["total_length"], row["archive_bp"])
        if row["source"] == "LepBase":
            assert row["length_check"] == "same"
    batches = list(module["batches"](requests))
    assert all(0 < len(batch) <= 75 for batch in batches)
    assert [acc for batch in batches for acc in batch] == sorted({acc for _, acc, _ in requests})


def test_archive_join_requires_exact_version_and_complete_batches():
    module = runpy.run_path(str(SURVEY / "archive_links.py"))
    first = "GCA_000000001.1"
    second = "GCA_000000001.2"
    row = {"catalog_id": "source:one", "source": "source", "assembly_name": "v1",
           "organism_name": "Genus species", "source_taxid": "2", "total_length": "135",
           "insdc_mentions": f"{first}, {first} and {second}"}
    requests = list(module["requests_for"]([row]))
    assert [acc for _, acc, _ in requests] == [first, second]
    report = {"accession": second, "assembly_info": {"assembly_status": "current", "assembly_name": "v2"},
              "organism": {"organism_name": "Genus other", "tax_id": 3},
              "assembly_stats": {"total_sequence_length": "135"}}
    page = {"reports": [report], "total_count": 1}
    a, b = module["records"](requests, [page])
    assert a["archive_status"] == "not returned" and not a["archive_bp"]
    assert b["taxid_check"] == b["name_check"] == "different"
    assert b["length_check"] == "same"
    for pages in ([], [page, page], [dict(page, next_page_token="more")], [dict(page, total_count=2)]):
        with pytest.raises(ValueError):
            list(module["records"](requests, pages))


def test_name_queries_and_coverage():
    module = runpy.run_path(str(SURVEY / "taxon_reports.py"))
    queries = list(module["queries"]())
    summaries = catalog.read(SURVEY / "taxon_reports.tsv")
    assert len(queries) == len(summaries)
    for (name, sources, filename, url), row in zip(queries, summaries):
        assert re.fullmatch("[A-Z][a-z]+_[a-z]+[.]json", filename)
        assert name == row["queried_name"] and url == row["entry_url"]
        assert len(sources) == int(row["survey_rows"])
        assert sorted(set(sources)) == row["survey_sources"].split(" | ")
        assert int(row["current_same_name"]) <= int(row["all_versions_returned"])
        if row["response"] == "empty response":
            assert not row["current_same_name_accessions"] and not row["other_current_names"]
        else:
            assert row["response"] == "reports" and int(row["all_versions_returned"]) > 0


def test_name_summary_excludes_previous_versions_and_separates_other_taxa():
    summarize = runpy.run_path(str(SURVEY / "taxon_reports.py"))["summarize"]
    args = ("Genus species", ["host", "mirror"], "https://example.org/")
    record = {"accession": "GCA_000000001.1", "organism": {"organism_name": args[0]},
              "assembly_info": {"assembly_status": "current", "assembly_level": "Scaffold"},
              "assembly_stats": {"total_sequence_length": "100"}}
    other = dict(record, accession="GCA_000000002.1", organism={"organism_name": "Genus other"})
    older = dict(record, accession="GCA_000000003.1", assembly_info={"assembly_status": "previous"})
    page = {"reports": [record, other, older], "total_count": 3}
    result = summarize(*args, page)
    assert result["all_versions_returned"] == 3
    assert result["current_same_name"] == 1
    assert result["current_same_name_accessions"] == "GCA_000000001.1 (Scaffold, 100 bp)"
    assert result["other_current_names"] == "Genus other"
    assert summarize(*args, {})["response"] == "empty response"
    for invalid in ({"error": "failed"}, dict(page, next_page_token="more"),
                    dict(page, total_count=4), dict(page, reports=[record, other, record])):
        with pytest.raises(ValueError):
            summarize(*args, invalid)
