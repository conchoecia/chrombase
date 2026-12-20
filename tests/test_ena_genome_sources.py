"""Offline archive metadata checks. No public requests or sequence fixtures."""

import csv
from datetime import date
import io
from pathlib import Path
import sys

import pytest

ROOT = Path(__file__).resolve().parents[1]
sys.path[:0] = [str(ROOT / "src"), str(ROOT)]

from scripts import refresh_genome_sources as weekly  # noqa: E402
from validation.genome_sources import ena, feeds  # noqa: E402

A, B, C = "GCA_123456781", "GCA_123456782", "GCA_123456783"
KEY, OTHER, MISS = "ABCD01", "JABCDF02", "EFGH01"
DAY = date(2025, 4, 20)


def assembly(stem=A, key=KEY, **kwargs):
    row = dict.fromkeys(ena.ASSEMBLY, "")
    row.update(
        assembly_accession=stem, version="1", assembly_name="Example", assembly_level="scaffold",
        scientific_name="Example animal", tax_id="98", study_accession="PRJNA101",
        sample_accession="SAMN101", wgs_set=key, base_count="500", status="public",
        genome_representation="full", last_updated="2025-04-15",
    )
    return dict(row, **kwargs)


def master(key=KEY, **kwargs):
    row = dict.fromkeys(ena.MASTERS, "")
    row.update({k: v for k, v in assembly("", key).items() if k in row})
    row.update(
        accession=key + ("0000000" if len(key) == 8 else "000000"),
        dataclass="WGS", sequence_version="1", last_updated=DAY.isoformat(),
    )
    return dict(row, **kwargs)


def table(*rows):
    buf = io.StringIO()
    writer = csv.DictWriter(buf, fieldnames=list(rows[0]), delimiter="\t", lineterminator="\n")
    writer.writeheader()
    writer.writerows(rows)
    return buf.getvalue().encode()


class Reader:
    def __init__(self, *pages):
        self.urls = []
        self.pages = iter(pages)

    @property
    def requests(self):
        return len(self.urls)

    def read(self, url, *, limit):
        assert feeds.allowed(url) and limit == ena.MAX_BYTES
        self.urls.append(url)
        return next(self.pages)


def export(index, reference):
    data = {}

    def save(name, fields, rows):
        assert all(len(fields) == len(set(fields)) and set(row) == set(fields) for row in rows)
        assert all(all(row[k] for k in ena.CHECK) for row in rows)
        data[name] = rows

    counts = ena.export(save, index, reference)
    assert all(counts[key] == len(rows) for key, rows in data.items())
    return data


def test_offset_window_exact_keys_and_multiple_release_candidates():
    a = assembly()
    b = assembly(B, OTHER, version="2", last_updated="2025-04-18")
    c = assembly(C, MISS, version="3")
    reader = Reader(
        table(a), table(master(), master(OTHER), master(MISS)), table(a, b),
        table(a), table(b, c),
    )
    response = feeds.collect("ena", reader, None, DAY, {}, {}, 0)
    assert set(response) == {"index"}
    assert reader.urls == [
        ena.URLS["assembly"], ena.URLS["wgs_set"], ena.recent_url(date(2025, 4, 13)),
        ena.exact_url([MISS, KEY]), ena.exact_url([MISS, OTHER]),
    ]
    same = {
        "WGS project accession": KEY, "Organism Taxonomic ID": "98",
        "Assembly BioSample Accession": "SAMN101", "assembly_bioproject": "PRJNA101",
        "Assembly Stats Total Sequence Length": "500", "Assembly Status": "current",
    }
    data = export(response["index"], {
        A + ".1": same, A + ".2": dict(same, **{"Assembly BioSample Accession": "SAMN102"}),
        B + ".1": {"current_accession": B + ".2"},
        C + ".1": {"WGS project accession": "EFGH02"},
    })
    rows = {r["assembly_version"]: r for r in data["ena_assemblies"]}
    assert rows[A + ".1"]["outcome"] == "listed_version"
    assert rows[B + ".2"]["outcome"] == "current_pointer_only"
    assert rows[B + ".2"]["search_method"] == "date_query"
    assert rows[C + ".3"]["outcome"] == "different_version_listed"
    assert rows[C + ".3"]["search_method"] == "exact_wgs_query"
    assert [r["outcome"] for r in data["ena_searches"]] == ["no_version_returned", "version_returned"]
    assert data["ena_searches"][1]["verified_control_versions"] == B + ".2"
    assert data["ena_searches"][1]["returned_versions"] == C + ".3"
    masters = {r["wgs_set"]: r for r in data["ena_wgs"]}
    assert masters[KEY]["outcome"] == "multiple_versions"
    assert masters[OTHER]["linked_versions"] == B + ".2"
    assert masters[MISS]["linked_versions"] == C + ".3"
    links = data["ena_wgs_links"]
    assert len(links) == 5  # Both indexes name A.1. Each check has a source.
    bad, = [r for r in links if r["assembly_version"] == A + ".2"]
    assert bad["sample_check"] == "different" and bad["outcome"] == "metadata_difference"
    assert bad["project_check"] == bad["span_check"] == "same"
    assert bad["assembly_stem"] == "unknown"


def test_same_sample_and_assembly_stem_do_not_supply_missing_wgs_version():
    a = assembly()
    reader = Reader(table(a), table(master(), master(MISS, assembly_accession=A)), table(a), table(a), table(a))
    index = ena.collect(reader, feeds.digest)["index"]
    data = export(index, {A + ".1": {
        "Assembly BioSample Accession": "SAMN101", "WGS project accession": "EFGH02",
    }})
    orphan, = [r for r in data["ena_wgs"] if r["wgs_set"] == MISS]
    assert orphan["outcome"] == "no_version_link"
    assert all(r["wgs_set"] != MISS for r in data["ena_wgs_links"])
    assert len(data["ena_searches"]) == 2
    assert data["ena_assemblies"][0]["span_check"] == "unknown"


def test_assembly_date_precedence_zero_spans_and_taxon_conflict():
    a = assembly(base_count="0")
    b = assembly(B, "", base_count="0")
    c = assembly(C, "", tax_id="100")
    reader = Reader(
        table(a, b, c), table(master()),
        table(assembly(last_updated="2025-04-17"), assembly(B, "", last_updated="2025-04-14"), assembly(C, "")),
    )
    data = export(ena.collect(reader, feeds.digest)["index"], {})
    rows = data["ena_assemblies"]
    assert [r["outcome"] for r in rows] == ["absent_from_listing"] * 3
    assert [r["scope"] for r in rows] == ["full_positive_span", "review_scope", "review_scope"]
    assert [r["base_count"] for r in rows] == ["500", "0", "500"]
    changes = data["ena_updates"]
    assert [r["outcome"] for r in changes] == ["newer_metadata", "older_metadata", "same_date_conflict"]
    assert changes[2]["changed_fields"] == "tax_id"
    assert changes[2]["baseline_taxon"] == "100" and changes[2]["window_taxon"] == "98"
    assert changes[2]["baseline_sha256"] != changes[2]["window_sha256"]


@pytest.mark.parametrize("bad", [
    assembly(version="0"), assembly(status="suppressed"), assembly(tax_id="9606"),
    assembly(scientific_name="Homo example"), assembly(wgs_set="ABC01"),
    assembly(accession=B), assembly(base_count="-5"), assembly(last_updated="2025-02-30"),
    master(accession="ABCD01000001"), master(dataclass="TSA"), master(assembly_accession=A + ".1"),
])
def test_rejects_bad_or_out_of_scope_records(bad):
    with pytest.raises(ValueError):
        ena.parse(table(bad), "wgs_set" if "dataclass" in bad else "assembly")


def test_header_cap_truncation_duplicates_and_bounds():
    row = assembly(accession=A)
    assert list(ena.parse(table(row), "assembly")) == [A + ".1"]
    for raw in [table(row)[:-1], table(row, row), b"", b"bad\theader\n", table(row) + b"one\ttwo\n"]:
        with pytest.raises(ValueError):
            ena.parse(raw, "assembly")
    with pytest.raises(ValueError, match="capped"):
        ena.parse(table(row), "assembly", limit=1)
    for batch in [[], ["ABCDE00"], [KEY] * (ena.BATCH + 1)]:
        with pytest.raises(ValueError):
            ena.exact_url(batch)


def test_weekly_failure_keeps_last_success_and_direct_evidence():
    anchor = assembly()
    prior = {"stored": {"revision": "old"}}
    stash = {"indexes": {"ena": prior}, "feeds": {"ena": {"last_success": "2025-04-13"}}}
    for response in (
        (table(anchor), table(master()), table(assembly(B))),
        (table(anchor), table(master(MISS)), table(anchor)),
        (table(anchor), table(master(), master(MISS)), table(anchor), table(assembly(C, MISS))),
        (table(anchor), table(master(), master(MISS)), table(anchor), table(assembly(version="2"))),
        (table(anchor), table(master(), master(MISS)), table(anchor), table(anchor, assembly(C, OTHER))),
    ):
        weekly.feed_update("ena", Reader(*response), DAY, {}, stash, {}, 0)
        assert stash["indexes"]["ena"] is prior
        assert stash["feeds"]["ena"]["last_success"] == "2025-04-13"
        assert stash["feeds"]["ena"]["error"]
    weekly.feed_update("ena", Reader(table(anchor), table(master()), table(anchor)), DAY, {}, stash, {}, 0)
    assert len(stash["indexes"]["ena"]) == 2
    assert stash["feeds"]["ena"]["last_success"] == DAY.isoformat()
    assert not stash["feeds"]["ena"]["error"]


def test_only_fixed_ena_metadata_requests():
    for url in [*ena.URLS.values(), ena.exact_url([KEY, OTHER]), ena.recent_url(DAY)]:
        assert feeds.allowed(url)
        for bad in (
            url.replace("33208", "9606"), url + "&limit=0", url + "#x",
            url.replace("www.ebi.ac.uk", "www.example.org"), url.replace("format=tsv", "format=fasta"),
            url.replace("result=assembly", "result=sequence").replace("result=wgs_set", "result=sequence"),
        ):
            assert not feeds.allowed(bad)
    assert not feeds.allowed(ena.recent_url(DAY).replace("2025-04-20", "2025-02-31"))
    assert not feeds.allowed("https://www.ebi.ac.uk/ena/browser/api/fasta/" + A + ".1")


def small_release(**kwargs):
    return assembly(**dict({"assembly_level": "complete genome", "base_count": "18123"}, **kwargs))


def xml(versions, ids=("AA123456.1",), role="Mitochondrion", bp=18123, count=1, tax="98", extra=""):
    items = "".join(f'<CHROMOSOME accession="{k}"><TYPE>{role}</TYPE></CHROMOSOME>' for k in ids)
    stats = "".join(
        f"<ASSEMBLY_ATTRIBUTE><TAG>{k}</TAG><VALUE>{v}</VALUE></ASSEMBLY_ATTRIBUTE>"
        for k, v in (("total-length", bp), ("scaffold-count", count))
    )
    records = "".join(
        f'<ASSEMBLY accession="{v}"><TAXON><TAXON_ID>{tax}</TAXON_ID></TAXON>'
        f"<CHROMOSOMES>{items}</CHROMOSOMES><ASSEMBLY_ATTRIBUTES>{stats}</ASSEMBLY_ATTRIBUTES>"
        f"{extra}</ASSEMBLY>" for v in versions
    )
    return f"<ASSEMBLY_SET>{records}</ASSEMBLY_SET>".encode()


def molecule(**kwargs):
    row = dict(
        accession="AA123456", sequence_version="1", base_count="18123", organelle="mitochondrion",
        assembly_accession=A, sequence_md5="a" * 32, tax_id="98",
    )
    return dict(row, **kwargs)


class ComponentReader(Reader):
    def read(self, url, *, limit):
        from validation.genome_sources import ena_components as components

        assert feeds.allowed(url)
        self.urls.append(url)
        if url.startswith(components.XML):
            assert limit == components.XML_LIMIT
        elif url.startswith(ena.PORTAL + "?result=sequence&"):
            assert limit == components.TSV_LIMIT
        else:
            assert limit == ena.MAX_BYTES
        return next(self.pages)


def test_multipart_mitochondrial_release_and_missing_pointer():
    from validation.genome_sources import ena_components as components

    row = small_release(wgs_set="")
    main = table(assembly(B), row)
    reader = ComponentReader(
        main, table(master()), main,
        xml([A + ".1"], ids=["AA123456.1", "BB123456.2"], count=2),
        table(molecule(base_count="8000"), molecule(
            accession="BB123456", sequence_version="2", base_count="10123", assembly_accession="",
        )),
    )
    result = ena.collect(reader, feeds.digest)
    assert reader.urls[-2:] == [components.xml_url([A + ".1"]), components.metadata_url(["AA123456", "BB123456"])]
    data = export(result["index"], {})
    assert data["ena_assemblies"][0]["scope"] == "mitochondrial_only"
    checks = data["ena_components"]
    assert [r["link_check"] for r in checks] == ["consistent", "missing_assembly_pointer"]
    assert all(r["total_component_bp"] == 18123 and r["inventory_check"] == "complete" for r in checks)
    assert all(r["outcome"] == "mitochondrial_only" for r in checks)
    assert checks[1]["observed_component"] == "BB123456.2"


@pytest.mark.parametrize("xml_changes,record_changes,expected", [
    ({"bp": 18122}, {}, "incomplete_inventory"),
    ({"count": 2}, {}, "incomplete_inventory"),
    ({"tax": "987"}, {}, "incomplete_inventory"),
    ({"extra": "<WGS_SET/>"}, {}, "incomplete_inventory"),
    ({"role": "Chromosome"}, {}, "check_small_assembly"),
    ({}, {"sequence_version": "2"}, "incomplete_inventory"),
    ({}, {"base_count": "18122"}, "incomplete_inventory"),
    ({}, {"organelle": ""}, "check_small_assembly"),
])
def test_size_or_one_matching_annotation_is_insufficient(xml_changes, record_changes, expected):
    from validation.genome_sources import ena_components as components

    reader = ComponentReader(xml([A + ".1"], **xml_changes), table(molecule(**record_changes)))
    checks = components.collect(reader, {A + ".1": small_release(wgs_set="")})
    assert checks[A + ".1"][0]["outcome"] == expected


def test_small_release_scope_preserves_classification_and_flags():
    from validation.genome_sources import ena_components as components

    version = A + ".1"
    first = small_release(wgs_set="", assembly_name="Example mitochondrial genome")
    client = ComponentReader(xml([version], role="Chromosome"), table(molecule(organelle="")))
    check = components.collect(client, {version: first})[version][0]
    assert check["outcome"] == "mitochondrial_label_only"
    client = ComponentReader(xml([version]), table(molecule(tax_id="711")))
    check = components.collect(client, {version: first})[version][0]
    assert check["link_check"] == "different_taxon"
    assert "discrepancy" in check["result"]
    assert not components.collect(ComponentReader(), {
        version: small_release(base_count="1000001"), B + ".1": small_release(genome_representation="partial"),
    })


def test_component_requests_and_parsers_are_bounded():
    from validation.genome_sources import ena_components as components

    version = A + ".1"
    for data in [
        b"<!DOCTYPE records><ASSEMBLY_SET/>", b"<broken>", xml([B + ".1"]),
        xml([version, version]), xml([version], ids=["AA123456.1", "AA123456.1"]),
        xml([version], ids=["AA123456"]), xml([version], count="unknown"),
    ]:
        with pytest.raises(ValueError):
            components.parse_xml(data, [version])
    for data in [
        table(molecule(), molecule()), table(molecule(sequence_md5="invalid")),
        table(molecule(accession="BB123456")), table(molecule(tax_id="9606")),
        b"unexpected\tfields\n", table(molecule())[:-1],
    ]:
        with pytest.raises(ValueError):
            components.parse_metadata(data, ["AA123456"])
    metadata = components.metadata_url(["AA123456"])
    for url in [
        components.XML + "AA123456", components.XML + version + "?download=true",
        components.XML + ",".join([version] * (components.XML_BATCH + 1)),
        components.XML.replace("/xml/", "/fasta/") + version, metadata + "&limit=0",
        metadata.replace("sequence_md5", "sequence"), metadata.replace("33208", "9606"),
    ]:
        assert not feeds.allowed(url)
    with pytest.raises(ValueError):
        components.metadata_url(["AA123456"] * (components.COMPONENT_BATCH + 1))
