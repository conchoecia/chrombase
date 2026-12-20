"""Exercise the weekly reader, checkpoint, evidence ledger and review handoff without a network."""

from datetime import datetime, timedelta, timezone
from pathlib import Path
import sys
from urllib.parse import parse_qs, urlsplit

import pytest

ROOT = Path(__file__).resolve().parents[1]
sys.path[:0] = [str(ROOT / "src"), str(ROOT)]

from external_genomes import catalog, taxonomy  # noqa: E402
from scripts import refresh_genome_sources as weekly  # noqa: E402
from validation.genome_sources import feeds, source_guide, triage  # noqa: E402

ACC = "GCA_123456789.1"
PAIR = "GCF_123456789.1"
OLD = "GCA_123456788.1"
DAY = datetime(2025, 12, 29, 10, tzinfo=timezone.utc)


class Reader:
    def __init__(self, *pages):
        self.pages = iter(pages)
        self.calls = []
        self.requests = 0

    def get_json(self, url, **kw):
        self.requests += 1
        self.calls.append((url, kw))
        value = next(self.pages)
        if isinstance(value, Exception):
            raise value
        return value

    get = get_json
    read = get_json


def report(acc=ACC, status="current", pair=""):
    return dict(
        accession=acc,
        paired_accession=pair,
        assembly_info=dict(
            assembly_level="Chromosome",
            assembly_status=status,
            bioproject_accession="PRJNA1234",
            biosample={"accession": "SAMN123", "bioprojects": [{"accession": "PRJNA1234"}]},
        ),
        organism={"organism_name": "Example animal", "tax_id": 42},
        assembly_stats={"total_sequence_length": "30000000"},
    )


def listing():
    return feeds.listing(
        map(feeds.report, [report(pair=PAIR), report(PAIR, pair=ACC), report(OLD, "previous")])
    )


def test_metadata_routes_never_follow_sequence_links(monkeypatch):
    client = feeds.PublicMetadata()
    monkeypatch.setattr(client.opener, "open", lambda *_a, **_k: pytest.fail("network escape"))
    for url in [
        "http://v2.insect-genome.com/api/organisms/",
        "https://localhost/",
        "https://api.figshare.com/v2/file/1",
        feeds.NCBI + ".fna.gz",
        feeds.dnazoo.BUCKET + "x/a.fasta.gz",
        feeds.oceanomics.ROOT + "species/x/assembly.fa",
        feeds.ECHINOBASE + "A1.0/test.fa.gz",
        "https://api.datacite.org.example.org/dois",
        feeds.DATACITE.replace("://", "://example@"),
    ]:
        with pytest.raises(ValueError):
            client.read(url)
    assert feeds.NoRedirect().redirect_request(None) is None
    assert all(
        feeds.allowed(url)
        for url in [
            feeds.JGI,
            feeds.LEPBASE,
            feeds.INSECTBASE,
            feeds.GIGADB,
            *feeds.WATCH.values(),
            feeds.ECHINOBASE + "A1.0/",
        ]
    )


def test_ncbi_total_tokens_status_and_reciprocal_pairs():
    first = dict(total_count=3, reports=[report(pair=PAIR)], next_page_token="a+/=")
    last = dict(reports=[report(PAIR, pair=ACC), report(OLD, "suppressed")])
    client = Reader(first, last)
    reference = feeds.ncbi(client)
    assert parse_qs(urlsplit(client.calls[1][0]).query)["page_token"] == ["a+/="]
    active, groups = triage.current_groups(reference)
    assert sorted(active) == [ACC, PAIR]
    assert len(set(groups.values())) == 1 and reference[OLD]["Assembly Status"] == "suppressed"
    reference[ACC][feeds.PAIR] = ""
    assert len(set(triage.current_groups(reference)[1].values())) == 2
    for broken in (dict(first, next_page_token=""), dict(first, total_count=4), first, dict(reports=[])):
        with pytest.raises(ValueError):
            feeds.ncbi(Reader(first, broken))
    with pytest.raises(ValueError):
        feeds.ncbi(Reader(dict(total_count=2, reports=[report(), report()])))


def test_datacite_bounds_cursor_and_never_follows_a_lead():
    def page(n):
        return {
            "meta": {"total": 2},
            "links": {"next": feeds.DATACITE + "?page%5Bcursor%5D=a%2Bb"},
            "data": [
                {
                    "id": f"10.1234/ABC{n}",
                    "attributes": {
                        "titles": [{"title": "Genome assembly"}],
                        "url": "https://unknown.example.org/archive.fasta",
                        "updated": "2026-01-01",
                    },
                }
            ],
        }

    client = Reader(page(1), page(2))
    records = feeds.datacite(client, "2025-12-31", "2026-01-02")
    assert len(records) == 2 and records[1]["host"] == "unknown.example.org"
    assert all(x[0].startswith(feeds.DATACITE + "?") for x in client.calls)
    query = parse_qs(urlsplit(client.calls[1][0]).query)
    assert query["page[cursor]"] == ["a+b"]
    assert "updated:[2025-12-31 TO 2026-01-02]" in query["query"][0]
    for bad in [
        dict(page(1), links={}),
        dict(page(1), links={"next": "https://untrusted.example.org"}),
        dict(page(1), links={"next": feeds.DATACITE + "?page[cursor]=1"}),
    ]:
        with pytest.raises(ValueError):
            feeds.datacite(Reader(bad), "2025-12-31", "2026-01-02")


def test_figshare_retains_alternate_files_and_versions(monkeypatch):
    hit = dict(
        id=100, title="Chromosome-level genome assembly of Example animal", modified_date="2026-01-03"
    )
    article = dict(
        hit,
        version=3,
        files=[
            dict(
                id=i,
                name=f"genome.hap{i}.fa.gz",
                size=42_000_000,
                download_url=f"https://example.org/{i}.fa.gz",
            )
            for i in (1, 2)
        ],
    )
    monkeypatch.setattr(feeds.figshare, "QUERIES", ["a", "b"])
    client = Reader([hit], [hit], article)
    rows = list(feeds.figshare_window(client, "2026-01-01"))
    assert {r["catalog_id"] for r in rows} == {"FIGSHARE:100.3", "FIGSHARE:100.3/2"}
    assert {r["genome_url"] for r in rows} == {f["download_url"] for f in article["files"]}
    assert client.calls[0][1]["body"]["modified_since"] == "2026-01-01"
    assert len(client.calls) == 3
    with pytest.raises(ValueError):
        list(feeds.figshare_window(Reader([hit, hit]), "2026-01-01"))


def test_jgi_analysis_and_project_one_release():
    portal = dict(
        portal_detail_id=123,
        name="Example animal",
        data_utilization_status="Unrestricted",
        product_search_category="Draft Assembly",
    )
    groups = [
        dict(portal, agg="IMG_PMO", files=[{"metadata": {"ncbi_taxon_id": 42}}]),
        dict(
            portal,
            agg="IMG_AP",
            files=[
                {"file_name": "123.genes.fna"},
                {"file_name": "123.fna", "file_status": "PURGED", "file_size": 42},
            ],
        ),
    ]
    (result,) = feeds.jgi(dict(organisms=groups, total=2, next_page=False))
    assert (result["genome_file"], result["access"]) == ("123.fna", "PURGED")
    assert not result.get("genome_url") and not result.get("level")
    with pytest.raises(ValueError):
        list(feeds.jgi(dict(organisms=groups, total=3, next_page=True)))


def test_full_index_vs_rounded_measurement_and_incomplete_index():
    item = dict(
        id=1,
        InsectBaseID="IBG_11111",
        TaxonomyID="42",
        OrganismName="Example animal",
        GenomeSize="30.3",
        GenomeLevel="Chromosome",
        NCBIassembly="None",
        DataSource="Lab",
    )
    (record,) = feeds.insectbase([item])
    assert (
        record["reported_mb"] == "30.3"
        and not record.get("total_length")
        and not record["insdc_mentions"]
    )
    with pytest.raises(ValueError):
        list(feeds.lepbase(dict(status=dict(success=True, hits=1), results=[])))


def test_watch_fingerprints_directories_without_opening_files():
    client = Reader(
        '<a href="Abc1.0/">x</a><a href="user-submitted/">other</a>',
        '<a href="genome.fa.gz">file</a><a href="https://outside.example/1">other</a>',
    )
    index = feeds.watch(client, "echinobase")
    assert index and [url for url, _ in client.calls] == [feeds.ECHINOBASE, feeds.ECHINOBASE + "Abc1.0/"]
    with pytest.raises(ValueError):
        feeds.watch(Reader('<title>Client Challenge</title><a href="/help">help</a>'), "bipaa")


@pytest.fixture
def taxdump(tmp_path):
    nodes = [
        (1, 1, "no rank"),
        (33208, 1, "kingdom"),
        (42, 33208, "species"),
        (43, 33208, "species"),
        (9606, 33208, "species"),
    ]
    names = ["root", "Metazoa", "Example animal", "Example second", "Homo sapiens"]
    (tmp_path / "nodes.dmp").write_text("".join(f"{i}\t|\t{p}\t|\t{r}\t|\t\n" for i, p, r in nodes))
    (tmp_path / "names.dmp").write_text(
        "".join(f"{i}\t|\t{n}\t|\t\t|\tscientific name\t|\n" for (i, _, _), n in zip(nodes, names))
    )
    return tmp_path


def external(key="1", name="Example animal", **extra):
    return dict(
        catalog_id="Dryad:" + key,
        source="Dryad",
        organism_name=name,
        level="Chromosome",
        landing_url="https://example.org/" + key,
        **extra,
    )


def test_same_species_and_only_shared_project_require_review(taxdump):
    sites, _ = source_guide.tables()
    entries = [
        external(),
        external("2", bioproject="PRJNA1234"),
        external("3", total_length="30000000"),
        external("4", "Example second"),
        external("5", insdc_mentions=OLD),
        external("6", insdc_mentions=ACC, origin="INSDC"),
        external("7", "Example second", derived_from=ACC),
        external("8", "Example second", total_length="30000000"),
        external("9", "Homo sapiens"),
        external("10", "Example second"),
        external("11", "Example second", total_length="42"),
    ]
    inventory = {}
    weekly.apply_rows(inventory, entries, sites, "file/demo", DAY.date())
    review = dict(group="g", catalog_ids="Dryad:10", hold="Historical evidence")
    screen = triage.screen(
        inventory, listing(), taxonomy.Taxonomy(taxdump), sites, {}, {}, {}, {"g": review}
    )
    assert screen["Dryad:1"]["reason"] == "no_comparison"
    assert screen["Dryad:1"]["ncbi_groups"] == "1"
    assert screen["Dryad:2"]["queue"] == screen["Dryad:3"]["queue"] == "unresolved"
    assert screen["Dryad:4"]["queue"] == "candidate"
    assert screen["Dryad:5"]["reason"] == "accession_not_current"
    assert screen["Dryad:6"]["queue"] == "archive_link"
    assert screen["Dryad:7"]["reason"] == "different_taxon"
    assert screen["Dryad:8"]["reason"] == "span_other_taxon"
    assert screen["Dryad:9"]["queue"] == screen["Dryad:11"]["queue"] == "excluded"
    assert screen["Dryad:10"]["reason"] == "prior_review_hold"


def config(tmp_path, taxdump, monkeypatch, *flags):
    monkeypatch.setattr(weekly, "SEEDS", ())
    return weekly.parser().parse_args(["--state", str(tmp_path), "--taxdump", str(taxdump), *flags])


def saved(path, key="catalog_id"):
    return weekly.unique(weekly.table(path), key)


def test_weekly_checkpoint_partial_recovery_and_atomic_failure(tmp_path, taxdump, monkeypatch):
    args = config(tmp_path, taxdump, monkeypatch, "--live", "--feed", "jgi", "--feed", "datacite")
    seen = []
    errors = set()

    def collect(name, client, since, today, previous, known, budget):
        seen.append((name, str(since)))
        if name in errors:
            raise TimeoutError()
        if name == "ncbi":
            return {"ncbi": listing()}
        if name == "jgi":
            return {"rows": [dict(external(), catalog_id="JGI:1", source="JGI")]}
        return {
            "leads": [
                dict(
                    lead_id="doi:10.1234/abc",
                    source="DataCite",
                    source_doi="10.1234/abc",
                    title="Assembly",
                    host="deposit.example.org",
                    landing_url="https://doi.org/10.1234/abc",
                    updated="2025-12-19",
                )
            ]
        }

    monkeypatch.setattr(feeds, "collect", collect)
    assert weekly.refresh(args, DAY) == 0
    current = tmp_path / "current"
    baseline = current.resolve()
    assert len(saved(current / "sites.tsv", "site_id")) == len(source_guide.tables()[0])
    assert list(weekly.table(current / "new_hosts.tsv"))[0]["host"] == "deposit.example.org"
    seen.clear()
    assert weekly.refresh(args, DAY + timedelta(days=6)) == 0
    assert current.resolve() == baseline and not seen
    errors.update({"jgi", "datacite"})
    assert weekly.refresh(args, DAY + timedelta(days=7)) == 2
    assert current.resolve() != baseline
    receipts = weekly.previous_run(tmp_path)["feeds"]
    assert receipts["jgi"]["last_success"] == "2025-12-29"
    assert receipts["ncbi"]["last_success"] == "2026-01-05"
    assert saved(current / "screen.tsv")["JGI:1"]["refresh_hold"] == "stale"
    assert saved(current / "inventory.tsv")["JGI:1"]["last_seen"] == "2025-12-29"
    assert not list(weekly.table(current / "changes.tsv"))
    errors.clear()
    seen.clear()
    assert weekly.refresh(args, DAY + timedelta(days=8)) == 0
    assert sorted(seen) == [("datacite", "2025-12-28"), ("jgi", "2025-12-28")]
    assert not list(weekly.table(current / "lead_changes.tsv"))
    args.force = True
    seen.clear()
    assert weekly.refresh(args, DAY + timedelta(days=9)) == 0
    assert sorted(s for s, since in seen) == ["datacite", "jgi"]
    args.force = False
    good = current.resolve()
    errors.add("ncbi")
    with pytest.raises(ValueError, match="Reference refresh failed"):
        weekly.refresh(args, DAY + timedelta(days=14))
    assert current.resolve() == good
    (current / "inventory.tsv").write_text("incomplete")
    with pytest.raises(ValueError, match="modified"):
        weekly.previous_run(tmp_path)


def test_offline_catalog_changes_decisions_return_and_missing(tmp_path, taxdump, monkeypatch):
    ref, sample, reviews = (tmp_path / f"{p}.tsv" for p in ["reference", "catalog", "reviews"])
    weekly.write(ref, feeds.REPORT_FIELDS, listing().values())
    catalog.write([external(), external("2", "Example second")], sample)
    args = config(
        tmp_path, taxdump, monkeypatch, "--ncbi-listing", str(ref), "--catalog", "local=" + str(sample)
    )
    monkeypatch.setattr(feeds, "collect", lambda *a: pytest.fail("offline mode used the network"))
    assert weekly.refresh(args, DAY) == 0
    current = tmp_path / "current"
    first = saved(current / "screen.tsv")
    assert set(saved(current / "candidates.tsv")) == {"Dryad:2"}
    weekly.write(
        reviews,
        triage.DECISIONS,
        [
            dict(
                catalog_id="Dryad:1",
                decision="covered",
                accession=ACC,
                review_key=first["Dryad:1"]["review_key"],
                evidence_url="https://example.org/record",
            )
        ],
    )
    args.decisions = reviews
    assert weekly.refresh(args, DAY + timedelta(minutes=1)) == 0
    assert saved(current / "screen.tsv")["Dryad:1"]["queue"] == "reviewed"
    catalog.write([external(license="Changed terms")], sample)
    assert weekly.refresh(args, DAY + timedelta(minutes=2)) == 0
    second = saved(current / "screen.tsv")
    assert second["Dryad:1"]["disposition"] == "stale"
    assert second["Dryad:2"]["queue"] == "missing"
    assert not saved(current / "candidates.tsv")
    catalog.write([external(license="Changed terms"), external("2", "Example second")], sample)
    assert weekly.refresh(args, DAY + timedelta(minutes=3)) == 0
    assert "returned" in saved(current / "changes.tsv")["Dryad:2"]["change"]
    version = current.resolve()
    catalog.write([external(), external()], sample)
    with pytest.raises(ValueError, match="Duplicate"):
        weekly.refresh(args, DAY + timedelta(minutes=4))
    assert current.resolve() == version


def test_directory_budget_and_changed_metadata(monkeypatch):
    key, second = "GWH:GWHABCD00000001", "GWH:GWHABCD00000002"
    index = {k: dict(revision="v1", folder=f"animal_{k[4:]}/") for k in (key, second)}
    monkeypatch.setattr(feeds, "gwh_index", lambda _: {k: dict(v) for k, v in index.items()})
    called = []

    def detail(client, folder, acc):
        called.append(acc)
        return {"catalog_id": "GWH:" + acc, "notes": ""}

    monkeypatch.setattr(feeds.gwh, "record", detail)
    rows, old = feeds.directory(None, "gwh", {}, {key}, 0)
    assert not rows and old[second]["detail"] == "pending" and old[key]["detail"] == "imported"
    rows, old = feeds.directory(None, "gwh", old, {key}, 1)
    assert called == [second[4:]] and old[second]["detail"] == "checked"
    index[key]["revision"] = "v2"
    feeds.directory(None, "gwh", old, {key, second}, 1)
    assert called == [second[4:], key[4:]]


def test_zoo_listing_rejects_repeated_token_and_keeps_folder_changes():
    def page(name, token):
        return (
            f'<ListBucketResult xmlns="{feeds.oceanomics.NS[1:-1]}"><Prefix/>'
            f"<Contents><Key>Animal/{name}</Key><Size>32</Size><ETag>abcd</ETag></Contents>"
            f"<IsTruncated>{'true' if token else 'false'}</IsTruncated>"
            f"<NextContinuationToken>{token}</NextContinuationToken></ListBucketResult>"
        ).encode()

    first, last = page("README.json", "cursor"), page("sample_HiC.fasta.gz", "")
    result = feeds.zoo_index(Reader(first, last))
    assert result["DNAZOO:Animal"]["folder"] == "Animal/"
    with pytest.raises(ValueError):
        feeds.zoo_index(Reader(first, page("abc", "cursor")))
    with pytest.raises(ValueError):
        feeds.zoo_index(Reader(first, first))


def test_group_membership_and_conflict_survive_changed_evidence():
    base = dict(group="one", species_id="42", catalog_ids="A;B", hold="Check sample")
    a = dict(
        queue="unresolved",
        catalog_id="A",
        species_id="42",
        missing_since="",
        reason="same_species",
        comparison_accessions=ACC,
        review_key="a",
    )
    b = dict(a, catalog_id="B")

    def status(members):
        return list(triage.watch({"one": base}, members, listing()))[0]

    assert status({"A": a, "B": b})["status"] == "conflict"
    assert status({"A": a})["missing_ids"] == "B"
    a["queue"] = "reviewed"
    assert status({"A": a, "B": b})["status"] == "conflict"
    b["queue"] = "reviewed"
    assert status({"A": a, "B": b})["status"] == "reviewed"


def test_files_do_not_follow_arbitrary_links_or_transfer_data():
    # API responses name objects. The reader should never follow content links from an API response.
    from validation.genome_sources import deposits

    doi = "10.5281/zenodo.12"
    zenodo = dict(
        id=12,
        metadata={"access_right": "open"},
        files=[
            dict(
                key="assembly.fa.gz",
                size=50_000_000,
                checksum="md5:abc",
                links={"self": "https://example.org/db"},
            ),
            dict(key="rna.fa.gz", size=40_000_000),
            dict(key="data.zip", size=51_000_000),
        ],
    )
    leads = {"example": {"source_doi": doi}, "bad": {"source_doi": doi + "?file=1"}}
    reader = Reader(zenodo)
    data = deposits.records(reader, "zenodo", leads, {}, 1, DAY.date(), feeds.digest)
    assert len(reader.calls) == 1 and reader.calls[0][0] == "https://zenodo.org/api/records/12"
    assert data[doi]["genome_files"] == data[doi]["archive_files"] == 1
    assert not feeds.allowed(reader.calls[0][0] + "/files/example.fa/content")
    assert len(deposits.tables({"zenodo": data})[1]) == 2
    assert not deposits.endpoint("zenodo", doi + "/files")
    assert not deposits.endpoint("borealis", "10.5683/../../examples")


def test_dataverse_and_dryad_only_read_metadata_pages():
    from validation.genome_sources import deposits

    doi = "10.5683/sp3/example"
    record = {
        "status": "OK",
        "data": {
            "persistentUrl": "https://doi.org/" + doi.upper(),
            "latestVersion": {
                "versionNumber": 1,
                "versionMinorNumber": 2,
                "versionState": "RELEASED",
                "files": [
                    {"restricted": True, "dataFile": {"filename": "test.fna", "filesize": 33_000_000}}
                ],
            },
        },
    }
    version, _, files = deposits.manifest(Reader(record), "borealis", doi)
    assert files[0]["access"] == "restricted" and version == "1.2"
    doi = "10.5061/dryad.ab12"
    record = {"identifier": "doi:" + doi, "_links": {"stash:version": {"href": "/api/v2/versions/123"}}}

    def page(name):
        return {
            "total": 2,
            "count": 1,
            "_embedded": {"stash:files": [{"path": name, "size": 54_000_000}]},
        }

    reader = Reader(record, page("a.fna"), page("b.fna"))
    assert len(deposits.manifest(reader, "dryad", doi)[2]) == 2
    assert all(feeds.allowed(url) and "/download" not in url for url, _ in reader.calls)
    with pytest.raises(ValueError):
        deposits.manifest(Reader(record, page("a.fna"), page("a.fna")), "dryad", doi)
    record["_links"]["stash:version"]["href"] = "https://example.org/data.zip"
    with pytest.raises(ValueError):
        deposits.manifest(Reader(record), "dryad", doi)


def test_missing_figshare_article_is_a_retry_not_an_empty_search(monkeypatch):
    hit = dict(id=3, title="Genome assembly", modified_date="2026-01-01")
    monkeypatch.setattr(feeds.figshare, "QUERIES", ["q"])
    waiting = {}
    assert not list(feeds.figshare_window(Reader([hit], None), "2026-01-01", {}, waiting))
    assert waiting["3"]["detail"] == "pending"
    retried = Reader([], dict(hit, files=[]))
    assert not list(feeds.figshare_window(retried, "2026-01-08", waiting, {}))
    assert retried.calls[-1][0] == "https://api.figshare.com/v2/articles/3"


def test_paper_lead_is_separate_from_an_assembly():
    item = dict(source="MED", id="123", title="Example genome assembly", doi="10.1234/paper")
    reader = Reader({"hitCount": 1, "resultList": {"result": [item]}})
    (paper,) = feeds.literature(reader, "2025-12-01", "2025-12-10")
    assert paper["lead_id"] == "epmc:MED/123" and "catalog_id" not in paper
    assert "FIRST_IDATE" in reader.calls[0][0]


def test_manual_reviews_expire_and_closed_sites_are_retained():
    sites, _ = source_guide.tables()
    checked = {"simr": {"site_id": "simr", "checked_on": "2025-12-29", "result": "gated"}}

    def log(day):
        return weekly.unique(
            weekly.site_log(sites, {}, {}, DAY.date() + timedelta(days=day), checked), "site_id"
        )

    assert log(1)["simr"]["status"] == "manual_gated"
    assert log(7)["simr"]["status"] == "manual"
    assert any(row["status"] == "retired" for row in log(7).values())


def test_changed_reference_is_flagged_if_the_source_was_unchanged(tmp_path, taxdump, monkeypatch):
    source, ref, watch = [tmp_path / f"{n}.tsv" for n in ("source", "ncbi", "watch")]
    catalog.write([external("a")], source)
    weekly.write(ref, feeds.REPORT_FIELDS, listing().values())
    weekly.write(watch, triage.WATCHLIST, [dict(group="g", catalog_ids="Dryad:a", species_id="42")])
    args = config(
        tmp_path,
        taxdump,
        monkeypatch,
        "--ncbi-listing",
        str(ref),
        "--catalog",
        "s=" + str(source),
        "--watchlist",
        str(watch),
    )
    weekly.refresh(args, DAY)
    first = listing()
    first[ACC]["Assembly Status"] = "previous"
    weekly.write(ref, feeds.REPORT_FIELDS, first.values())
    weekly.refresh(args, DAY + timedelta(days=1))
    folder = args.state / "current"
    assert saved(folder / "ncbi_changes.tsv", "accession")[ACC]["old_status"] == "current"
    assert saved(folder / "changes.tsv")["Dryad:a"]["change"] == "evidence"
    assert saved(folder / "watch_changes.tsv", "group")["g"]["previous_status"] == "open"
    weekly.refresh(args, DAY + timedelta(days=8))
    assert not list(weekly.table(folder / "watch_changes.tsv"))
    assert not list(weekly.table(folder / "ncbi_changes.tsv"))


def test_all_methods_have_registered_sites_and_only_public_routes():
    from validation.genome_sources import deposits

    sites, _ = source_guide.tables()
    assert set(feeds.MODES) <= set(sites)
    for row in weekly.table(weekly.SURVEY / "assembly_files.tsv"):
        site = triage.ALIASES.get(row["source"], row["source"].lower())
        if site in deposits.SITES:
            assert feeds.allowed(deposits.endpoint(site, row["source_doi"].lower()))
    assert not feeds.allowed("https://api.figshare.com/v2/articles/42/files/654/download")


def test_assembly_project_and_biosample_project_do_not_alias():
    obj = report()
    obj["assembly_info"]["bioproject_accession"] = "PRJNA5678"
    record = feeds.report(obj)
    assert record[feeds.PROJECT] == "PRJNA1234" and record["assembly_bioproject"] == "PRJNA5678"
    obj["assembly_info"]["biosample"].pop("bioprojects")
    assert not feeds.report(obj)[feeds.PROJECT]
    obj["current_accession"] = OLD
    with pytest.raises(ValueError):
        feeds.listing([feeds.report(obj)])


def test_s3_folder_inventory_does_not_open_objects():
    page = (
        f'<ListBucketResult xmlns="{feeds.oceanomics.NS[1:-1]}"><Prefix/>'
        "<CommonPrefixes><Prefix>Example_animal/</Prefix></CommonPrefixes>"
        "<IsTruncated>false</IsTruncated></ListBucketResult>"
    ).encode()
    client = Reader(page)
    rows = feeds.bucket_index(client, "tsi")
    assert list(rows) == ["Example_animal/"] and len(client.calls) == 1
    assert "prefix=Example_animal%2F" in rows["Example_animal/"]["landing_url"]
    assert not feeds.allowed(feeds.BUCKETS["tsi"] + "Example_animal/assembly.fa.gz")


def test_metadata_transport_limits_and_retry(monkeypatch):
    import http.client

    attempts = []

    class Response:
        status = 200
        headers = {}

        def __enter__(self):
            return self

        def __exit__(self, *args):
            pass

        def read(self, limit):
            if len(attempts) == 1:
                raise http.client.IncompleteRead(b"interrupted")
            return b"{}"

    def open_request(request, timeout):
        assert not request.has_header("Authorization") and not request.has_header("Cookie")
        attempts.append(request.full_url)
        return Response()

    monkeypatch.setattr(feeds.time, "sleep", lambda amount: None)
    client = feeds.PublicMetadata()
    monkeypatch.setattr(client.opener, "open", open_request)
    assert client.get_json(feeds.JGI) == {}
    assert attempts == [feeds.JGI, feeds.JGI]
    with pytest.raises(ValueError):
        client.read(feeds.JGI, 1)


def test_lead_name_hints_are_not_catalog_records(taxdump):
    leads = {
        "x": {"title": "Genome of Example second and Example animal"},
        "y": {"title": "Testing Homo sapiens"},
        "z": {"title": "Genome of Example unknown"},
    }
    triage.lead_hints(leads, taxonomy.Taxonomy(taxdump), listing())
    assert leads["x"]["animal_taxa"] == "42;43"
    assert leads["x"]["without_ncbi_chromosome"] == "43"
    assert not leads["y"]["animal_taxa"] and not leads["z"]["animal_taxa"]
    assert all("catalog_id" not in row for row in leads.values())


def test_lock_prevents_overlap_and_no_status_side_effect(tmp_path, capsys):
    state = tmp_path / "state"
    assert weekly.main(["--state", str(state), "--status"]) == 0 and not state.exists()
    state.mkdir()
    with (state / ".lock").open("a") as stream:
        weekly.fcntl.flock(stream, weekly.fcntl.LOCK_EX | weekly.fcntl.LOCK_NB)
        assert weekly.main(["--state", str(state), "--status"]) == 1
    assert "refresh is running" in capsys.readouterr().err
    assert not (state / "current").exists()


def test_incomplete_local_catalog_cannot_replace_last_good_rows():
    sites, _ = source_guide.tables()
    original = external("1", "Example second")
    data = {}
    weekly.apply_rows(data, [original], sites, "file/checked", DAY.date())
    with pytest.raises(ValueError):
        weekly.apply_rows(
            data, [original, original], sites, "file/checked", DAY.date() + timedelta(days=7)
        )
    assert len(data) == 1 and data["Dryad:1"]["last_seen"] == "2025-12-29"
    with pytest.raises(ValueError):
        weekly.apply_rows(data, [], sites, "file/checked", DAY.date())
    assert not data["Dryad:1"]["missing_since"]


def test_failed_forced_reference_remains_due_after_an_earlier_success(tmp_path, taxdump, monkeypatch):
    args = config(tmp_path, taxdump, monkeypatch, "--live", "--feed", "ncbi")
    client = Reader(
        {"total_count": 1, "reports": [report()]},
        TimeoutError(),
        {"total_count": 1, "reports": [report()]},
    )
    weekly.refresh(args, DAY, client)
    original = (tmp_path / "current").resolve()
    args.force = True
    with pytest.raises(ValueError, match="Reference refresh failed"):
        weekly.refresh(args, DAY + timedelta(hours=1), client)
    assert (tmp_path / "current").resolve() == original
    args.force = False
    weekly.refresh(args, DAY + timedelta(hours=2), client)
    assert client.requests == 3 and not (tmp_path / ".retry-ncbi").exists()


def test_manifest_differences_trigger_hold():
    from validation.genome_sources import deposits

    row = {"genome_file": "sample.fasta.gz", "genome_bytes": "50", "genome_md5": "a" * 32}
    file = dict(
        file_name=row["genome_file"], access="open", size_bytes=50, reported_checksum="md5:" + "a" * 32
    )
    index = dict(detail="checked", files=[file])
    assert not deposits.compare(row, index)
    assert deposits.compare(row, dict(index, files=[])) == "verify_file_list"
    assert deposits.compare(dict(row, genome_bytes="51"), index) == "verify_file_size"
    assert deposits.compare(dict(row, genome_md5="b" * 32), index) == "verify_checksum"
    file["access"] = "restricted"
    assert deposits.compare(row, index) == "verify_access"


def test_zenodo_concept_can_reference_only_a_verified_version_id():
    from urllib.error import HTTPError
    from validation.genome_sources import deposits

    original = "10.5281/zenodo.12"
    url = deposits.endpoint("zenodo", original)

    def redirect(target):
        return HTTPError(url, 302, "Found", {"Location": target}, None)

    record = dict(id=13, conceptrecid="12", metadata={"access_right": "open"}, files=[])
    client = Reader(redirect("/api/records/13"), record)
    assert deposits.manifest(client, "zenodo", original)[0] == "13"
    assert client.calls[1][0] == "https://zenodo.org/api/records/13"
    for target in [
        "https://other.example.org/api/records/13",
        "/api/records/13/files/a.fa/content",
        "/api/records/13?token=private",
        "/login/",
    ]:
        with pytest.raises(HTTPError):
            deposits.manifest(Reader(redirect(target)), "zenodo", original)
    with pytest.raises(ValueError, match="concept"):
        deposits.manifest(
            Reader(redirect("/api/records/13"), dict(record, conceptrecid="99")), "zenodo", original
        )


def test_one_bad_article_does_not_erase_its_neighbors(monkeypatch):
    one = dict(id=444, title="Genome assembly of Example animal", modified_date="2026-01-01")
    two = dict(one, id=445)
    monkeypatch.setattr(feeds.figshare, "QUERIES", ["q"])
    good = dict(
        two, files=[dict(id=11, name="assembly.fna", size=35000000, download_url="https://example.org/1")]
    )
    waiting = {}
    rows = list(feeds.figshare_window(Reader([one, two], one, good), "2026-01-01", {}, waiting))
    assert set(waiting) == {"444"} and rows[0]["source_id"] == "445"


def test_reviewed_alternate_is_separate_from_automatic_candidates(tmp_path, taxdump, monkeypatch):
    ref = tmp_path / "reference.tsv"
    source = tmp_path / "source.tsv"
    weekly.write(ref, feeds.REPORT_FIELDS, listing().values())
    catalog.write([external(), external("2", "Example second")], source)
    args = config(
        tmp_path, taxdump, monkeypatch, "--ncbi-listing", str(ref), "--catalog", "demo=" + str(source)
    )
    weekly.refresh(args, DAY)
    folder = tmp_path / "current"
    original = saved(folder / "screen.tsv")["Dryad:1"]
    args.decisions = tmp_path / "local.tsv"
    weekly.write(
        args.decisions,
        triage.DECISIONS,
        [dict(original, decision="distinct", evidence_url="https://example.org/assembly")],
    )
    weekly.refresh(args, DAY + timedelta(hours=1))
    assert list(saved(folder / "distinct.tsv")) == ["Dryad:1"]
    assert list(saved(folder / "candidates.tsv")) == ["Dryad:2"]
    assert set(catalog.read(folder / "distinct.tsv")[0]) == set(catalog.COLUMNS)


def test_source_review_holds_are_version_specific(taxdump):
    sites, _ = source_guide.tables()
    tax = taxonomy.Taxonomy(taxdump)
    rows = {}
    weekly.apply_rows(
        rows, [dict(external("1"), source_doi="10.5061/dryad.abcd")], sites, "file/test", DAY.date()
    )
    item = {"revision": "one", "detail": "checked"}
    index = {"dryad": {"10.5061/dryad.abcd": item}}
    prior = triage.screen(rows, listing(), tax, sites, {}, {}, {}, indexes=index)["Dryad:1"]
    review = {"Dryad:1": dict(review_key=prior["review_key"], decision="covered", accession=ACC)}
    assert (
        triage.screen(rows, listing(), tax, sites, {}, {}, review, indexes=index)["Dryad:1"]["queue"]
        == "reviewed"
    )
    item["revision"] = "two"
    after = triage.screen(rows, listing(), tax, sites, {}, {}, review, indexes=index)["Dryad:1"]
    assert after["queue"] == "unresolved" and after["disposition"] == "stale"


def test_file_leads_keep_doi_aliases_without_double_counting_a_release():
    from validation.genome_sources import deposits

    concept, version, other = (f"10.5281/zenodo.{n}" for n in (12, 13, 14))
    item = dict(
        release="13",
        revision="abc",
        files=[dict(file_name="animal.fa")],
        detail="checked",
        last_seen="2026-01-01",
    )
    current = {concept: dict(item, detail="pending"), version: item, other: dict(item, release="14")}
    datasets, files = deposits.tables({"zenodo": current})
    assert len(datasets) == 3 and len(files) == 2
    assert files[0]["detail"] == "checked"
    assert files[0]["source_doi"] == version
    assert files[0]["landing_url"] == "https://doi.org/" + version
    assert files[0]["tracked_dois"] == concept + ";" + version
    # Preserve any disagreement in the manifests, and unrelated local version numbers.
    current[concept]["revision"] = "different"
    assert len(deposits.tables({"zenodo": current})[1]) == 3
    assert len(deposits.tables({"cuhk": {"first": item, "second": item}})[1]) == 2


def test_deposit_budget_rotates_past_broken_records(monkeypatch):
    from validation.genome_sources import deposits

    first, second = (f"10.5281/zenodo.{n}" for n in (10, 20))
    hits = []

    def check(client, site, doi):
        hits.append(doi)
        if doi == first and hits.count(first) == 1:
            raise ValueError("no manifest")
        return doi.rsplit(".", 1)[1], "open", []

    monkeypatch.setattr(deposits, "manifest", check)
    leads = {key: dict(source_doi=key, updated="2025-12-27") for key in [first, second]}
    prior = {}
    for i in range(3):
        prior = deposits.records(
            None, "zenodo", leads, prior, 1, DAY.date() + timedelta(weeks=i), feeds.digest
        )
        if i < 2:
            assert prior[first]["issue"] and prior[first]["detail"] == "pending"
    assert hits == [first, second, first]
    assert "issue" not in prior[first] and prior[first]["detail"] == "checked"
    leads[first]["updated"] = "2026-01-17"
    deposits.records(None, "zenodo", leads, prior, 1, DAY.date() + timedelta(weeks=3), feeds.digest)
    assert hits[-1] == first


def test_directory_budget_rotates_and_preserves_failure_until_checked(monkeypatch):
    first, second = "GWH:A", "GWH:B"
    monkeypatch.setattr(
        feeds,
        "gwh_index",
        lambda _: {k: dict(folder=k[4:] + "/", revision="release") for k in (first, second)},
    )
    hits = []

    def load(client, folder, acc):
        hits.append(acc)
        if len(hits) > 1:
            return {"catalog_id": "GWH:" + acc, "notes": ""}

    monkeypatch.setattr(feeds.gwh, "record", load)
    prior = {}
    for i in range(3):
        _, prior = feeds.directory(None, "gwh", prior, {}, 1)
        if i < 2:
            assert prior[first]["issue"] and prior[first]["detail"] == "pending"
    assert hits == ["A", "B", "A"]
    assert "issue" not in prior[first] and prior[first]["detail"] == "checked"


def test_gwh_numeric_display_page_must_match_the_original_accession(monkeypatch):
    from urllib.error import HTTPError

    accession = "GWHABCD00000001.2"
    source = feeds.gwh.PAGE.format(accession)
    page = feeds.gwh.PAGE.format("321/show")
    client = feeds.PublicMetadata()

    def check(target, display=accession):
        redirect = HTTPError(source, 302, "Found", {"Location": target}, None)
        reader = Reader(redirect, f"<p>Accession No.</p><p>{display}</p>".encode())
        monkeypatch.setattr(client, "read", reader.read)
        return reader

    for target in (page, "/gwh/Assembly/321/show"):
        reader = check(target)
        assert accession in client.get(source)
        assert [u for u, kw in reader.calls] == [source, page]
    check(page, display="GWHABCD00000001.1")
    with pytest.raises(feeds.AssemblyPageMismatch):
        client.get(source)
    for target in (
        page + "?token=x",
        page + "/genome.fa",
        page.replace("ngdc.cncb.ac.cn", "example.org"),
    ):
        reader = check(target)
        with pytest.raises(HTTPError):
            client.get(source)
        assert len(reader.calls) == 1
        assert not feeds.allowed(target)
    assert feeds.allowed(page)
    reader = Reader(b'{"assemblyAccession":"GWHABCD00000002"}')
    monkeypatch.setattr(client, "read", reader.read)
    with pytest.raises(feeds.AssemblyPageMismatch):
        client.get_json(feeds.gwh.API.format("GWHABCD00000001"))


@pytest.mark.parametrize("source,base", [("figshare", "123"), ("GWH", "GWHABCD00000001")])
def test_watch_links_newer_releases_without_reassigning_original_members(taxdump, source, base):
    sites, _ = source_guide.tables()
    tax = taxonomy.Taxonomy(taxdump)
    first, later = (f"{source.upper()}:{base}.{v}" for v in (1, 2))
    records = [
        dict(
            external(name="Example second"),
            source=source,
            source_id=base,
            source_version=version,
            catalog_id=key,
        )
        for version, key in (("1", first), ("2", later))
    ]
    inventory = {}
    weekly.apply_rows(inventory, records, sites, "file/records", DAY.date())
    cohort = {"original": dict(group="original", catalog_ids=first, species_id="43", hold="")}
    result = triage.screen(inventory, listing(), tax, sites, {}, {}, {}, cohort)
    assert result[first]["newer_catalog_ids"] == later and result[first]["reason"] == "older_version"
    assert result[later]["queue"] == "unresolved" and result[later]["reason"] == "prior_review_hold"
    (entry,) = triage.watch(cohort, result, listing())
    assert entry["status"] == "newer_release" and entry["catalog_ids"] == first
    assert entry["newer_catalog_ids"] == later
    inventory[first]["missing_since"] = str(DAY.date())
    result = triage.screen(inventory, listing(), tax, sites, {}, {}, {}, cohort)
    (entry,) = triage.watch(cohort, result, listing())
    assert entry["status"] == "missing_members" and entry["newer_catalog_ids"] == later
    inventory[later]["missing_since"] = str(DAY.date())
    assert triage.newer_releases(inventory.values()) == {}


def test_comparison_links_expose_historical_pairs_without_promoting_them(taxdump):
    tax = taxonomy.Taxonomy(taxdump)
    refs = listing()
    refs[PAIR]["Assembly Status"] = "suppressed"
    refs[ACC]["Assembly Name"] = "Fish_v1.1"
    example = dict(
        queue="unresolved",
        species_id="42",
        ncbi_example=ACC,
        assembly_name="",
        genome_file="",
        comparison_accessions=PAIR,
    )
    rows = list(triage.review_links({"x": example}, refs, tax))
    assert {(x["accession"], x["basis"], x["ncbi_status"]) for x in rows} == {
        (ACC, "current_partner", "current"),
        (PAIR, "screen", "suppressed"),
    }
    assert example["queue"] == "unresolved" and "basis" not in example
    refs[ACC][feeds.PAIR] = ""
    results = list(triage.review_links({"x": example}, refs, tax))
    assert {r["basis"] for r in results} == {"screen", "species_example"}
    later = ACC.replace(".1", ".2")
    refs[later] = {**refs.pop(ACC), feeds.ACC_KEY: later}
    alternate = dict(example, comparison_accessions=ACC, ncbi_example=later)
    results = list(triage.review_links({"x": alternate}, refs, tax))
    assert {(r["basis"], r["ncbi_status"]) for r in results} == {
        ("screen", "outside_listing"),
        ("later_version", "current"),
    }


def test_ungraded_build_labels_link_without_copying_levels_across_taxa_or_versions(taxdump):
    tax = taxonomy.Taxonomy(taxdump)
    refs = listing()
    other = "GCA_123456789.2"
    refs[ACC]["Assembly Name"] = "Source_1.0"
    refs[PAIR]["Assembly Name"] = "Source_1.01"
    refs[other] = {**refs[ACC], feeds.TAXON: "43", feeds.ACC_KEY: other}
    example = dict(
        queue="ungraded",
        species_id="42",
        level="",
        ncbi_example=PAIR,
        assembly_name="source_1.0",
        genome_file="GCF_Source_1.0_genomic.fa.gz",
        comparison_accessions="",
    )
    links = list(triage.review_links({"a": example, "b": dict(example, queue="excluded")}, refs, tax))
    assert len(links) == 1 and links[0]["accession"] == ACC
    assert links[0]["basis"] == "build_label;filename_label"
    assert links[0]["level"] == "" and links[0]["ncbi_level"] == "Chromosome"
    assert links[0]["species_url"].endswith("taxon=42") and links[0]["accession_url"].endswith(
        "/" + ACC + "/"
    )
    example.update(assembly_name="Source1.0", genome_file="")
    (spaced,) = triage.review_links({"x": example}, refs, tax)
    assert spaced["basis"] == "label_separator" and spaced["accession"] == ACC
    example.update(
        assembly_name="Source10", genome_file="source_1.010_source_1.0.1_genomic.fa", ncbi_example=""
    )
    (empty,) = triage.review_links({"x": example}, refs, tax)
    assert empty["basis"] == "no_target" and empty["accession_url"] == ""


def test_figshare_organism_and_annotation_are_file_specific():
    def file(name, file_id, mb):
        return dict(id=file_id, name=name, size=mb * 1_000_000, download_url=f"https://example.org/{file_id}")

    article = dict(id=23, version=2, title="Chromosome assemblies of Example alpha and Example beta",
                   description="A comparison to GCA_000000001.1",
                   files=[file("Example_alpha.chr.fa.gz", 11, 90), file("Example_beta.chr.fa.gz", 12, 100),
                          file("Example_alpha.chr.gff3", 13, 18), file("Example_beta.chr.gff3", 14, 12)])
    rows = list(feeds.figshare_records(article))
    assert [(r["catalog_id"], r["organism_name"], r["gff_url"]) for r in rows] == [
        ("FIGSHARE:23.2", "Example beta", "https://example.org/14"),
        ("FIGSHARE:23.2/11", "Example alpha", "https://example.org/13"),
    ]
    assert all(not r["insdc_mentions"] for r in rows)
    for f in article["files"]:
        f["name"] = f["name"].replace("Example_alpha", "EXA").replace("Example_beta", "EXB")
    assert all(not r["organism_name"] for r in feeds.figshare_records(article))


def comparison(source, reference, accession=ACC, role="release", finding="metadata", counts=()):
    rel = weekly.relationships
    row = dict.fromkeys(rel.FIELDS, "")
    row.update(
        catalog_id=source["catalog_id"],
        review_key=source["review_key"],
        accession=accession,
        archive_key=rel.archive_key(accession, reference) if accession else "",
        role=role,
        finding=finding,
        evidence_url="https://example.org/report",
        evidence_sha256="d" * 64,
        check_performed="Compare the source and the archive",
        result="See the fixture",
        outstanding="Review scope",
    )
    row.update(zip(rel.COUNTS, map(str, counts)))
    return row


def test_comparisons_recheck_both_sides_and_leave_intake_unchanged(tmp_path, taxdump, monkeypatch):
    rel = weekly.relationships
    ref, sample, checks = (tmp_path / f"{p}.tsv" for p in ["reference", "catalog", "evidence"])
    refs = listing()
    weekly.write(ref, feeds.REPORT_FIELDS, refs.values())
    catalog.write([external(), external("2", "Example second")], sample)
    args = config(
        tmp_path,
        taxdump,
        monkeypatch,
        "--ncbi-listing",
        str(ref),
        "--catalog",
        "local=" + str(sample),
    )
    current = tmp_path / "current"
    assert weekly.refresh(args, DAY) == 0
    source = saved(current / "screen.tsv")
    prior = {n: (current / f"{n}.tsv").read_bytes() for n in ("candidates", "decisions", "distinct")}
    key, alt = "Dryad:1", "Dryad:2"
    full = comparison(source[key], refs, finding="same_records", counts=(2, 90, 2, 90, 2, 90))
    full["hold"] = "check_names"
    assert saved(current / "archive_keys.tsv", "accession")[ACC]["archive_key"] == full["archive_key"]
    draft = comparison(source[alt], refs, role="draft", finding="inventory")
    replacement = comparison(source[alt], refs, PAIR, role="replacement", finding="file_digest")
    args.comparisons = checks
    weekly.write(checks, rel.FIELDS, [draft, full, replacement])
    assert weekly.refresh(args, DAY + timedelta(minutes=1)) == 0
    assert all((current / f"{n}.tsv").read_bytes() == b for n, b in prior.items())

    def lookup_pair(k, target):
        rows = list(weekly.table(current / "match_index.tsv"))
        assert len({(x["catalog_id"], x["target"]) for x in rows}) == len(rows)
        return next(r for r in rows if r["catalog_id"] == k and r["target"] == target)

    pair = lookup_pair(key, ACC)
    assert pair["proposal"] == ACC and pair["comparison_states"] == "unchanged"
    assert "release / same_records" in pair["check_performed"]
    assert full["result"] in pair["result"] and full["hold"] in pair["holds"]
    assert pair["evidence_sha256"] == full["evidence_sha256"]
    assert not lookup_pair(alt, PAIR)["proposal"]
    work = saved(current / "relationship_work.tsv")
    assert work[key]["proposal"] == work[key]["complete_records"] == ACC
    assert work[key]["next_action"] == "review_hold" and work[key]["flags"] == "check_names"
    assert work[alt]["draft"] == ACC and work[alt]["replacement"] == PAIR
    assert not work[alt]["proposal"] and work[alt]["next_action"] == "check_object"
    assert set(saved(current / "relationship_changes.tsv")) == {key, alt}
    # Retain omitted evidence and re-evaluate even a different-species target.
    args.comparisons = None
    refs[ACC]["Assembly Name"] = "corrected"
    weekly.write(ref, feeds.REPORT_FIELDS, refs.values())
    assert weekly.refresh(args, DAY + timedelta(minutes=2)) == 0
    changed = saved(current / "relationship_work.tsv")
    assert not changed[key]["proposal"] and not changed[key]["complete_records"]
    assert not changed[alt]["draft"] and changed[alt]["next_action"] == "recheck_evidence"
    assert "archive_changed" in changed[alt]["flags"]
    pair = lookup_pair(key, ACC)
    assert not pair["proposal"] and pair["comparison_states"] == "stale"
    assert "archive_changed" in pair["result"]

    assert len(list(weekly.table(current / "relationships.tsv"))) == 3
    catalog.write([external(license="new terms")], sample)
    assert weekly.refresh(args, DAY + timedelta(minutes=3)) == 0
    work = saved(current / "relationship_work.tsv")
    assert "source_review_changed" in work[key]["flags"]
    assert work[alt]["next_action"] == "refresh_source"
    version = current.resolve()
    args.comparisons = checks
    weekly.write(checks, rel.FIELDS, [full, full])
    with pytest.raises(ValueError, match="repeated assembly comparison"):
        weekly.refresh(args, DAY + timedelta(minutes=4))
    assert version == current.resolve()
    weekly.write(checks, rel.FIELDS, [])
    assert weekly.refresh(args, DAY + timedelta(minutes=5)) == 0
    assert not list(weekly.table(current / "relationships.tsv"))


@pytest.mark.parametrize(
    "role,finding,counts,valid",
    [
        ("release", "same_records", (2, 30, 2, 30, 1, 20), False),
        ("release", "same_records", (2, 30, 2, 29, 2, 30), False),
        ("release", "oriented_records", (3, 90, 3, 90, 3, 90), True),
        ("release", "nuclear_only", (2, 20, 3, 30, 2, 20), True),
        ("release", "nuclear_only", (2, 20, 2, 20, 2, 20), False),
        ("related", "partial", (2, 20, 3, 30, 2, 20), True),
        ("related", "partial", (2, 20, 3, 20, 2, 20), False),
        ("release", "partial", (2, 20, 3, 30, 2, 20), False),
        ("release", "same_blocks", (2, 20, 2, 20, 2, 20), False),
        ("related", "same_blocks", (2, 20, 2, 20, 2, 20), True),
        ("release", "inventory", (1, 20, 1, 20, 1, 20), False),
        ("source", "unresolved", (), False),
        ("release", "unresolved", (), False),
    ],
)
def test_relationship_claims_and_denominators(role, finding, counts, valid):
    rel = weekly.relationships
    row = comparison(dict(catalog_id="a", review_key="f" * 64), listing(), ACC, role, finding, counts)
    if valid:
        assert rel.evidence([row], {"a"}) == [row]
    else:
        with pytest.raises(ValueError):
            rel.evidence([row], {"a"})


def test_missing_new_partner_and_multiple_versions_stay_separate():
    rel = weekly.relationships
    refs = listing()
    source = dict(catalog_id="a", organism_name="Test", review_key="a" * 64, queue="unresolved")
    source_only = comparison(source, refs, "", "source", "unresolved")
    calls = {}

    def export(*claims):
        def save(name, fields, rows):
            calls[name] = list(rows)

        rel.export(save, {"a": source}, refs, rel.evidence(claims, {"a"}), None)
        return calls["relationship_work"][0]

    assert export(source_only)["next_action"] == "seek_release"
    r1, r2 = comparison(source, refs), comparison(source, refs, PAIR)
    assert export(r1, r2)["next_action"] == "compare_versions"
    assert export(r2, r1)["proposal"] == f"{ACC};{PAIR}"
    remote = "GCA_123456789.2"
    other = comparison(source, refs, remote, "alternative")
    assert "outside_listing" in export(other)["flags"]
    refs[remote] = feeds.report(report(remote))
    assert export(other)["next_action"] == "recheck_evidence"
    refs[PAIR]["Assembly Status"] = "suppressed"
    assert export(r1)["next_action"] == "recheck_evidence"
    for bad in (
        dict(accession=ACC.split(".")[0]),
        dict(review_key=""),
        dict(evidence_sha256=""),
        dict(check_performed="  "),
        dict(result=""),
        dict(outstanding=""),
        dict(evidence_url="file:///secret"),
    ):
        with pytest.raises(ValueError):
            export(dict(r1, **bad))


def test_shared_file_conflicts_across_species_and_corrected_selection(taxdump):
    sites, _ = source_guide.tables()
    tax = taxonomy.Taxonomy(taxdump)
    shared = "https://example.org/combined.zip"
    entries = [
        external(genome_url=shared, genome_md5="b" * 32),
        external("2", "Example second", genome_url=shared),
        external("3", "Example second", genome_md5="B" * 32),
        external("4", "Example second", genome_md5="missing"),
        external("5", genome_md5="missing"),
    ]
    inventory = {}
    weekly.apply_rows(inventory, entries, sites, "file/demo", DAY.date())
    checked = triage.screen(inventory, listing(), tax, sites, {}, {}, {})
    assert checked["Dryad:1"]["shared_file_fields"] == "genome_md5;genome_url"
    assert checked["Dryad:1"]["shared_file_ids"] == "Dryad:2;Dryad:3"
    for key in ("Dryad:2", "Dryad:3"):
        assert checked[key]["queue"] == "unresolved"
        assert checked[key]["reason"] == "shared_file_conflict"
    assert checked["Dryad:4"]["queue"] == "candidate"
    assert not checked["Dryad:5"]["shared_file_ids"]
    inventory["Dryad:1"]["missing_since"] = "2026-01-02"
    updated = triage.screen(inventory, listing(), tax, sites, {}, {}, {})
    assert updated["Dryad:2"]["queue"] == "candidate"
    assert updated["Dryad:2"]["review_key"] != checked["Dryad:2"]["review_key"]
    assert not updated["Dryad:1"]["shared_file_ids"]


def test_shared_file_with_different_sample_and_haplotype():
    row = {
        "catalog_id": "one",
        "genome_url": "https://example.org/one",
        "species_id": "42",
    }
    first = dict(row, haplotype="maternal", biosample="SAMN1")
    second = dict(row, catalog_id="two", haplotype="paternal", biosample="SAMN2")
    peers = triage.shared_files([first, second, dict(row, catalog_id="unknown")])
    assert set(peers) == {"one", "two"}
    assert {x[2] for x in peers["one"]} == {"haplotype", "biosample"}
    assert not triage.shared_files([row, dict(row, catalog_id="alternate")])


def test_audit_records_every_hit_and_lower_level_clue(taxdump):
    sites, _ = source_guide.tables()
    refs = listing()
    lower = "GCA_123456777.1"
    refs[lower] = dict(refs[ACC], **{feeds.ACC_KEY: lower, feeds.LEVEL: "Scaffold", feeds.PAIR: ""})
    inventory = {}
    weekly.apply_rows(
        inventory,
        [
            external(insdc_mentions=ACC, biosample="SAMN123", bioproject="PRJNA1234"),
            external("2", total_length="30000100"),
            external("3", chromosome_count="2"),
            external("4", derived_from=lower),
        ],
        sites,
        "file/demo",
        DAY.date(),
    )
    chrom, lengths = {ACC: [10000, 9000]}, {"Dryad:3": [10001, 9000, 400]}
    checked = triage.screen(inventory, refs, taxonomy.Taxonomy(taxdump), sites, chrom, lengths, {})
    audit = list(weekly.match_checks.screen(checked, refs, chrom, lengths, taxonomy.Taxonomy(taxdump)))
    observed = {(r["catalog_id"], r["target"], r["check_performed"]) for r in audit}
    assert ("Dryad:1", ACC, "named_release") in observed
    assert ("Dryad:1", lower, "identifier") in observed
    assert ("Dryad:2", ACC, "total_length") in observed
    assert ("Dryad:3", ACC, "chromosome_lengths") in observed
    assert ("Dryad:4", lower, "draft") in observed
    assert all(r["source_value"] and r["target_value"] and r["criterion"] for r in audit)
    assert all(
        (k, a) in {(r["catalog_id"], r["target"]) for r in audit}
        for k, row in checked.items()
        for a in row["matched_ncbi"].split(";")
        if a
    )


def test_watch_group_requires_agreement_across_all_members():
    watch = [dict(group="one", catalog_ids="a;b", hold="", missing_ids="")]
    row = dict(
        checks="1",
        proposal=ACC,
        flags="",
        complete_records="",
        next_action="verify_release",
    )

    def status(**changes):
        return next(weekly.relationships.groups(watch, {"a": row, "b": dict(row, **changes)}))

    assert status()["status"] == "proposed"
    assert status(flags="verify_sample")["status"] == "held"
    assert status(proposal=PAIR)["status"] == "compare_members"
    assert status(next_action="recheck_evidence")["proposal"] == ""
    assert status(proposal="", checks="0")["untested_members"] == "b"
    assert not status(proposal="")["proposal"]


def test_comparison_flags_remain_individual_and_deduplicated():
    key = "Dryad:1"
    source = dict(catalog_id=key, organism_name="Example", review_key="e" * 64, queue="unresolved")
    checked = {key: source}
    shared = dict(
        catalog_id=key,
        hold="check_version;check_scope",
        reason="",
        state="unchanged",
        archive_status="current",
        role="alternative",
        finding="inventory",
    )
    checks = [
        dict(shared, accession=ACC),
        dict(shared, accession=PAIR, hold="check_scope;check_names"),
    ]
    item = next(weekly.relationships.work(checked, checks))
    assert item["flags"] == "check_names;check_scope;check_version"
    assert item["next_action"] == "review_hold"


def test_log_every_target_including_cross_species_spans_and_suggestions(taxdump):
    sites, _ = source_guide.tables()
    refs = listing()
    refs[ACC]["Assembly Name"] = "Example_1.0"
    later = OLD.partition(".")[0] + ".2"
    refs[later] = dict(
        refs[ACC], **{feeds.ACC_KEY: later, feeds.PAIR: "", "Assembly Name": "Example_2.0"}
    )
    inventory = {}
    weekly.apply_rows(
        inventory,
        [
            external("1", "Example second", total_length="30000000"),
            external("2", assembly_name="Example_1.0", genome_file="Example_1.0.fa"),
            external("3", insdc_mentions=OLD),
            external("4"),
        ],
        sites,
        "file/demo",
        DAY.date(),
    )
    tax = taxonomy.Taxonomy(taxdump)
    checked = triage.screen(inventory, refs, tax, sites, {}, {}, {})
    links = list(triage.review_links(checked, refs, tax))
    audit = list(weekly.match_checks.audit(checked, refs, {}, {}, tax, links))
    pairs = {(row["catalog_id"], row["target"]) for row in audit}
    assert {(r["catalog_id"], r["accession"]) for r in links if r["accession"]} <= pairs
    assert any(r["check_performed"] == "exact_span" and r["result"] == "check_taxonomy" for r in audit)
    suggestions = [r for r in audit if r["target_kind"] == "suggestion"]
    assert {"species_example", "build_label", "filename_label", "later_version"} <= {
        r["check_performed"] for r in suggestions
    }
    assert all(
        r["source_value"] and r["target_value"] and r["result"] == "review_only" for r in suggestions
    )


def test_archive_link_prefers_named_version_over_another_assembly_of_the_sample(taxdump):
    sites, _ = source_guide.tables()
    tax = taxonomy.Taxonomy(taxdump)
    refs = feeds.listing(map(feeds.report, [report(OLD), report(ACC)]))
    sample = report()["assembly_info"]["biosample"]["accession"]
    inventory = {}
    release = external(insdc_mentions=ACC, origin="INSDC", biosample=sample)
    weekly.apply_rows(inventory, [release], sites, "file/demo", DAY.date())
    checked = triage.screen(inventory, refs, tax, sites, {}, {}, {})
    row = checked[release["catalog_id"]]
    assert row["queue"] == "archive_link"
    assert row["ncbi_example"] == ACC
    assert set(row["comparison_accessions"].split(";")) == {OLD, ACC}
    audit = weekly.match_checks
    tests = list(audit.screen(checked, refs, {}, {}, tax))
    by_id = {r["target"]: r for r in audit.pair_index(checked, tests, [], {})}
    assert by_id[ACC]["archive_index_target"] == by_id[ACC]["source_cites_version"] == "yes"
    assert by_id[OLD]["positive_archive_screen"] == "yes"
    assert by_id[OLD]["archive_index_target"] == by_id[OLD]["source_cites_version"] == "no"
    with pytest.raises(ValueError, match="lacks a named release"):
        unrelated = [r for r in tests if r["check_performed"] != "named_release"]
        list(audit.pair_index(checked, unrelated, [], {}))


def test_pair_index_keeps_citation_distinct_from_a_current_index_entry():
    audit = weekly.match_checks
    source = "Example:1"
    test = {
        "catalog_id": source,
        "target": OLD,
        "target_kind": "archive",
        "check_performed": "named_release",
        "criterion": "Exact assembly version",
        "result": "cited",
        "target_url": "https://example.org/archive",
    }
    checked = {source: {"queue": "unresolved"}}
    (old,) = audit.pair_index(checked, [test], [], {})
    assert old["source_cites_version"] == "yes"
    assert old["positive_archive_screen"] == old["archive_index_target"] == "no"
    checked[source]["queue"] = "archive_link"
    (link,) = audit.pair_index(checked, [dict(test, target=ACC)], [], {})
    assert link["source_cites_version"] == link["archive_index_target"] == "yes"
    assert link["positive_archive_screen"] == "no"
    checked[source]["insdc_mentions"] = f"{ACC};{PAIR}"
    with pytest.raises(ValueError, match="lacks a named release"):
        list(audit.pair_index(checked, [dict(test, target=ACC)], [], {}))
    both = [dict(test, target=acc) for acc in (ACC, PAIR)]
    assert [r["archive_index_target"] for r in audit.pair_index(checked, both, [], {})] == ["yes", "yes"]


def test_pair_index_links_methods_to_outcomes_and_keeps_review_leads_separate():
    audit = weekly.match_checks
    source = "Example:1"
    checked = {source: {"matched_ncbi": ACC}}
    entry = dict(
        catalog_id=source,
        target=ACC,
        target_kind="archive",
        check_performed="total_length",
        criterion="within tolerance",
        result="close_span",
        target_url="https://example.org/build",
    )
    hint = dict(
        entry,
        target_kind="suggestion",
        check_performed="species_example",
        result="review_only",
    )
    with pytest.raises(ValueError, match="no metadata check"):
        list(audit.pair_index(checked, [hint], [], {}))
    sample = [
        entry,
        hint,
        dict(hint, target=PAIR),
        dict(entry, target_kind="source", target="Peer:1"),
    ]
    rows = list(audit.pair_index(checked, sample, [{"accession": ""}], {}))
    assert rows == list(audit.pair_index(checked, reversed(sample), [], {}))
    by_target = {r["target"]: r for r in rows}
    assert len(by_target) == len(rows) == 3
    hit = by_target[ACC]
    assert hit["positive_archive_screen"] == "yes" and hit["checks"] == 2
    assert hit["check_performed"].startswith("[1] metadata / total_length")
    assert "[2] review lead / species_example" in hit["check_performed"]
    assert hit["result"] == "[1] close_span | [2] review_only"
    assert all(not x["proposal"] for x in rows)
    assert (
        by_target[PAIR]["positive_archive_screen"]
        == by_target["Peer:1"]["positive_archive_screen"]
        == "no"
    )
