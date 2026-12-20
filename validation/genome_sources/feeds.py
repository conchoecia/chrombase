"""Bounded, unauthenticated metadata readers for the weekly animal assembly survey."""

from collections import defaultdict
from hashlib import sha256
from html.parser import HTMLParser
from http.client import HTTPException, IncompleteRead
import json
import re
import time
from urllib.error import HTTPError, URLError
from urllib.parse import parse_qs, quote, urlencode, urljoin, urlsplit
from urllib.request import HTTPRedirectHandler, ProxyHandler, Request, build_opener

from external_genomes import dnazoo, figshare, gwh
from external_genomes.http import USER_AGENT
from validation.genome_sources import coraldb, deposits, ena, oceanomics, source_guide

NCBI = "https://api.ncbi.nlm.nih.gov/datasets/v2/genome/taxon/33208/dataset_report"
DATACITE = "https://api.datacite.org/dois"
EUROPE_PMC = "https://www.ebi.ac.uk/europepmc/webservices/rest/search"
GIGADB = "https://gigadb.org/api/list/"
BUCKETS = {
    "tsi": "https://threatenedspecies.s3.amazonaws.com/",
    "koala": "https://koalagenomes.s3.amazonaws.com/",
}
DC_QUERY = (
    'titles.title:("genome assembly" OR "genome assemblies" OR "chromosome-scale" '
    'OR "chromosome-level" OR "reference genome" OR "de novo genome")'
)
ACC = re.compile(r"GC[AF]_\d{9}\.\d+")
ACC_KEY = "Assembly Accession"
PAIR = "Assembly Paired Assembly Accession"
TAXON = "Organism Taxonomic ID"
LEVEL = "Assembly Level"
TOTAL = "Assembly Stats Total Sequence Length"
SAMPLE = "Assembly BioSample Accession"
PROJECT = "Assembly BioSample BioProject Accession"
WGS = "WGS project accession"
REPORT_FIELDS = [
    ACC_KEY,
    PAIR,
    "Organism Name",
    TAXON,
    LEVEL,
    "Assembly Status",
    "Assembly Name",
    "Assembly Release Date",
    TOTAL,
    "Assembly Stats Total Number of Chromosomes",
    SAMPLE,
    PROJECT,
    WGS,
    "assembly_bioproject",
    "current_accession",
]
LEAD_FIELDS = "lead_id source source_doi title landing_url host updated known_sites animal_taxa without_ncbi_chromosome".split()


class AssemblyPageMismatch(ValueError):
    """The public metadata returned for an accession did not establish that exact release."""


class NoRedirect(HTTPRedirectHandler):
    def redirect_request(self, *args, **kwargs):
        return None


class PublicMetadata:
    """Read fixed endpoints without cookies, automatic redirects or credentials."""

    def __init__(self):
        self.opener = build_opener(ProxyHandler({}), NoRedirect)
        self.next_request = 0
        self.requests = 0

    def read(self, url, limit=8_000_000, body=None):
        parts = urlsplit(url)
        if (
            parts.scheme != "https"
            or parts.username
            or parts.password
            or parts.fragment
            or not allowed(url)
            or (body is not None and url != figshare.API + "/articles/search")
        ):
            raise ValueError("Outside the public metadata routes")
        request = Request(
            url,
            data=None if body is None else json.dumps(body).encode(),
            headers={
                "User-Agent": USER_AGENT,
                "Accept-Encoding": "identity",
                **({"Content-Type": "application/json"} if body is not None else {}),
            },
        )
        for attempt in range(2):
            time.sleep(max(0, self.next_request - time.monotonic()))
            try:
                self.requests += 1
                with self.opener.open(request, timeout=60) as response:
                    if (
                        response.status != 200
                        or response.headers.get("Content-Encoding", "identity") != "identity"
                    ):
                        raise ValueError("Unexpected metadata response")
                    expected = response.headers.get("Content-Length")
                    if expected and int(expected) > limit:
                        raise ValueError("Oversize metadata response")
                    raw = response.read(limit + 1)
                    if expected and len(raw) < int(expected):
                        raise IncompleteRead(b"")
                    if len(raw) > limit or raw.lstrip().startswith((b">", b"\x1f\x8b")):
                        raise ValueError("Expected bounded uncompressed metadata")
                    if b"<!ENTITY" in raw.upper():
                        raise ValueError("Unexpected XML entity")
                    return raw
            except HTTPError as error:
                error.close()
                if attempt or error.code not in {500, 502, 503, 504} or error.headers.get("Retry-After"):
                    raise
            except (TimeoutError, URLError, HTTPException, ConnectionError):
                if attempt:
                    raise
            finally:
                self.next_request = time.monotonic() + 2.1
            time.sleep(5)

    def get(self, url, allow_missing=False):
        base = gwh.PAGE.split("{")[0]
        accession = gwh.ACCESSION.fullmatch(url[len(base) :]) if url.startswith(base) else None
        try:
            page = self.read(url).decode("utf-8")
        except HTTPError as error:
            if allow_missing and error.code == 404:
                return None
            if not accession or error.code not in {301, 302, 303, 307, 308}:
                raise
            # GWH assigns a numeric display page to a versioned accession. Accept only
            # that exact same-host route, then check the accession printed on the page.
            target = re.fullmatch(
                r"(?:https://ngdc\.cncb\.ac\.cn)?/gwh/Assembly/(\d+)/show",
                error.headers.get("Location", ""),
            )
            if not target:
                raise
            page = self.read(base + target[1] + "/show").decode("utf-8")
        if accession and gwh.parse_page(page).get("accession") != accession[1]:
            raise AssemblyPageMismatch("Unexpected GWH assembly page")
        return page

    def get_json(self, url, allow_missing=False, **kw):
        try:
            data = json.loads(self.read(url, **kw))
            if (
                url.startswith(gwh.API.split("{")[0])
                and data
                and data.get("assemblyAccession")
                and data["assemblyAccession"] != url.rsplit("/", 1)[-1]
            ):
                raise AssemblyPageMismatch("Unexpected GWH API accession")
            return data
        except HTTPError as error:
            if not allow_missing or error.code != 404:
                raise
            return None


def allowed(url):
    """No configurable network targets, file downloads, or URLs taken from search results."""
    route = url.split("?", 1)[0]
    if url in WATCH.values() or ena.allowed(url) or url in (
        coraldb.INDEX,
        GIGADB,
        JGI,
        LEPBASE,
        INSECTBASE,
        ECHINOBASE,
        gwh.DOWNLOAD,
        figshare.API + "/articles/search",
    ):
        return True
    if (
        route in BUCKETS.values()
        or route in (NCBI, DATACITE, EUROPE_PMC, dnazoo.BUCKET, oceanomics.ROOT)
        or deposits.allowed(url)
    ):
        return True
    return (
        any(
            re.fullmatch(re.escape(base) + pattern, url)
            for base, pattern in (
                (figshare.API + "/articles/", r"\d+"),
                (gwh.API.split("{")[0], r"GWH[A-Z]{4}\d{8}(\.\d+)?"),
                (gwh.PAGE.split("{")[0], r"GWH[A-Z]{4}\d{8}(\.\d+)?"),
                (gwh.PAGE.split("{")[0], r"\d+/show"),
                (gwh.DOWNLOAD, r"[^/?#]+GWH[A-Z]{4}\d{8}(\.\d+)?/"),
                (dnazoo.BUCKET, r"[^/?#]+/README\.json"),
                (ECHINOBASE, r"[A-Za-z]+[0-9.]+/"),
                (oceanomics.ROOT, r"species/[\w./-]+\.gfastats\.txt"),
            )
        )
        and ".." not in url
    )


def report(item):
    info = item["assembly_info"]
    org = item["organism"]
    stats = item.get("assembly_stats", {})
    sample = info.get("biosample", {})
    projects = sample.get("bioprojects") or [{}]
    return dict(
        zip(
            REPORT_FIELDS,
            [
                item["accession"],
                item.get("paired_accession", ""),
                org["organism_name"],
                str(org["tax_id"]),
                info["assembly_level"],
                info["assembly_status"],
                info.get("assembly_name", ""),
                info.get("release_date", ""),
                str(stats.get("total_sequence_length", "")),
                str(stats.get("total_number_of_chromosomes", "")),
                sample.get("accession", ""),
                projects[0].get("accession", ""),
                item.get("wgs_info", {}).get("wgs_project_accession", ""),
                info.get("bioproject_accession", ""),
                item.get("current_accession", ""),
            ],
        )
    )


def listing(rows):
    index = {}
    for row in rows:
        acc = row[ACC_KEY]
        if (
            not ACC.fullmatch(acc)
            or acc in index
            or not row[TAXON].isdigit()
            or not int(row[TAXON])
            or row[LEVEL] not in {"Chromosome", "Complete Genome", "Contig", "Scaffold"}
            or row.get("Assembly Status", "current").lower() not in {"current", "previous", "suppressed"}
            or (row.get(PAIR) and not ACC.fullmatch(row[PAIR]))
        ):
            raise ValueError("Expected distinct, versioned NCBI assembly records")
        index[acc] = {field: row.get(field, "") for field in REPORT_FIELDS}
        index[acc]["Assembly Status"] = row.get("Assembly Status", "current").lower()
        if (
            index[acc]["Assembly Status"] == "current"
            and row.get("current_accession")
            and acc != row["current_accession"]
        ):
            raise ValueError("Current assembly points at a different version")
    if not any(r["Assembly Status"] == "current" for r in index.values()):
        raise ValueError("NCBI listing without any current records")
    return index


def ncbi(client):
    seen, rows = set(), []
    token = ""
    while token not in seen:
        seen.add(token)
        params = {"page_size": 1000}
        if token:
            params["page_token"] = token
        page = client.get_json(NCBI + "?" + urlencode(params), limit=50_000_000)
        if not token:
            total = int(page["total_count"])
        if "error" in page or not page["reports"] or int(page.get("total_count", total)) != total:
            raise ValueError("Inconsistent NCBI page")
        rows.extend(map(report, page["reports"]))
        token = page.get("next_page_token", "")
        if not token and len(rows) == total:
            return listing(rows)
        if not token or len(rows) >= total:
            break
    raise ValueError("Incomplete or repeated NCBI page")


def datacite(client, since, today):
    """Search dataset metadata by update date. Keep DOI leads separate from the assembly ledger."""
    query = f"{DC_QUERY} AND updated:[{since} TO {today}]"
    params = {"query": query, "resource-type-id": "dataset", "page[size]": 100}
    cursor, seen, found = "1", set(), {}
    while cursor and cursor not in seen and len(seen) < 500:
        seen.add(cursor)
        page = client.get_json(DATACITE + "?" + urlencode(dict(params, **{"page[cursor]": cursor})))
        if len(seen) == 1:
            expected = int(page["meta"]["total"])
        if expected != int(page["meta"]["total"]) or "errors" in page:
            raise ValueError("DataCite results changed during pagination")
        for row in page["data"]:
            doi, attr = row["id"].lower(), row["attributes"]
            if doi in found or not re.fullmatch(r"10\.\d{4,9}/\S+", doi):
                raise ValueError("Repeated or malformed DOI")
            found[doi] = dict(
                lead_id="doi:" + doi,
                source="DataCite",
                source_doi=doi,
                title=attr["titles"][0]["title"],
                host=source_guide.domain(attr.get("url") or ""),
                updated=attr["updated"],
                landing_url="https://doi.org/" + quote(doi, safe="/"),
            )
        if len(found) == expected:
            return list(found.values())
        link = page["links"].get("next") or ""
        if not link.startswith(DATACITE + "?") or not page["data"]:
            break
        (cursor,) = parse_qs(urlsplit(link).query)["page[cursor]"]
    raise ValueError("Incomplete or repeated DataCite page")


INSECTBASE = "https://v2.insect-genome.com/api/organisms/"
ECHINOBASE = "https://download.echinobase.org/echinobase/Genomics/"
WATCH = {
    "africandsi": "https://hub.africandsidatabank.africa/genomes",
    "annelida": "https://www.annelidadb.com/",
    "axolotl": "https://www.axolotl-omics.org/assemblies",
    "caendr": "https://caendr.org/",
    "capitella": "https://research.nhgri.nih.gov/capitella/downloads.html",
    "caribou": "https://www.caribougenome.ca/resources/",
    "deepomics": "https://deepoceanomics.org/download.php",
    "drosgb": "https://www.drosgb.com/fileindex/?table=genome",
    "euprymna": "https://metazoa.csb.univie.ac.at/",
    "gap": "https://gap.cog.sanger.ac.uk/Tree_of_Life/",
    "hgd": "https://hymenoptera.elsiklab.missouri.edu/genome_fasta",
    "hydractinia": "https://research.nhgri.nih.gov/hydractinia/",
    "i5k": "https://i5k.nal.usda.gov",
    "mnemiopsis": "https://kona.nhgri.nih.gov/mnemiopsis/",
    "mousehub": "https://hgdownload.soe.ucsc.edu/hubs/mouseStrains/hubIndex.html",
    "nematodes": "https://www.nematodes.org/",
    "nextgen": "https://ftp.ebi.ac.uk/pub/databases/nextgen/",
    "nies": "https://www.nies.go.jp/genome/en/genome_list.html",
    "parasite": "https://parasite.wormbase.org/info/Getting_started/downloads.html",
    "ratgd": "https://download.rgd.mcw.edu/data_release/RAT/",
    "salmobase": "https://salmobase.org/",
    "tunome": "https://ciona.bpni.bio.keio.ac.jp/Tunome/Latest/",
    "zfin": "https://zfin.org/downloads",
    "bipaa": "https://bipaa.genouest.org/is/",
    "ensembl": "https://ftp.ensembl.org/pub/",
    "genark": "https://hgdownload.soe.ucsc.edu/hubs/",
    "genomeark": "https://www.genomeark.org/genomeark-all/",
    "hydraaep": "https://research.nhgri.nih.gov/HydraAEP/",
    "kaiko": "https://kaikobase.dna.naro.go.jp/KAIKObase_download.html",
    "planmine": "https://planmine-v4.mpinat.mpg.de/planmine/aspect.do?name=Genomes",
    "squalomix": "https://squalomix.github.io/selected-species/",
}


JGI = "https://files.jgi.doe.gov/search/?api_version=2&q=Metazoa&x=50"
LEPBASE = "https://www.lepbase.org/api/v2/search?" + urlencode(
    {
        "query": "tax_tree(Metazoa)",
        "result": "assembly",
        "taxonomy": "ncbi",
        "fields": "assembly_level,assembly_span,chromosome_count,assembly_name,assembly_date,bioproject,biosample",
        "size": 5000,
    }
)


def jgi(page):
    """An IMG analysis and its project describe one release. Only exact genomic filenames count."""
    groups = page["organisms"]
    if page["next_page"] or len(groups) != page["total"]:
        raise ValueError("Incomplete JGI Metazoa keyword results")
    projects = {str(g["portal_detail_id"]): g for g in groups if g["agg"] == "IMG_PMO"}
    for item in groups:
        if item["agg"] != "IMG_AP":
            continue
        key = str(item["portal_detail_id"])
        if not key.isdigit():
            raise ValueError("Unexpected JGI IMG identifier")
        project = projects[key]
        (genome,) = [f for f in item["files"] if f["file_name"] == key + ".fna"]
        yield dict(
            catalog_id="JGI:" + key,
            source="JGI",
            organism_name=item["name"].removesuffix(" Log50"),
            assembly_name=item["name"] + " IMG " + key,
            level_evidence=item["product_search_category"],
            source_taxid=project["files"][0]["metadata"]["ncbi_taxon_id"],
            metadata_url="https://files.jgi.doe.gov/search/?api_version=2&f=img_taxon_oid&q=" + key,
            landing_url="https://data.jgi.doe.gov/",
            access=genome["file_status"],
            license="JGI use status: " + item["data_utilization_status"],
            genome_file=genome["file_name"],
            genome_bytes=genome["file_size"],
            genome_md5=genome.get("md5sum", ""),
        )


def lepbase(page):
    if not page["status"]["success"] or page["status"]["hits"] != len(page["results"]):
        raise ValueError("Incomplete LepBase assembly index")
    for entry in page["results"]:
        record = entry["result"]
        acc = record["assembly_id"]
        if not ACC.fullmatch(acc):
            raise ValueError("Unexpected LepBase accession")
        fields = {k: v.get("value", "") for k, v in record["fields"].items()}
        ids = {v["class"]: v["identifier"] for v in record["identifiers"]}
        project = fields.get("bioproject", "")
        yield dict(
            catalog_id="LepBase:" + acc,
            source="LepBase",
            organism_name=record["scientific_name"],
            assembly_name=ids.get("assembly_name", ""),
            source_taxid=record["taxon_id"],
            level=fields.get("assembly_level"),
            total_length=fields.get("assembly_span"),
            chromosome_count=fields.get("chromosome_count"),
            release_date=fields.get("assembly_date"),
            bioproject=";".join(project) if isinstance(project, list) else project,
            biosample=fields.get("biosample", ""),
            insdc_mentions=acc,
            access="metadata index",
            landing_url="https://www.lepbase.org/record?recordId="
            + acc
            + "&result=assembly&taxonomy=ncbi",
        )


def figshare_records(article):
    """Keep the reader's preferred file ID stable and list separate genomic files as separate leads."""
    primary = figshare.record(article)
    if primary is None:
        return
    yield primary
    genomes, _, _, _ = figshare.classify_files(article["files"])
    for file in genomes:
        if file["download_url"] != primary["genome_url"]:
            row = figshare.record(article, selected=file)
            row.update(
                catalog_id=primary["catalog_id"] + "/" + str(file["id"]),
                notes="Additional file in a multi-file deposit. Verify organism and haplotype. "
                + row["notes"],
            )
            yield row


def figshare_window(client, since, prior=None, waiting=None):
    ids = {int(k) for k in prior or {}}
    for query in figshare.QUERIES:
        seen = set()
        for page in range(1, 101):
            hits = client.get_json(
                figshare.API + "/articles/search",
                body={
                    "search_for": query,
                    "modified_since": str(since),
                    "page": page,
                    "page_size": 1000,
                },
            )
            if not isinstance(hits, list):
                raise ValueError("Malformed figshare search results")
            for item in hits:
                key = int(item["id"])
                if key in seen or item["modified_date"][:10] < str(since):
                    raise ValueError("Repeated or out-of-window figshare search result")
                seen.add(key)
                if figshare._GENOMIC_WORDS.search(item["title"]):
                    ids.add(key)
            if len(hits) < 1000:
                break
        else:
            raise ValueError("Incomplete figshare search window")
    for done, key in enumerate(sorted(ids)):
        if len(ids) >= 50 and done % 50 == 0:
            print(f"Figshare articles checked: {done} of {len(ids)}", flush=True)
        url = f"{figshare.API}/articles/{key}"
        try:
            article = client.get_json(url, allow_missing=True)
            if article is None:
                issue = "HTTP 404"
            elif int(article["id"]) != key:
                issue = "article ID changed"
            elif not isinstance(article.get("files"), list):
                issue = "no public file manifest"
            else:
                # Materialize all files for this article before publishing any of them.
                rows = list(figshare_records(article))
                if len({r["catalog_id"] for r in rows}) != len(rows):
                    raise ValueError("Repeated figshare file ID")
                yield from rows
                continue
        except (KeyError, ValueError, TypeError, AttributeError) as exc:
            issue = "article metadata " + type(exc).__name__
        if waiting is None:
            raise ValueError(issue)
        waiting[str(key)] = dict(detail="pending", landing_url=url, revision=issue, issue=issue)


def ocean(client, today, old):
    """Reuse only validated small statistics reports whose listed object ETag and size match."""
    tags, reports = {}, {}

    def load(url, limit):
        data = client.read(url, limit)
        if b"<!DOCTYPE" in data.upper():
            raise ValueError("Unexpected XML declaration")
        ns = oceanomics.NS
        for entry in oceanomics.ElementTree.fromstring(data).findall(ns + "Contents"):
            key = entry.findtext(ns + "Key") or ""
            if key.endswith(".gfastats.txt"):
                tags[key] = entry.findtext(ns + "ETag") or ""
        return data

    sizes = oceanomics.inventory(load)
    for stem in oceanomics.groups(sizes):
        key = stem + ".gfastats.txt"
        if key not in sizes:
            continue
        size = sizes[key]
        if not 0 < size <= 30_000:
            raise ValueError("Unexpected statistics report size")
        known = old.get(key, {})
        if tags.get(key) and known.get("etag") == tags[key] and known.get("bytes") == size:
            reports[key] = known["metrics"]
        else:
            data = client.read(oceanomics.ROOT + key, size)
            if len(data) != size:
                raise ValueError("Incomplete statistics report")
            reports[key] = oceanomics.read_metrics(data)
    cache = {k: dict(etag=tags.get(k), bytes=sizes[k], metrics=v) for k, v in reports.items()}
    records = oceanomics.records({"sizes": sizes, "reports": reports, "reviewed_on": str(today)})
    return list(records), cache


def insectbase(page):
    for item in page:
        key = item["InsectBaseID"]
        if not re.fullmatch(r"IBG_\d+", key):
            raise ValueError("Unexpected InsectBase ID")
        acc = item["NCBIassembly"]
        yield dict(
            catalog_id="InsectBase:" + key,
            source="InsectBase",
            organism_name=item["OrganismName"],
            source_taxid=item["TaxonomyID"],
            level=item["GenomeLevel"],
            reported_mb=item["GenomeSize"],
            insdc_mentions="" if acc in (None, "None") else acc,
            access="catalog only",
            origin=item["DataSource"],
            metadata_url=INSECTBASE,
            landing_url="https://v2.insect-genome.com/Organism/" + str(int(item["id"])),
        )


def digest(value):
    return sha256(json.dumps(value, sort_keys=True, ensure_ascii=False).encode()).hexdigest()


class Links(HTMLParser):
    """Capture a stable set of href values. Ignore tokens, session IDs and dynamic page markup."""

    def __init__(self, text):
        super().__init__()
        self.links = set()
        self.feed(text)
        self.close()
        if not self.links or re.search(
            r"<title>\s*(client challenge|verify human|sign in|captcha)", text, re.I
        ):
            raise ValueError("No usable public index links")

    def handle_starttag(self, tag, attrs):
        href = (dict(attrs).get("href") or "").strip()
        if tag != "a" or not href or href.startswith(("#", "?", "mailto:", "javascript:", "data:")):
            return
        if not source_guide.PRIVATE_QUERY.search(href) and "@" not in href:
            self.links.add(href.split("#", 1)[0])


def watch(client, site):
    """One link-set fingerprint per page. Never request any discovered file URL."""
    url = WATCH.get(site, ECHINOBASE)
    links = Links(client.get(url)).links
    if site == "echinobase":
        folders = sorted(p for p in links if re.fullmatch(r"[A-Za-z]+[0-9.]+/", p))
        if not 0 < len(folders) <= 100:
            raise ValueError("Review Echinobase directory layout")
        for folder in folders:
            files = Links(client.get(url + folder)).links
            links.update(folder + f for f in files if "/" not in f)
    # Keep same-site targets for a useful change list. Never fetch the targets.
    targets = sorted(
        {
            urljoin(url, href)
            for href in links
            if source_guide.domain(urljoin(url, href)) == source_guide.domain(url)
        }
    )
    if not targets:
        raise ValueError("No public same-site links in index")
    return {url: dict(revision=digest(targets), count=len(targets), links=targets)}


def gigadb(client):
    records = client.get_json(GIGADB)["data"]
    result = {}
    for doi in records:
        if doi.startswith("10.5524/"):
            if not re.fullmatch(r"10\.5524/\d+", doi) or doi in result:
                raise ValueError("Unexpected GigaDB dataset DOI")
            result[doi] = dict(revision=doi, landing_url="https://doi.org/" + doi)
    return result


def gwh_index(client):
    result = {}
    for folder, timestamp, _ in gwh._ENTRY.findall(client.get(gwh.DOWNLOAD)):
        accession = gwh.ACCESSION.search(folder)
        if not accession or not folder.endswith("/") or gwh.TRANSCRIPTOME.search(folder):
            continue
        key = "GWH:" + accession[1]
        if key in result or not allowed(gwh.DOWNLOAD + folder):
            raise ValueError("Unexpected or repeated GWH directory")
        result[key] = dict(
            revision=digest([folder, timestamp]), folder=folder, landing_url=gwh.PAGE.format(accession[1])
        )
    return result


def zoo_index(client):
    """One paginated listing covers all top-level readmes, layouts and genome file metadata."""
    files = defaultdict(dict)
    token, seen = "", set()
    ns = oceanomics.NS
    while token not in seen and len(seen) < 200:
        seen.add(token)
        params = {"list-type": 2, "prefix": ""}
        if token:
            params["continuation-token"] = token
        raw = client.read(dnazoo.BUCKET + "?" + urlencode(params))
        if b"<!DOCTYPE" in raw.upper():
            raise ValueError("Unexpected XML declaration")
        root = oceanomics.ElementTree.fromstring(raw)
        if root.tag != ns + "ListBucketResult" or root.findtext(ns + "Prefix"):
            raise ValueError("Unexpected DNA Zoo listing")
        for entry in root.findall(ns + "Contents"):
            key = entry.findtext(ns + "Key")
            folder, _, name = key.partition("/")
            if not name or "/" in name or name in (".", "..") or folder in ("", ".", ".."):
                continue
            if name in files[folder]:
                raise ValueError("Repeated DNA Zoo key")
            files[folder][name] = (int(entry.findtext(ns + "Size")), entry.findtext(ns + "ETag"))
        if root.findtext(ns + "IsTruncated") == "false":
            return {
                "DNAZOO:" + f: dict(
                    folder=f + "/",
                    revision=digest(items),
                    landing_url=dnazoo.BUCKET + "?list-type=2&prefix=" + quote(f + "/"),
                )
                for f, items in files.items()
                if "README.json" in items or any(n.endswith("_HiC.fasta.gz") for n in items)
            }
        token = root.findtext(ns + "NextContinuationToken")
        if root.findtext(ns + "IsTruncated") != "true" or not token:
            break
    raise ValueError("Incomplete or repeated DNA Zoo listing")


def directory(client, site, previous, known, budget):
    """Refresh the entire index. Newly discovered and changed entries take priority over the backlog."""
    index = gwh_index(client) if site == "gwh" else zoo_index(client)
    pending = []
    for key, item in index.items():
        before = previous.get(key)
        if before and before["revision"] == item["revision"]:
            item["detail"] = before["detail"]
        elif not before and key in known:
            item["detail"] = "imported"
        else:
            item["detail"] = "pending"
        if item["detail"] == "pending":
            unchanged = item["revision"] == (before or {}).get("revision")
            # Visit previously untried entries before repeating failures on an unchanged revision.
            if unchanged and before.get("issue"):
                item.update(issue=before["issue"], failures=before.get("failures", 1))
            pending.append((item.get("failures", 0), unchanged, key))

    rows = []
    for failures, _, key in sorted(pending)[:budget]:
        folder = index[key]["folder"]
        try:
            if site == "gwh":
                row = gwh.record(client, folder, key.split(":", 1)[1])
            else:
                row = dnazoo.record(client, folder)
        except AssemblyPageMismatch:
            index[key].update(issue="assembly accession mismatch", failures=failures + 1)
            continue
        except HTTPError as error:
            if error.code not in {301, 302, 303, 307, 308, 404, 410}:
                raise
            index[key].update(issue=f"HTTP {error.code}", failures=failures + 1)
            continue
        if not row or row["catalog_id"] != key or "no metadata from the API" in row["notes"]:
            index[key].update(issue="no usable assembly details", failures=failures + 1)
            continue
        rows.append(row)
        index[key]["detail"] = "checked"
        index[key].pop("issue", None)
        index[key].pop("failures", None)
    return rows, index


# Each reader has explicit completeness semantics. A keyword window cannot withdraw prior records.
MODES = {
    "ncbi": "reference",
    "ena": "index",
    "datacite": "discovery",
    "epmc": "discovery",
    "figshare": "window",
    **dict.fromkeys(deposits.SITES, "files"),
    "gwh": "directory",
    "dnazoo": "directory",
    "gigadb": "index",
    **dict.fromkeys(BUCKETS, "index"),
    "insectbase": "catalog",
    "lepbase": "catalog",
    "jgi": "catalog",
    "coraldb": "catalog",
    "oceanomics": "catalog",
    "echinobase": "links",
    **dict.fromkeys(WATCH, "links"),
}


def collect(site, client, since, today, previous, known, budget):
    """Return a complete transaction for one feed, without mutating persistent state."""
    if site == "ena":
        return ena.collect(client, digest)
    if site == "ncbi":
        return {"ncbi": ncbi(client)}
    if site == "datacite":
        return {"leads": datacite(client, since, today)}
    if site == "epmc":
        return {"leads": literature(client, since, today)}
    if site == "figshare":
        waiting = {}
        rows = list(figshare_window(client, since, previous, waiting))
        return {"rows": rows, "index": waiting}
    if site in ("gwh", "dnazoo"):
        rows, index = directory(client, site, previous, known, budget)
        return {"rows": rows, "index": index}
    if site == "oceanomics":
        rows, cache = ocean(client, today, previous)
        return {"rows": rows, "index": cache}
    if site in BUCKETS:
        return {"index": bucket_index(client, site)}
    if site == "gigadb":
        return {"index": gigadb(client)}
    if MODES[site] == "links":
        return {"index": watch(client, site)}
    reader, url = {
        "lepbase": (lepbase, LEPBASE),
        "insectbase": (insectbase, INSECTBASE),
        "jgi": (jgi, JGI),
        "coraldb": (coraldb.records, coraldb.INDEX),
    }[site]
    return {"rows": list(reader(client.get_json(url)))}


def literature(client, since, today):
    """Index recent paper leads without retrieving article text or following links."""
    query = (
        f"FIRST_IDATE:[{since} TO {today}] AND "
        'TITLE:("chromosome-level genome" OR "chromosome-scale genome" OR "genome assembly" '
        'OR "haplotype-resolved genome")'
    )
    cursor, seen, found = "*", set(), {}
    while cursor not in seen and len(seen) < 100:
        seen.add(cursor)
        params = {"query": query, "cursorMark": cursor, "pageSize": 100, "format": "json"}
        page = client.get_json(EUROPE_PMC + "?" + urlencode(params))
        if len(seen) == 1:
            total = int(page["hitCount"])
        if int(page["hitCount"]) != total:
            raise ValueError("Europe PMC results changed during pagination")
        for item in page["resultList"]["result"]:
            key = item["source"] + "/" + item["id"]
            if not re.fullmatch(r"[A-Z]+/[A-Za-z0-9_.-]+", key) or key in found:
                raise ValueError("Unexpected Europe PMC record")
            found[key] = dict(
                lead_id="epmc:" + key,
                source="Europe PMC",
                title=item["title"],
                source_doi=item.get("doi", ""),
                landing_url="https://europepmc.org/article/" + key,
                host="europepmc.org",
                updated=item.get("firstIndexDate", ""),
            )
        if len(found) == total:
            return list(found.values())
        cursor = page.get("nextCursorMark")
        if not cursor:
            break
    raise ValueError("Incomplete Europe PMC search")


def bucket_index(client, site):
    """List public project folders, retaining only names and metadata listing URLs."""
    base = BUCKETS[site]
    token, seen, result = "", set(), {}
    ns = oceanomics.NS
    while token not in seen and len(seen) < 100:
        seen.add(token)
        params = {"list-type": 2, "prefix": "", "delimiter": "/"}
        if token:
            params["continuation-token"] = token
        data = client.read(base + "?" + urlencode(params))
        if b"<!DOCTYPE" in data.upper():
            raise ValueError("Unexpected public bucket response")
        doc = oceanomics.ElementTree.fromstring(data)
        if doc.tag != ns + "ListBucketResult" or doc.findtext(ns + "Prefix"):
            raise ValueError("Unexpected project prefix")
        for item in doc.findall(ns + "CommonPrefixes"):
            folder = item.findtext(ns + "Prefix")
            if not re.fullmatch(r"[^/]+/", folder) or folder in result:
                raise ValueError("Repeated or malformed project directory")
            link = base + "?" + urlencode({"list-type": 2, "prefix": folder, "delimiter": "/"})
            result[folder] = dict(landing_url=link, revision=folder)
        if doc.findtext(ns + "IsTruncated") == "false":
            return result
        token = doc.findtext(ns + "NextContinuationToken")
        if not token or doc.findtext(ns + "IsTruncated") != "true":
            break
    raise ValueError("Incomplete project directory")
