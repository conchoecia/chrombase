"""Compare ENA animal assemblies and WGS masters with the supplied archive listing.

This reader adds archive evidence. It never imports a WGS master as a genome.
"""

from collections import defaultdict
from datetime import date, timedelta
import csv
import io
import re
from urllib.parse import parse_qs, urlencode, urlsplit

from validation.genome_sources import ena_components

PORTAL = ena_components.PORTAL
BROWSER = "https://www.ebi.ac.uk/ena/browser/view/"
QUERY = ena_components.QUERY
LIMIT = 60_000
MAX_BYTES = 24_000_000
ASSEMBLY = (
    "assembly_accession version assembly_name assembly_level scientific_name tax_id "
    "study_accession sample_accession secondary_sample_accession wgs_set base_count "
    "status genome_representation first_created last_updated"
).split()
MASTERS = (
    "accession assembly_accession wgs_set sequence_version status base_count tax_id "
    "scientific_name study_accession sample_accession secondary_sample_accession "
    "dataclass assembly_type haplotype cell_line organelle environmental_sample "
    "first_public last_updated"
).split()
FIELDS = {"assembly": ASSEMBLY, "wgs_set": MASTERS}
URLS = {
    result: PORTAL + "?" + urlencode(
        dict(result=result, query=QUERY, fields=",".join(fields), format="tsv", limit=LIMIT)
    )
    for result, fields in FIELDS.items()
}
GCA = re.compile(r"GCA_[0-9]{9}")
SET = re.compile(r"(?:[A-Z]{4}|[A-Z]{6})[0-9]{2}")
CHECK = ["check_performed", "outcome", "result"]
LINKS = (
    "master wgs_set assembly_version evidence_source reported_assembly assembly_stem "
    "taxon_check sample_check project_check span_check master_bp assembly_bp "
    "landing_url target_url"
).split() + CHECK


# ENA's broad assembly search can lag the exact WGS index. Reserve the
# last slot of each follow-up for a positive control from the broad response.
BATCH = 75
FOLLOWUP_LIMIT = 600
MAX_BATCHES = 24
WINDOW_LIMIT = 4_000
UPDATES = (
    "assembly_version search_url baseline_date window_date baseline_sha256 window_sha256 "
    "baseline_name baseline_taxon baseline_level baseline_bp window_name window_taxon "
    "window_level window_bp changed_fields"
).split() + CHECK


def recent_url(start):
    return PORTAL + "?" + urlencode(dict(
        result="assembly", query=QUERY + " AND last_updated>=" + start.isoformat(),
        format="tsv", fields=",".join(ASSEMBLY), limit=WINDOW_LIMIT,
    ))


def exact_url(keys):
    if not 1 <= len(keys) <= BATCH or not all(SET.fullmatch(key) for key in keys):
        raise ValueError("Invalid ENA WGS batch")
    query = QUERY + " AND (" + " OR ".join(f'wgs_set="{key}"' for key in keys) + ")"
    return PORTAL + "?" + urlencode(dict(
        result="assembly", query=query, format="tsv",
        fields=",".join(ASSEMBLY), limit=FOLLOWUP_LIMIT,
    ))


def allowed(url):
    if url in URLS.values() or ena_components.allowed(url):
        return True
    if not url.startswith(PORTAL + "?") or len(url) > 4_000:
        return False
    query = parse_qs(urlsplit(url).query).get("query", [""])[0]
    recent = re.fullmatch(re.escape(QUERY) + r" AND last_updated>=([0-9]{4}-[0-9]{2}-[0-9]{2})", query)
    if recent:
        try:
            return url == recent_url(date.fromisoformat(recent[1]))
        except ValueError:
            return False
    keys = re.findall(r'wgs_set="([A-Z]{4,6}[0-9]{2})"', query)
    return bool(keys) and len(keys) <= BATCH and all(SET.fullmatch(k) for k in keys) and url == exact_url(keys)


def parse(data, result, limit=LIMIT):
    """Reject partial responses before replacing either side of the previous index."""
    if not data.endswith(b"\n") or len(data) > MAX_BYTES:
        raise ValueError("Truncated or oversized ENA table")
    reader = csv.DictReader(io.StringIO(data.decode("utf-8-sig")), delimiter="\t", strict=True)
    required = set(FIELDS[result])
    header = reader.fieldnames or []
    # ENA may append the generic accession to a selection of assembly columns.
    if len(set(header)) != len(header) or set(header) not in (required, required | {"accession"}):
        raise ValueError("Unexpected ENA columns")
    entries = {}
    for row in reader:
        if None in row or any(s is None or "\n" in s or "\r" in s or "\0" in s for s in row.values()):
            raise ValueError("Malformed ENA row")
        if (
            row["status"] != "public"
            or not re.fullmatch(r"[1-9][0-9]*", row["tax_id"])
            or row["tax_id"] in {"9605", "9606"}
            or not row["scientific_name"].strip()
            or row["scientific_name"].split()[0].casefold() == "homo"
            or (row["base_count"] and not re.fullmatch(r"[0-9]+", row["base_count"]))
        ):
            raise ValueError("Unexpected ENA record scope")
        if date.fromisoformat(row["last_updated"]).isoformat() != row["last_updated"]:
            raise ValueError("Unexpected ENA update date")
        stem, key = row["assembly_accession"], row["wgs_set"]
        if (stem and not GCA.fullmatch(stem)) or (key and not SET.fullmatch(key)):
            raise ValueError("Malformed ENA identifier")
        if result == "assembly":
            if (
                not stem or row.get("accession", stem) != stem
                or not re.fullmatch(r"[1-9][0-9]*", row["version"])
            ):
                raise ValueError("Expected exact ENA assembly version")
            identifier = stem + "." + row["version"]
        else:
            identifier = row["accession"]
            if not key or row["dataclass"] != "WGS" or not re.fullmatch(key + "0{6,}", identifier):
                raise ValueError("Malformed WGS master")
        if identifier in entries:
            raise ValueError("Duplicate ENA record")
        entries[identifier] = {name: row[name] for name in FIELDS[result]}
    if not entries or len(entries) >= limit:
        raise ValueError("Empty or capped ENA response")
    return entries


def reconcile_window(assemblies, window, url, digest):
    """Resolve differing metadata snapshots only when one record is newer."""
    if not assemblies.keys() & window.keys():
        raise ValueError("No assembly version connects the ENA update window to the catalog")
    evidence = {}
    for version, row in window.items():
        old = assemblies.get(version, {})
        changed = [key for key in ASSEMBLY if old and old[key] != row[key]]
        if not old:
            outcome = "added_by_date"
        elif not changed:
            outcome = "same_metadata"
        elif old["last_updated"] < row["last_updated"]:
            outcome = "newer_metadata"
        elif old["last_updated"] > row["last_updated"]:
            outcome = "older_metadata"
        else:
            outcome = "same_date_conflict"
        take = outcome in {"added_by_date", "newer_metadata"}
        if take:
            assemblies[version] = row
        evidence[version] = dict(
            assembly_version=version, search_url=url, baseline_date=old.get("last_updated", ""),
            window_date=row["last_updated"], baseline_sha256=digest(old) if old else "",
            window_sha256=digest(row), baseline_name=old.get("scientific_name", ""),
            baseline_taxon=old.get("tax_id", ""), baseline_level=old.get("assembly_level", ""),
            baseline_bp=old.get("base_count", ""), window_name=row["scientific_name"],
            window_taxon=row["tax_id"], window_level=row["assembly_level"], window_bp=row["base_count"],
            changed_fields=";".join(changed),
            check_performed="Compared metadata and release dates for the exact assembly version across two ENA searches.",
            outcome=outcome,
            result="Used the date query." if take else "Kept the taxonomy query. Review conflicting observations.",
        )
    return evidence


def collect(client, digest):
    def fetch(url, result, limit=LIMIT):
        try:
            return parse(client.read(url, limit=MAX_BYTES), result, limit)
        except csv.Error as exc:
            raise ValueError("Malformed ENA table") from exc

    assemblies = fetch(URLS["assembly"], "assembly")
    masters = fetch(URLS["wgs_set"], "wgs_set")
    # An overlapping update window can find recent releases before a full
    # taxonomy search returns them. Anchor it to the observed archive dates.
    start = min(
        max(date.fromisoformat(r["last_updated"]) for r in assemblies.values()),
        max(date.fromisoformat(r["last_updated"]) for r in masters.values()) - timedelta(days=7),
    )
    url = recent_url(start)
    window = fetch(url, "assembly", WINDOW_LIMIT)
    if any(row["last_updated"] < start.isoformat() for row in window.values()):
        raise ValueError("Assembly outside ENA date window")
    changes = reconcile_window(assemblies, window, url, digest)
    catalog = defaultdict(set)
    for version, row in assemblies.items():
        if row["wgs_set"]:
            catalog[row["wgs_set"]].add(version)
    updates = {}
    for row in masters.values():
        key = row["wgs_set"]
        updates[key] = max(row["last_updated"], updates.get(key, ""))
    missing = set(updates) - catalog.keys()
    controls = sorted(updates.keys() & catalog.keys())
    if missing and not controls:
        raise ValueError("No ENA WGS overlap for a positive control")
    extra = set()
    checks = defaultdict(list)
    requests = 0
    # Identical archive searches can disagree on recent entries. Try missing
    # keys once more, prioritising the newest masters and rotating the control.
    for attempt in (1, 2):
        keys = sorted(missing)
        if attempt == 2:
            keys.sort(key=updates.get, reverse=True)
        if len(keys) > (BATCH - 1) * (MAX_BATCHES - requests):
            raise ValueError("Unusually many WGS follow-ups")
        for start in range(0, len(keys), BATCH - 1):
            batch = keys[start : start + BATCH - 1]
            control = controls[requests % len(controls)]
            url = exact_url(batch + [control])
            requests += 1
            rows = fetch(url, "assembly", FOLLOWUP_LIMIT)
            verified = sorted(
                v for v, r in rows.items() if r["wgs_set"] == control and v in catalog[control]
            )
            if not verified:
                raise ValueError("ENA follow-up did not return a known control version")
            for identifier, row in rows.items():
                key = row["wgs_set"]
                if key == control:
                    continue
                if key not in batch or identifier in assemblies:
                    raise ValueError("Unexpected ENA follow-up record")
                assemblies[identifier] = row
                catalog[key].add(identifier)
                extra.add(identifier)
                missing.discard(key)
            for key in batch:
                hits = sorted(catalog.get(key, ()))
                checks[key].append(dict(
                    wgs_set=key, attempt=attempt, control=control,
                    verified_control_versions=";".join(verified), returned_versions=";".join(hits),
                    search_url=url,
                    check_performed="Queried the complete WGS key and verified a known assembly version in the same response.",
                    outcome="version_returned" if hits else "no_version_returned",
                    result=f"{len(hits)} assembly versions returned for this key. A search can miss recent entries.",
                ))

    components = ena_components.collect(client, assemblies)
    index = {}
    for result, records in (("assembly", assemblies), ("wgs_set", masters)):
        for identifier, row in records.items():
            route = "exact_wgs_query" if identifier in extra else "taxonomy_query"
            update = changes.get(identifier)
            if update and update["outcome"] in {"added_by_date", "newer_metadata"}:
                route = "date_query"
            items = components.get(identifier, [])
            index[identifier] = dict(
                update=update, components=items,
                detail=result, landing_url=BROWSER + identifier,
                revision=digest([row, items]) if items else digest(row),
                record=row, route=route,
                searches=checks.get(row["wgs_set"], []) if result == "wgs_set" else [],
            )
    return {"index": index}


def compare(left, right):
    if not left or not right:
        return "unknown"
    return "same" if left == right else "different"


def span(left, right):
    if not int(left or 0) or not int(right or 0):
        return "unknown"
    return compare(int(left), int(right))


def link(master, version, source, target):
    """A WGS version can be reused in different assembly versions and layouts."""
    row = master["record"]
    stem = row["assembly_accession"]
    bp = target["base_count"]
    tests = dict(
        assembly_stem=compare(stem, version.split(".")[0]),
        taxon_check=compare(row["tax_id"], target["tax_id"]),
        sample_check=compare(row["sample_accession"], target["sample_accession"]),
        project_check=compare(row["study_accession"], target["study_accession"]),
        span_check=span(row["base_count"], bp),
    )
    url = BROWSER + version if source == "ENA" else "https://www.ncbi.nlm.nih.gov/datasets/genome/" + version + "/"
    return dict(
        master=row["accession"], wgs_set=row["wgs_set"], assembly_version=version,
        evidence_source=source, reported_assembly=stem, master_bp=row["base_count"],
        assembly_bp=bp, landing_url=master["landing_url"], target_url=url,
        check_performed="Matched the complete versioned WGS key and checked the reported assembly stem, taxon, sample, project and span.",
        outcome="metadata_difference" if "different" in tests.values() else "shared_wgs_version",
        result="The WGS set is shared. Sequence and chromosome layout are untested.",
        **tests,
    )


def export(save, index, reference):
    """Keep the two metadata populations separate from the external assembly catalog."""
    by_set = defaultdict(list)
    stems = defaultdict(list)
    pointers = set()
    for version, r in reference.items():
        stems[version.split(".")[0]].append(version)
        if r.get("current_accession"):
            pointers.add(r["current_accession"])
        wgs = r.get("WGS project accession", "")
        if SET.fullmatch(wgs):
            by_set[wgs].append((version, "NCBI", dict(
                tax_id=r.get("Organism Taxonomic ID", ""),
                sample_accession=r.get("Assembly BioSample Accession", ""),
                study_accession=r.get("assembly_bioproject") or r.get("Assembly BioSample BioProject Accession", ""),
                base_count=r.get("Assembly Stats Total Sequence Length", ""),
            )))
    assemblies, masters, links = [], [], []
    searches = {}
    changes, components = [], []
    for version, item in sorted(index.items()):
        if item["detail"] != "assembly":
            continue
        row = item["record"]
        if row["wgs_set"]:
            by_set[row["wgs_set"]].append((version, "ENA", row))
        update = item.get("update")
        if update:
            changes.append(update)
        match = reference.get(version, {})
        stem = row["assembly_accession"]
        if match:
            outcome = "listed_version"
        elif version in pointers:
            outcome = "current_pointer_only"
        elif stem in stems:
            outcome = "different_version_listed"
        else:
            outcome = "absent_from_listing"
        reference_bp = match.get("Assembly Stats Total Sequence Length", "")
        full = row["genome_representation"] == "full" and int(row["base_count"] or 0) > 0
        if update and update["outcome"] == "same_date_conflict":
            full = False
        reports = item.get("components", [])
        components.extend(reports)
        scope = "full_positive_span" if full else "review_scope"
        if reports:
            scope = reports[0]["outcome"] if full else "review_scope"
        assemblies.append(dict(
            **row, assembly_version=version, landing_url=item["landing_url"], search_method=item["route"],
            ncbi_status=match.get("Assembly Status", ""), ncbi_bp=reference_bp,
            span_check=span(row["base_count"], reference_bp),
            taxon_check=compare(row["tax_id"], match.get("Organism Taxonomic ID", "")),
            listed_versions=";".join(sorted(stems.get(stem, []))),
            scope=scope,
            check_performed="Compared the exact GCA version, current-version pointers and other versions in the supplied NCBI listing.",
            outcome=outcome, result="Assembly metadata only. Absence from this listing does not establish absence from INSDC.",
        ))
    for identifier, item in sorted(index.items()):
        if item["detail"] != "wgs_set":
            continue
        row = item["record"]
        for check in item.get("searches", []):
            searches[(check["wgs_set"], check["attempt"])] = check
        matches = sorted(by_set[row["wgs_set"]], key=lambda x: x[:2])
        links.extend(link(item, v, source, target) for v, source, target in matches)
        versions = sorted({v for v, _, _ in matches})
        if len(versions) > 1:
            outcome = "multiple_versions"
        elif versions:
            outcome = "version_candidate"
        else:
            outcome = "no_version_link"
        masters.append(dict(
            **row, landing_url=item["landing_url"], linked_versions=";".join(versions),
            check_performed="Searched both assembly indexes for the complete WGS set including its two-digit version.",
            outcome=outcome, result=f"{len(versions)} candidate versions. A master record alone does not specify an assembly release.",
        ))
    save("ena_assemblies", ASSEMBLY + (
        "assembly_version landing_url search_method ncbi_status ncbi_bp span_check taxon_check listed_versions scope"
    ).split() + CHECK, assemblies)
    save("ena_updates", UPDATES, changes)
    save("ena_components", ena_components.OUTPUT, components)
    save("ena_wgs", MASTERS + ["landing_url", "linked_versions"] + CHECK, masters)
    save("ena_wgs_links", LINKS, links)
    save("ena_searches", [
        "wgs_set", "attempt", "control", "verified_control_versions", "returned_versions", "search_url",
    ] + CHECK, [searches[k] for k in sorted(searches)])
    return dict(
        ena_assemblies=len(assemblies), ena_wgs=len(masters), ena_wgs_links=len(links),
        ena_searches=len(searches), ena_updates=len(changes), ena_components=len(components),
        ena_mitochondrial_only=sum(r["scope"] == "mitochondrial_only" for r in assemblies),
        ena_wgs_unlinked=sum(not m["linked_versions"] for m in masters),
    )
