#!/usr/bin/env python3
"""Refresh Chrombase's animal assembly survey when due. Never download sequence or change a build."""

import argparse
from collections import Counter, defaultdict
import csv
from datetime import date, datetime, timedelta, timezone
import fcntl
from hashlib import sha256
from http.client import HTTPException
import json
import os
from pathlib import Path
import re
import sys
from tempfile import TemporaryDirectory
from urllib.error import HTTPError
from xml.etree.ElementTree import ParseError

ROOT = Path(__file__).resolve().parents[1]
SURVEY = ROOT / "validation" / "genome_sources"
sys.path[:0] = [str(ROOT / "src"), str(ROOT)]

from external_genomes import catalog, dedup, taxonomy  # noqa: E402
from validation.genome_sources import deposits, ena, feeds, match_checks, relationships, source_guide, triage  # noqa: E402

INTERVAL = timedelta(days=7)
SEEDS = ("portal_records", "assembly_files", "coraldb", "oceanomics")
SITE_FIELDS = (
    "site_id source method status last_success last_attempt next_due requests pending "
    "records targets error entry_url reviewed_on evidence finding find retrieve terms policy_url evidence_url "
    "checked_on result review_url"
).split()
CHANGE_FIELDS = "change catalog_id organism_name old_queue queue reason landing_url".split()
INDEX_FIELDS = "site_id change item landing_url detail".split()
SCHEMA = 1


def checksum(path):
    sha = sha256()
    with path.open("rb") as stream:
        for block in iter(lambda: stream.read(1024 * 1024), b""):
            sha.update(block)
    return sha.hexdigest()


def table(path, required=()):
    with path.open(encoding="utf-8-sig", newline="") as stream:
        reader = csv.DictReader(stream, delimiter="\t")
        columns = reader.fieldnames or []
        if not columns or len(set(columns)) != len(columns) or set(required) - set(columns):
            raise ValueError(f"Check the TSV header in {path.name}")
        for row in reader:
            if None in row or None in row.values():
                raise ValueError(f"Malformed row in {path.name}")
            yield row


def unique(rows, field):
    result = {}
    for row in rows:
        key = row[field]
        if not key or key in result:
            raise ValueError(f"Blank or repeated {field}")
        result[key] = row
    return result


def write(path, fields, rows):
    with path.open("w", encoding="utf-8", newline="") as out:
        writer = csv.DictWriter(out, fieldnames=fields, delimiter="\t", lineterminator="\n")
        writer.writeheader()
        for row in rows:
            writer.writerow({f: triage.cell(row.get(f)) for f in fields})


def dump(path, data):
    path.write_text(json.dumps(data, ensure_ascii=False, sort_keys=True) + "\n", encoding="utf-8")


def read_json(path):
    return json.loads(path.read_text(encoding="utf-8"))


def due(record, today):
    last = record.get("last_success")
    return not last or record.get("error") or today >= date.fromisoformat(last) + INTERVAL


def next_date(record):
    if record.get("error"):
        return "retry"
    if record.get("last_success"):
        return str(date.fromisoformat(record["last_success"]) + INTERVAL)
    return ""


def inputs(args):
    paths = {
        "seeds/" + n: SURVEY / (n + ".tsv") for n in (*SEEDS, "sources", "searches", "deposit_leads")
    }
    for name in ("nodes.dmp", "names.dmp", "merged.dmp"):
        path = args.taxdump / name
        if path.is_file() or name != "merged.dmp":
            paths[name] = path
    for key in (
        "ncbi_listing",
        "chromosome_map",
        "watchlist",
        "decisions",
        "site_checks",
        "comparisons",
    ):
        if getattr(args, key):
            paths[key] = getattr(args, key)
    for n, file in enumerate(args.lengths):
        paths[f"lengths/{n}"] = file
    for pair in args.catalog:
        name, _, file = pair.partition("=")
        key = "file/" + name
        if not re.fullmatch(r"[a-z][a-z0-9_-]*", name) or key in paths or not file:
            raise ValueError("Use each --catalog name=path once")
        paths[key] = Path(file)
    return paths


def apply_rows(inventory, records, sites, channel, today, site="", index=None):
    """Stage a complete reader result first. Only full indexes can mark missing records."""
    updates = {}
    for record in records:
        key = record["catalog_id"]
        if key in updates:
            raise ValueError("Duplicate catalog ID in one reader")
        row = triage.prepare(record, sites, channel, today, inventory.get(key))
        if site and row["site_id"] != site:
            raise ValueError("Catalog source changed")
        updates[key] = row
    mode = feeds.MODES.get(site)
    if not updates and mode not in ("directory", "window"):
        raise ValueError("Unexpected empty catalog")
    if mode == "directory":
        for key in index.keys() & inventory.keys():
            if key not in updates:
                updates[key] = dict(inventory[key], missing_since="", last_seen=str(today))
    if mode in {"catalog", "directory"} or channel.startswith("file/"):
        for key, row in inventory.items():
            relevant = row["site_id"] == site if site else row["channel"] == channel
            if (
                relevant
                and key not in updates
                and not row["missing_since"]
                and row["claimed_level"] != "transcriptome"
            ):
                updates[key] = dict(row, missing_since=str(today))
    inventory.update(updates)


def local_data(paths, hashes, sites, stash, inventory, today):
    """Seed only once per input revision. Supplied catalog labels identify repeatable full imports."""
    versions = stash.setdefault("imports", {})
    for name in SEEDS:
        label = "seeds/" + name
        if versions.get(label) != hashes[label]:
            rows = []
            for row in table(paths[label], ["source", "catalog_id"]):
                before = inventory.get(row["catalog_id"])
                if not before or before["channel"] == "seed":
                    rows.append(row)
            if rows:
                apply_rows(inventory, rows, sites, "seed", today)
            versions[label] = hashes[label]
    for label, path in paths.items():
        if label.startswith("file/") and versions.get(label) != hashes[label]:
            rows = list(table(path, ["source", "catalog_id", "organism_name", "level"]))
            apply_rows(inventory, rows, sites, label, today)
            versions[label] = hashes[label]
    if "watchlist" in paths:
        rows = (
            {k: row[k] for k in triage.WATCHLIST} for row in table(paths["watchlist"], triage.WATCHLIST)
        )
        stash["cohort"] = unique(rows, "group")
        if any(not row["catalog_ids"] for row in stash["cohort"].values()):
            raise ValueError("Missing watchlist members")
    if "site_checks" in paths:
        reviews = stash.setdefault("site_checks", {})
        fields = ("site_id", "checked_on", "result", "review_url")
        for entry in table(paths["site_checks"], fields):
            key = entry["site_id"]
            if (
                key not in sites
                or date.fromisoformat(entry["checked_on"]) > today
                or entry["result"] not in {"unchanged", "changed", "gated", "unavailable"}
                or not source_guide.domain(entry["review_url"])
            ):
                raise ValueError("Invalid site check")
            if key not in reviews or entry["checked_on"] >= reviews[key]["checked_on"]:
                reviews[key] = {k: entry[k] for k in fields}
    if "comparisons" in paths:
        stash["comparisons"] = relationships.evidence(
            table(paths["comparisons"], relationships.FIELDS), inventory
        )
    if "decisions" in paths:
        reviews = unique(table(paths["decisions"], triage.DECISIONS), "catalog_id")
        for key, row in reviews.items():
            if (
                key not in inventory
                or row["decision"] not in {"covered", "distinct", "exclude"}
                or not re.fullmatch("[a-f0-9]{64}", row["review_key"])
                or not source_guide.domain(row["evidence_url"])
            ):
                raise ValueError("Invalid local review or evidence URL")
        stash["decisions"] = reviews


def failure(error):
    # Do not put arbitrary response text, signed URLs or local paths into receipts.
    if isinstance(error, HTTPError):
        return f"HTTP {error.code}"
    trace = error.__traceback__
    origin = ""
    while trace:
        if trace.tb_frame.f_globals.get("__name__") in {feeds.__name__, deposits.__name__, __name__}:
            origin = " in " + trace.tb_frame.f_code.co_name + " line " + str(trace.tb_lineno)
        trace = trace.tb_next
    return type(error).__name__ + origin


def feed_update(name, client, today, sites, stash, inventory, budget):
    receipt = stash["feeds"].setdefault(name, {})
    indexes = stash["indexes"]
    since = date.fromisoformat(
        receipt.get("last_success") or receipt.setdefault("initial_window", str(today - INTERVAL))
    )
    since -= timedelta(days=1)
    initial = client.requests
    receipt.update(last_attempt=str(today), error="")
    try:
        mode = feeds.MODES[name]
        if mode == "files":
            # Network targets come only from public survey tables and public dataset search results.
            public = {k: r for k, r in stash["leads"].items() if r["source"] == "DataCite"}
            for path in ("assembly_files.tsv", "deposit_leads.tsv"):
                for row in table(SURVEY / path):
                    public.setdefault("doi:" + row["source_doi"].lower(), row)
            fetched = {
                "index": deposits.records(
                    client, name, public, indexes.get(name, {}), budget, today, feeds.digest
                )
            }
        else:
            fetched = feeds.collect(name, client, since, today, indexes.get(name, {}), inventory, budget)
        index = fetched.get("index", {})
        if mode in {"directory", "links", "index"} and not index:
            raise ValueError("Empty index")
        if mode in {"catalog", "directory", "window"}:
            apply_rows(inventory, fetched["rows"], sites, "live", today, name, index)
        if "index" in fetched:
            indexes[name] = index
        for row in fetched.get("leads", []):
            stash["leads"][row["lead_id"]] = row
        receipt["targets"] = (
            len(index)
            if mode in {"directory", "index", "files"}
            else len(fetched.get("ncbi", fetched.get("leads", fetched.get("rows", index))))
        )
        receipt.update(
            last_success=str(today),
            pending=sum(item.get("detail") == "pending" for item in index.values()),
        )
        if mode in {"window", "discovery"}:
            receipt["searched_from"] = str(since)
        return fetched.get("ncbi")
    except (OSError, HTTPException, ParseError, KeyError, ValueError, TypeError, IndexError) as exc:
        receipt["error"] = failure(exc)
        print(f"{name} failed ({failure(exc)}). Previous data retained.", file=sys.stderr)
        if name == "ncbi":
            raise ValueError("Reference refresh failed. Previous snapshot unchanged.") from exc
    finally:
        receipt["requests"] = client.requests - initial


def index_changes(old, indexes, sites):
    for site, entries in indexes.items():
        if site == "oceanomics":
            continue
        before = old.get(site, {})
        for key in sorted(set(entries) | set(before)):
            action = ""
            if key not in entries:
                action = "absent"
            elif key not in before:
                action = "added" if before else "baseline"
            elif entries[key]["revision"] != before[key]["revision"]:
                action = "changed"
            if action:
                item = entries.get(key) or before[key]
                yield dict(
                    site_id=site,
                    item=key,
                    change=action,
                    landing_url=item.get("landing_url") or sites[site]["entry_url"],
                    detail=item.get("detail", ""),
                )


def site_log(sites, receipts, inventory, today, reviews):
    counts = Counter(r["site_id"] for r in inventory.values() if not r["missing_since"])
    for key, site in sorted(sites.items()):
        record = receipts.get(key, {})
        mode = feeds.MODES.get(key, "manual")
        if site["group"] == "Other eukaryotes":
            status = "out_of_scope"
        elif site["evidence"] == "retired":
            status = "retired"
        elif record.get("error"):
            status = "failed"
        elif not record:
            status = "manual" if mode == "manual" else "unchecked"
        elif due(record, today):
            status = "due"
        elif mode == "files" and not record.get("targets"):
            status = "no_targets"
        elif record.get("pending"):
            status = "backlog"
        else:
            status = "checked"
        review = reviews.get(key, {})
        next_due = next_date(record)
        if status == "manual":
            next_due = "review"
            if review:
                when = date.fromisoformat(review["checked_on"]) + INTERVAL
                next_due = str(when)
                if when > today:
                    status = "manual_" + review["result"]
        yield {
            **site,
            **record,
            **review,
            "method": mode,
            "status": status,
            "records": counts[key],
            "next_due": next_due,
        }


def discovery(stash, sites):
    known, unknown = defaultdict(set), defaultdict(list)
    for key, site in sites.items():
        known[source_guide.domain(site["entry_url"])].add(key)
    leads = {}
    for r in table(SURVEY / "deposit_leads.tsv"):
        doi = r["source_doi"].lower()
        key = "survey:" + feeds.digest([doi, r["landing_url"], r["organism_name"]])[:16]
        leads[key] = dict(
            lead_id=key,
            source=r["source"],
            source_doi=doi,
            title=r["organism_name"],
            landing_url=r["landing_url"],
            host=source_guide.domain(r["landing_url"]),
            updated="",
        )
    leads.update(stash["leads"])
    for key, row in sorted(leads.items()):
        host = row["host"]
        row["known_sites"] = triage.joined(known.get(host, ()))
        row["title"] = triage.cell(row["title"])
        if host and host != "doi.org" and not row["known_sites"]:
            unknown[host].append(row["landing_url"])
    hosts = [dict(host=h, records=len(v), example=v[0]) for h, v in sorted(unknown.items())]
    return leads, hosts


def ncbi_changes(before, after):
    for acc in sorted(set(before) | set(after)):
        old, new = before.get(acc, {}), after.get(acc, {})
        if old != new:
            diff = [f for f in feeds.REPORT_FIELDS if old.get(f, "") != new.get(f, "")]
            yield dict(
                accession=acc,
                change="added" if not old else "absent" if not new else "changed",
                organism=(new or old)["Organism Name"],
                old_status=old.get("Assembly Status", ""),
                status=new.get("Assembly Status", ""),
                level=new.get(feeds.LEVEL, ""),
                fields=";".join(diff) if old and new else "",
            )


def link_changes(before, after):
    for site, pages in sorted(after.items()):
        if feeds.MODES[site] != "links":
            continue
        for page, data in pages.items():
            old = before.get(site, {}).get(page, {})
            left, right = set(old.get("links", ())), set(data.get("links", ()))
            for target in sorted(left ^ right):
                yield dict(
                    site_id=site,
                    page=page,
                    target=target,
                    change="baseline" if "links" not in old else "added" if target in right else "absent",
                )


def outputs(
    dest,
    today,
    sites,
    stash,
    inventory,
    reference,
    checked,
    previous,
    prior_indexes,
    prior_leads,
    prior_ncbi,
    prior_watch,
    tax,
    prior_work=None,
    chrom=None,
    lengths=None,
):
    """All review exports describe the same immutable snapshot."""

    def save(name, fields, rows):
        write(dest / f"{name}.tsv", fields, rows)

    save("inventory", triage.PROVENANCE + triage.RAW, (inventory[k] for k in sorted(inventory)))
    save("ncbi", feeds.REPORT_FIELDS, (reference[k] for k in sorted(reference)))
    reference_delta = list(ncbi_changes(prior_ncbi, reference)) if prior_ncbi else []
    save(
        "ncbi_changes",
        "accession change organism old_status status level fields".split(),
        reference_delta,
    )
    save(
        "link_changes",
        "site_id page target change".split(),
        link_changes(prior_indexes, stash["indexes"]),
    )
    log = list(site_log(sites, stash["feeds"], inventory, today, stash.get("site_checks", {})))
    save("sites", SITE_FIELDS, log)
    save(
        "manual",
        SITE_FIELDS,
        [
            s
            for s in log
            if s["status"]
            not in (
                "retired",
                "out_of_scope",
                "manual_unchanged",
                "manual_changed",
                "manual_gated",
                "manual_unavailable",
            )
            and (s["status"] != "checked" or s["method"] in {"links", "index"})
        ],
    )
    index = list(index_changes(prior_indexes, stash["indexes"], sites))
    save("index_changes", INDEX_FIELDS, index)
    leads, hosts = discovery(stash, sites)
    triage.lead_hints(leads, tax, reference)
    datasets, files = deposits.tables(stash["indexes"])
    save("deposits", deposits.FIELDS, datasets)
    save("file_leads", deposits.FILES, files)
    pending = {
        (s, k): row
        for s, items in stash["indexes"].items()
        for k, row in items.items()
        if row.get("detail") == "pending"
    }
    save(
        "pending",
        ["site_id", "item", "landing_url", "issue"],
        (
            dict(site_id=s, item=k, landing_url=r["landing_url"], issue=r.get("issue", "budget"))
            for (s, k), r in sorted(pending.items())
        ),
    )
    save("leads", feeds.LEAD_FIELDS, (leads[k] for k in sorted(leads)))
    save("new_hosts", ["host", "records", "example"], hosts)
    save(
        "lead_changes",
        feeds.LEAD_FIELDS,
        (leads[k] for k in sorted(leads) if leads[k] != prior_leads.get(k)),
    )
    issue = {s["site_id"] for s in log if s["status"] in ("failed", "due")}
    for k, row in checked.items():
        site = row["site_id"]
        keys = [k, row["source_doi"].lower()]
        if site == "figshare":
            keys.append(row["source_id"])
        waiting = any((site, key) in pending for key in keys if key)
        row["refresh_hold"] = "pending" if waiting else "stale" if site in issue else ""
    columns = list(
        dict.fromkeys(
            triage.RESULT + ["refresh_hold"] + triage.PROVENANCE + dedup.RESULT_COLUMNS + triage.RAW
        )
    )
    save("screen", columns, checked.values())
    links = list(triage.review_links(checked, reference, tax))
    audit = list(match_checks.audit(checked, reference, chrom, lengths, tax, links))
    save("match_checks", match_checks.FIELDS, audit)
    conflicts = [r for r in checked.values() if r["shared_file_ids"]]
    save("shared_files", columns, conflicts)
    changes = list(triage.changes(previous, checked))
    save("changes", CHANGE_FIELDS, changes)
    save("unresolved", columns, (v for v in checked.values() if v["queue"] == "unresolved"))
    save("review_links", triage.REVIEW_LINKS, links)
    save("decisions", triage.DECISIONS, stash.get("decisions", {}).values())
    cohort = list(triage.watch(stash.get("cohort", {}), checked, reference))
    comparison_counts = relationships.export(
        save,
        checked,
        reference,
        stash.get("comparisons", []),
        prior_work,
        cohort,
        audit=audit,
    )
    save("watch", triage.TRACKING, cohort)
    watch_delta = [
        dict(r, previous_status=prior_watch.get(r["group"], {}).get("status", ""))
        for r in cohort
        if prior_watch and r != prior_watch.get(r["group"])
    ]
    save("watch_changes", ["previous_status"] + triage.TRACKING, watch_delta)
    candidates = [r for r in checked.values() if r["queue"] == "candidate" and not r["refresh_hold"]]
    catalog.write(candidates, dest / "candidates.tsv")
    distinct = [
        r
        for r in checked.values()
        if r["disposition"] == "distinct"
        and not r["refresh_hold"]
        and r["level"] in dedup.CHROMOSOME_LEVELS
    ]
    catalog.write(distinct, dest / "distinct.tsv")
    active, groups = triage.current_groups(reference)
    counts = dict(
        **comparison_counts,
        **ena.export(save, stash["indexes"].get("ena", {}), reference),
        ncbi_changes=len(reference_delta),
        watch_changes=len(watch_delta),
        current_accessions=len(active),
        reciprocal_pair_groups=len(set(groups.values())),
        external_records=len(checked),
        shared_file_records=len(conflicts),
        candidates=len(candidates),
        distinct=len(distinct),
        pending=len(pending),
        queues=dict(Counter(v["queue"] for v in checked.values())),
        changed_records=len(changes),
        watch_groups=len(cohort),
        deposits=len(datasets),
        file_leads=len(files),
        hosts_to_check=len(hosts),
        leads=len(leads),
        sites=dict(Counter(v["status"] for v in log)),
    )
    summary = [
        f"# Genome sources · {today}",
        "",
        f"The NCBI listing contains {len(active):,} current accessions, including humans. "
        f"Collapsing reciprocal GenBank and RefSeq pairs gives {len(set(groups.values())):,} groups.",
        "",
        f"The external inventory has {len(checked):,} catalog IDs. {len(changes):,} entered or changed "
        f"since the last snapshot. {len(candidates):,} are candidates for review after refresh holds.",
        "These are source records. Multiple releases and copies can refer to the same genome.",
        "",
        f"See match_index.tsv for the numbered checks and outcomes on {counts['indexed_pairs']:,} "
        "source–target pairs, including leads and previous comparisons.",
        "",
        f"Of {counts['comparisons']:,} comparison records, {counts['stale_comparisons']:,} need "
        f"a recheck. {counts['proposed_sources']:,} source IDs have a proposed release. "
        "See relationship_work.tsv for holds and next steps. Proposals do not change intake.",
        "",
        f"{len(conflicts):,} records share a file URL or checksum across taxa, samples or haplotypes. "
        "Check shared_files.tsv for possible file mix-ups or shared bundles.",
        "",
        "## External records",
        "",
        "| Queue | Records |",
        "|---|---:|",
        *(f"| {k} | {v:,} |" for k, v in sorted(counts["queues"].items())),
        "",
        f"See unresolved.tsv for reasons and next checks. The separate watch list has {len(cohort):,} groups.",
        f"{len(watch_delta):,} groups changed in watch_changes.tsv. See ncbi_changes.tsv for "
        f"{len(reference_delta):,} reference changes after the first baseline.",
        "",
        "## Source checks",
        "",
        "| Status | Sites |",
        "|---|---:|",
        *(f"| {k} | {v} |" for k, v in sorted(counts["sites"].items())),
        "",
        f"Review {len(pending):,} pending metadata records and {len(hosts):,} unlisted hosts.",
        f"The file index covers {len(datasets):,} tracked DOIs with {len(files):,} sequence or archive leads.",
        "Check sites.tsv for the scope of each reader and its last successful date. "
        "A link change or DOI is a lead. No downloads or changes to Chrombase were made.",
        "",
    ]
    (dest / "summary.md").write_text("\n".join(summary), encoding="utf-8")
    dump(dest / "state.json", stash)
    return counts


def previous_run(state):
    path = state / "current"
    if not path.exists() and not path.is_symlink():
        return {}
    manifest = read_json(path / "manifest.json")
    if manifest["schema"] != SCHEMA:
        raise ValueError("Unsupported snapshot schema")
    if any(checksum(path / p) != expected for p, expected in manifest["files"].items()):
        raise ValueError("A previous snapshot was modified. Restore it before continuing.")
    return manifest


def save_run(state, manifest, *args):
    """Commit by replacing one symlink after writing and hashing every file on the same filesystem."""
    with TemporaryDirectory(dir=state, prefix=".prepare-") as tmp:
        folder = Path(tmp) / "snapshot"
        folder.mkdir(mode=0o700)
        manifest["counts"] = outputs(folder, *args)
        manifest["files"] = {p.name: checksum(p) for p in folder.iterdir()}
        dump(folder / "manifest.json", manifest)
        name = manifest["started"].replace(":", "").replace("+0000", "Z")
        folder.rename(state / name)
        link = Path(tmp) / "current"
        link.symlink_to(name, target_is_directory=True)
        os.replace(link, state / "current")


def status(manifest, today):
    if not manifest:
        print("No snapshot. Initial refresh due.")
        return
    receipts = manifest["feeds"]
    due_now = [site for site in feeds.MODES if due(receipts.get(site, {}), today)]
    print(f"Snapshot {manifest['started']} · {len(due_now)} readers due or unchecked")
    for site, receipt in sorted(receipts.items()):
        print(
            site,
            "last",
            receipt.get("last_success", "never"),
            "next",
            next_date(receipt),
            "pending",
            receipt.get("pending", 0),
            receipt.get("error", ""),
        )
    if due_now:
        print("Due", ", ".join(sorted(due_now)))


def refresh(args, now, client=None):
    state, today = args.state, now.date()
    current = state / "current"
    retry_reference = state / ".retry-ncbi"
    old = previous_run(state)
    if args.status:
        status(old, today)
        if retry_reference.exists():
            print("NCBI refresh failed after the last reference check. Retry due.")
        return 0
    sites, _ = source_guide.tables()
    paths = inputs(args)
    hashes = {k: checksum(p) for k, p in paths.items()}
    hashes["readers"] = feeds.digest(
        [
            checksum(Path(m.__file__))
            for m in (
                feeds,
                deposits,
                relationships,
                match_checks,
                triage,
                taxonomy,
                dedup,
                catalog,
                feeds.oceanomics,
                feeds.coraldb,
                feeds.figshare,
                feeds.dnazoo,
                feeds.gwh,
            )
        ]
        + [checksum(Path(__file__))]
    )
    selected = set(args.feed or feeds.MODES) if args.live else set()
    if not args.ncbi_listing:
        selected.add("ncbi")
    else:
        selected.discard("ncbi")
    receipts = old.get("feeds", {})
    tasks = [
        s
        for s in feeds.MODES
        if s in selected
        and (
            (args.force and (not args.feed or s in args.feed))
            or due(receipts.get(s, {}), today)
            or (s == "ncbi" and (old.get("reference") != "live" or retry_reference.exists()))
        )
    ]
    if old and not tasks and not args.force and hashes == old["inputs"] and not due(old, today):
        print("Already current. No requests or new snapshot.")
        return 2 if any(r.get("error") for r in receipts.values()) else 0

    def previous(name, key):
        return unique(table(current / f"{name}.tsv"), key) if old else {}

    inventory = previous("inventory", "catalog_id")
    checked_before = previous("screen", "catalog_id")
    stash = read_json(current / "state.json") if old else {"indexes": {}, "feeds": {}, "leads": {}}
    prior_indexes = dict(stash["indexes"])
    local_data(paths, hashes, sites, stash, inventory, today)
    reference = None
    if args.ncbi_listing:
        reference = feeds.listing(table(args.ncbi_listing))
    elif "ncbi" not in tasks:
        reference = feeds.listing(table(current / "ncbi.tsv"))
    client = client or feeds.PublicMetadata()
    for site in tasks:
        print(f"Checking {site}", flush=True)
        try:
            result = feed_update(site, client, today, sites, stash, inventory, args.detail_limit)
        except ValueError:
            if site == "ncbi":
                retry_reference.touch()
            raise
        if site == "ncbi":
            reference = result
    chrom = dedup.load_chromosome_map(args.chromosome_map) if args.chromosome_map else {}
    lengths = {}
    for path in args.lengths:
        for row in table(path, ("catalog_id", "lengths")):
            values = sorted((int(v) for v in row["lengths"].split(",") if v), reverse=True)
            if row["catalog_id"] in lengths or (values and min(values) <= 0):
                raise ValueError("Invalid or duplicate chromosome lengths")
            lengths[row["catalog_id"]] = values
    tax = taxonomy.Taxonomy(args.taxdump)
    checked = triage.screen(
        inventory,
        reference,
        tax,
        sites,
        chrom,
        lengths,
        stash.get("decisions", {}),
        stash.get("cohort"),
        stash.get("indexes"),
    )
    manifest = dict(
        schema=SCHEMA,
        started=now.isoformat(timespec="microseconds"),
        last_success=str(today),
        reference="file" if args.ncbi_listing else "live",
        previous=current.readlink().name if old else "",
        feeds=stash["feeds"],
        inputs=hashes,
        attempted=tasks,
    )
    save_run(
        state,
        manifest,
        today,
        sites,
        stash,
        inventory,
        reference,
        checked,
        checked_before,
        prior_indexes,
        previous("leads", "lead_id"),
        previous("ncbi", feeds.ACC_KEY),
        previous("watch", "group"),
        tax,
        previous("relationship_work", "catalog_id")
        if "relationship_work.tsv" in old.get("files", {})
        else None,
        chrom,
        lengths,
    )
    if "ncbi" in tasks and retry_reference.exists():
        retry_reference.unlink()
    print(json.dumps(manifest["counts"], sort_keys=True))
    print("Open", current / "summary.md")
    return 2 if any(r.get("error") for r in stash["feeds"].values()) else 0


def parser():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument(
        "--state", required=True, type=Path, help="private state directory outside the checkout"
    )
    p.add_argument(
        "--status", action="store_true", help="show due readers without making network requests"
    )
    p.add_argument("--live", action="store_true", help="request public metadata for due readers")
    p.add_argument(
        "--feed",
        choices=sorted(feeds.MODES),
        action="append",
        metavar="SITE",
        help="limit live sources by site ID, repeatable",
    )
    p.add_argument("--taxdump", type=Path, help="directory containing NCBI nodes.dmp and names.dmp")
    p.add_argument("--ncbi-listing", type=Path, help="use a local NCBI TSV instead of querying NCBI")
    p.add_argument("--chromosome-map", type=Path)
    p.add_argument(
        "--comparisons", type=Path, help="replace local comparison evidence with this TSV"
    )
    p.add_argument(
        "--lengths", type=Path, action="append", default=[], help="external length TSV, repeatable"
    )
    p.add_argument(
        "--catalog", action="append", default=[], metavar="NAME=TSV", help="import a catalog, repeatable"
    )
    p.add_argument("--watchlist", type=Path, help="track a previously grouped unresolved TSV separately")
    p.add_argument("--site-checks", type=Path, help="dated manual source review log")
    p.add_argument("--decisions", type=Path, help="replace the local reviewer decisions with this TSV")
    p.add_argument(
        "--detail-limit", type=int, default=50, help="max details per directory or deposit reader"
    )
    p.add_argument(
        "--force", action="store_true", help="run even if the seven-day interval has not elapsed"
    )
    return p


def main(argv=None):
    p = parser()
    args = p.parse_args(argv)
    if args.state.resolve() == ROOT or ROOT in args.state.resolve().parents:
        p.error("Keep snapshots outside the public checkout")
    if not args.status and (not args.taxdump or not (args.live or args.ncbi_listing)):
        p.error("Supply --taxdump and either --live or --ncbi-listing")
    if (args.feed and not args.live) or args.detail_limit < 0:
        p.error("--feed needs --live and --detail-limit must be nonnegative")
    if args.status and not args.state.exists():
        status({}, datetime.now(timezone.utc).date())
        return 0
    args.state.mkdir(parents=True, mode=0o700, exist_ok=True)
    try:
        with (args.state / ".lock").open("a") as lock:
            fcntl.flock(lock, fcntl.LOCK_EX | fcntl.LOCK_NB)
            return refresh(args, datetime.now(timezone.utc))
    except BlockingIOError:
        print("Another refresh is running.", file=sys.stderr)
    except (OSError, ValueError, KeyError, csv.Error) as exc:
        print("Refresh stopped.", exc, file=sys.stderr)
    return 1


if __name__ == "__main__":
    sys.exit(main())
