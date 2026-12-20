"""Recheck private assembly comparisons when either side of a relationship changes."""

from collections import defaultdict
import re

from validation.genome_sources import feeds, match_checks, source_guide, triage

COUNTS = "source_count source_bp archive_count archive_bp matched_count matched_bp".split()
FIELDS = (
    "catalog_id review_key accession archive_key role finding".split()
    + COUNTS
    + "check_performed result outstanding hold evidence_url evidence_sha256".split()
)
RESULT = FIELDS + "state reason archive_status".split()
WORK = (
    "catalog_id organism_name review_key queue proposal complete_records draft related "
    "alternative replacement checks flags next_action comparison_key"
).split()
GROUPS = (
    "group catalog_ids status proposal matching_members members untested_members "
    "complete_records flags next_actions"
).split()
KEYS = "accession archive_key status".split()
CHANGES = "catalog_id change old_action next_action old_proposal proposal".split()
FULL = {"same_records", "oriented_records"}
MEASURED = FULL | {"nuclear_only", "same_blocks", "partial", "partial_blocks"}
DESCRIPTIVE = {"metadata", "declaration", "inventory", "file_digest", "structure", "no_hit"}
ROLES = {"release", "draft", "related", "alternative", "replacement", "source"}
SHA = re.compile(r"[a-f0-9]{64}")


def archive_key(accession, listing):
    """A version cited outside the current listing is a dependency too."""
    row = listing.get(accession, {})
    partner = listing.get(row.get(feeds.PAIR))
    current = listing.get(row.get("current_accession"))
    return feeds.digest([accession, row, partner, current])


def _measurements(row):
    """Validate copy counts and spans without reading or inferring sequence."""
    if row["finding"] not in MEASURED:
        return not any(row[k] for k in COUNTS)
    if not all(re.fullmatch(r"[1-9][0-9]*", row[k]) for k in COUNTS):
        return False
    n, bp, m, ref, hits, shared = [int(row[k]) for k in COUNTS]
    # Every unpaired record has at least one base.
    if hits > min(n, m) or shared < hits:
        return False
    for size, span in ((n, bp), (m, ref)):
        if span - shared < size - hits or ((size == hits) != (span == shared)):
            return False
    if row["finding"] in FULL | {"same_blocks"}:
        return n == m == hits
    if row["finding"] == "nuclear_only":
        return n == hits < m
    return hits < max(n, m)


def evidence(rows, inventory):
    """One reviewed claim per source, accession and role. Keep unrelated objects separate."""
    result = {}
    for entry in rows:
        row = {k: entry[k] for k in FIELDS}
        key, acc, role = row["catalog_id"], row["accession"], row["role"]
        finding = row["finding"]
        if (
            key not in inventory
            or role not in ROLES
            or (key, acc, role) in result
            or not SHA.fullmatch(row["review_key"])
            or not SHA.fullmatch(row["evidence_sha256"])
            or not source_guide.domain(row["evidence_url"])
            or any(not row[k].strip() for k in ("check_performed", "result", "outstanding"))
            or not _measurements(row)
        ):
            raise ValueError("Invalid or repeated assembly comparison")
        if role == "source":
            if acc or row["archive_key"] or finding != "unresolved":
                raise ValueError("A source-only review cannot identify an archive version")
        elif (
            not feeds.ACC.fullmatch(acc)
            or not SHA.fullmatch(row["archive_key"])
            or finding not in MEASURED | DESCRIPTIVE
            or (
                role == "release"
                and finding in {"same_blocks", "partial", "partial_blocks", "structure", "no_hit"}
            )
        ):
            raise ValueError("Invalid version, role or evidence for an assembly comparison")
        result[key, acc, role] = row
    return [result[k] for k in sorted(result)]


def assess(rows, checked, keys):
    for row in rows:
        source = checked.get(row["catalog_id"], {})
        entry = keys.get(row["accession"], {})
        reasons = []
        if source.get("review_key") != row["review_key"]:
            reasons.append("source_review_changed")
        if entry.get("archive_key", "") != row["archive_key"]:
            reasons.append("archive_changed")
        if source.get("missing_since"):
            reasons.append("source_absent")
        if source.get("refresh_hold"):
            reasons.append("source_" + source["refresh_hold"])
        yield dict(
            row,
            state="stale" if reasons else "unchanged",
            reason=triage.joined(reasons),
            archive_status=entry.get("status", ""),
        )


def _action(row, checks, proposals, flags):
    if row.get("missing_since") or row.get("refresh_hold"):
        return "refresh_source"
    if any(r["state"] == "stale" for r in checks):
        return "recheck_evidence"
    if row.get("shared_file_ids"):
        return "check_object"
    if not checks:
        return "follow_screen"
    if len(proposals) > 1:
        return "compare_versions"
    if flags:
        return "review_hold"
    if proposals:
        if any(r["role"] == "release" and r["finding"] == "same_records" for r in checks):
            return "review_identity"
        return "verify_release"
    if any(r["role"] == "replacement" for r in checks):
        return "check_object"
    if any(r["role"] == "alternative" for r in checks):
        return "test_candidate"
    if any(r["role"] in {"draft", "related"} for r in checks):
        return "check_layout"
    return "seek_release"


def work(checked, comparisons):
    """Preserve the source ID regardless of support, holds or missing targets."""
    by_source = defaultdict(list)
    for r in comparisons:
        by_source[r["catalog_id"]].append(r)
    for key, row in sorted(checked.items()):
        checks = by_source[key]
        ids = defaultdict(set)
        flags = set()
        if row.get("shared_file_ids"):
            flags.add("shared_file_conflict")
        if row.get("newer_catalog_ids"):
            flags.add("newer_release")
        if row.get("refresh_hold"):
            flags.add("source_" + row["refresh_hold"])
        if row.get("missing_since"):
            flags.add("source_absent")
        for r in checks:
            for field in ("reason", "hold"):
                flags.update(filter(None, r[field].split(";")))
            if r["state"] == "stale":
                continue
            if r["archive_status"] not in {"", "current"}:
                flags.add(r["archive_status"])
            ids[r["role"]].add(r["accession"])
            if r["role"] == "release" and r["finding"] == "same_records":
                ids["complete_records"].add(r["accession"])
        if len(ids["release"]) > 1:
            flags.add("multiple_versions")
        item = {k: row[k] for k in ("catalog_id", "organism_name", "review_key", "queue")}
        item.update(
            proposal=triage.joined(ids["release"]),
            checks=str(len(checks)),
            flags=triage.joined(flags),
            next_action=_action(row, checks, ids["release"], flags),
        )
        for kind in ("complete_records", "draft", "related", "alternative", "replacement"):
            item[kind] = triage.joined(ids[kind])
        item["comparison_key"] = feeds.digest([item, checks])
        yield item


def changes(previous, current):
    for key in sorted(previous.keys() | current.keys()):
        old, new = previous.get(key, {}), current.get(key, {})
        if old.get("comparison_key") == new.get("comparison_key"):
            continue
        yield dict(
            catalog_id=key,
            change="added" if not old else "removed" if not new else "changed",
            old_action=old.get("next_action", ""),
            next_action=new.get("next_action", ""),
            old_proposal=old.get("proposal", ""),
            proposal=new.get("proposal", ""),
        )


def groups(watch, items):
    """An alias with missing or contradictory support must not inherit a group proposal."""
    for entry in watch:
        keys = sorted(set(entry["catalog_ids"].split(";")))
        rows = [items[k] for k in keys if k in items]
        flags = {flag for r in rows for flag in r["flags"].split(";") if flag}
        if entry["hold"]:
            flags.add("group_hold")
        missing = [k for k in keys if k not in items or items[k]["checks"] == "0"]
        proposals = {a for r in rows for a in r["proposal"].split(";") if a}
        n = sum(bool(r["proposal"]) for r in rows)
        complete = sum(bool(r["complete_records"]) for r in rows)
        common = len(proposals) == 1 and n == len(keys)
        actions = {r["next_action"] for r in rows}
        if entry["missing_ids"] or len(rows) != len(keys):
            status = "missing"
        elif actions & {"recheck_evidence", "refresh_source"}:
            status = "recheck"
        elif missing:
            status = "incomplete"
        elif not n:
            status = "no_proposal"
        elif not common:
            status = "compare_members"
        elif flags:
            status = "held"
        else:
            status = "proposed"
        yield dict(
            group=entry["group"],
            catalog_ids=entry["catalog_ids"],
            status=status,
            proposal=triage.joined(proposals) if status in {"held", "proposed"} else "",
            matching_members=n,
            members=len(keys),
            untested_members=triage.joined(missing),
            complete_records=complete,
            flags=triage.joined(flags),
            next_actions=triage.joined(actions),
        )


def export(save, checked, listing, evidence_rows, previous, watch=(), audit=None):
    accessions = set(listing) | {r["accession"] for r in evidence_rows if r["accession"]}
    keys = {
        a: dict(
            accession=a,
            archive_key=archive_key(a, listing),
            status=listing.get(a, {}).get("Assembly Status", "outside_listing"),
        )
        for a in sorted(accessions)
    }
    comparisons = list(assess(evidence_rows, checked, keys))
    items = {r["catalog_id"]: r for r in work(checked, comparisons)}
    delta = list(changes(previous, items)) if previous is not None else []
    cohort = list(groups(watch, items))
    pairs = (
        [] if audit is None else list(match_checks.pair_index(checked, audit, comparisons, items))
    )
    if audit is not None:
        save("match_index", match_checks.PAIR_FIELDS, pairs)
    save("relationship_groups", GROUPS, cohort)
    save("archive_keys", KEYS, keys.values())
    save("relationships", RESULT, comparisons)
    save("relationship_work", WORK, items.values())
    save("relationship_changes", CHANGES, delta)
    return dict(
        comparisons=len(comparisons),
        indexed_pairs=len(pairs),
        groups_with_proposal=sum(bool(r["proposal"]) for r in cohort),
        groups_to_recheck=sum(r["status"] == "recheck" for r in cohort),
        stale_comparisons=sum(r["state"] == "stale" for r in comparisons),
        proposed_sources=sum(bool(r["proposal"]) for r in items.values()),
        comparison_changes=len(delta),
    )
