"""Recheck individual external releases using Chrombase's normal taxonomy and duplicate checks."""

from collections import defaultdict
import re

from external_genomes import catalog, dedup, taxonomy
from validation.genome_sources import deposits, feeds

EXTRA = (
    "origin reported_mb access metadata_url genome_file genome_sha256 other_genome_urls "
    "annotation_file other_annotation_urls alternate_url stats_url haplotype specimen file_stamp"
).split()
RAW = catalog.COLUMNS + EXTRA
PROVENANCE = "site_id channel first_seen last_seen missing_since".split()
RESULT = (
    "catalog_id source organism_name species_id level queue reason next_check comparison_accessions "
    "ncbi_example ncbi_groups landing_url genome_url terms policy_url review_key disposition newer_catalog_ids "
    "shared_file_ids shared_file_fields shared_file_conflicts"
).split()
DECISIONS = "catalog_id review_key decision accession evidence_url".split()
ALIASES = {
    "DNA Zoo": "dnazoo",
    "KAIKObase": "kaiko",
    "CaltechDATA": "caltech",
    "NHGRI HydraAEP": "hydraaep",
    "OIST Marine Genomics": "oist",
    "reefgenomics": "reef",
    "SIMRbase": "simr",
    "Stowers bats": "stowersbats",
}


def cell(value):
    return re.sub(r"[\x00-\x1f\x7f]+", " ", "" if value is None else str(value)).strip()


def prepare(record, sites, channel, today, before=None):
    row = {field: cell(record.get(field)) for field in RAW}
    key, name = row["catalog_id"], row["source"]
    site = record.get("site_id") or ALIASES.get(name, name.lower())
    if site not in sites:
        site = next((k for k, r in sites.items() if r["source"].casefold() == name.casefold()), "")
    if not key or not name or site not in sites or (before and site != before["site_id"]):
        raise ValueError("An assembly must have a stable ID and a registered source")
    if (
        before
        and channel.startswith("file/")
        and before["channel"].startswith("file/")
        and before["channel"] != channel
    ):
        raise ValueError("Repeated catalog ID across local imports")
    # Imported checked catalogs may contain old taxon calls. Recompute them with this run's dump.
    for field in ("ncbi_taxid", "lineage_metazoa", "taxid_method"):
        row[field] = ""
    if row["total_length"] and not row["total_length"].isdigit():
        raise ValueError("Expected an exact integer span in bp or an empty cell")
    row["source_id"] = row["source_id"] or key.partition(":")[2]
    if before and channel == "live" and before["channel"] in ("seed", "live"):
        # These two indexes omit manually checked chromosome counts and citations.
        if site in {"lepbase", "insectbase"} and all(
            row[k] == before[k] for k in ("organism_name", "insdc_mentions", "level")
        ):
            for field in ("doi", "notes", "chromosome_count", "level_evidence", "origin"):
                if field not in record:
                    row[field] = before[field]
    row.update(
        site_id=site,
        channel=channel,
        first_seen=before["first_seen"] if before else str(today),
        last_seen=str(today),
        missing_since="",
    )
    return row


def current_groups(listing):
    """Pair only reciprocal current GenBank and RefSeq records. Retain both accessions as evidence."""
    active = {k: v for k, v in listing.items() if v["Assembly Status"] == "current"}
    groups = {}
    for acc, row in active.items():
        pair = row[feeds.PAIR]
        if pair and pair[:3] != acc[:3] and active.get(pair, {}).get(feeds.PAIR) == acc:
            groups[acc] = min(acc, pair)
        else:
            groups[acc] = acc
    return active, groups


def joined(values):
    return ";".join(sorted(set(filter(None, values))))


def decide(row, active, groups, taxa, by_taxon, by_span, old_versions):
    """A species, a project, or an approximate length by itself never establishes identity."""
    key = row["catalog_id"]
    sp = row["species_id"]
    level = row["level"]
    screen = row["dedup_class"]
    refs = set(re.findall(r"\bGC[AF]_\d{9}\.\d+\b", row["insdc_mentions"]))
    draft = row["derived_from"]
    candidates = set(row["matched_ncbi"].split(";")) - {""}
    accessions = by_taxon.get(sp, ())
    related = {a for a in accessions if active[a][feeds.LEVEL] in dedup.CHROMOSOME_LEVELS}
    cited = refs.intersection(active)
    lower = cited - related
    historical = refs - cited
    other = {a for a in cited | {draft} | candidates if a in active and taxa[a] != sp}
    same_size = by_span.get(row["total_length"], set())
    alt = {a for a in same_size if taxa[a] != sp}
    row["comparison_accessions"] = joined(refs | candidates | other | alt | {draft})
    row["ncbi_example"] = min(related or accessions, default="")
    row["ncbi_groups"] = str(len({groups[a] for a in accessions}))
    if row["missing_since"]:
        return (
            "missing",
            "absent_from_index",
            "Recheck the source and release history before retiring this record",
        )
    if row["claimed_level"] == "transcriptome":
        return "excluded", "transcriptome", "Not a nuclear assembly"
    if row["lineage_metazoa"] == "False" or sp == "9606" or screen in {"too_small", "older_version"}:
        return "excluded", "human" if sp == "9606" else screen, "Outside the current intake rules"
    if key in old_versions:
        return "excluded", "older_version", "Check the newer deposit and its file list"
    if not sp or row["taxid_method"].split(" (")[0].endswith(" only"):
        return "taxonomy", "species_unverified", "Verify the species and specimen against the source"
    if other:
        return "unresolved", "different_taxon", "Compare the named taxon, source draft and specimen"
    if historical:
        return (
            "unresolved",
            "accession_not_current",
            "Trace the version history and replacement in the archive",
        )
    if lower and level in dedup.CHROMOSOME_LEVELS:
        return (
            "unresolved",
            "lower_level_citation",
            "Distinguish the underlying draft from later scaffolding",
        )
    if cited and len({groups[a] for a in cited}) == 1 and row["origin"].upper() in ("NCBI", "INSDC"):
        if row["total_length"] and all(
            active[a][feeds.TOTAL] and active[a][feeds.TOTAL] != row["total_length"] for a in cited
        ):
            return (
                "unresolved",
                "span_conflict",
                "Check sequence inclusions, lengths and release versions",
            )
        # A sample can support several assemblies, including distinct haplotypes.
        # Show the version the source actually cites for this archive link.
        row["ncbi_example"] = min(cited)
        return (
            "archive_link",
            "current_archive_index",
            "Confirm the named release before selecting the NCBI copy",
        )
    if level not in dedup.CHROMOSOME_LEVELS:
        if level in {"Contig", "Scaffold"}:
            return "lower_level", "below_chromosome", "Watch for a chromosome-scale release"
        return "ungraded", "missing_level", "Find an assembly report or primary publication"
    if cited or candidates or screen.startswith(("duplicate_", "probable_duplicate")):
        return "unresolved", "possible_match", "Verify the release, haplotype and sample behind the match"
    if related:
        if row["checks_possible"] == "none":
            return "unresolved", "no_comparison", "Find an assembly identifier or exact length report"
        return (
            "unresolved",
            "same_species",
            "Compare samples, versions, haplotypes and chromosome lengths",
        )
    if alt:
        return (
            "unresolved",
            "span_other_taxon",
            "Check taxonomy and sample identities behind the same total",
        )
    if row["origin"] and row["origin"].lower() != row["source"].lower() and not row["genome_url"]:
        return (
            "unresolved",
            "external_attribution",
            "Check the original provider release before counting a portal copy",
        )
    if screen in ("same_species_lower_level", "new_species"):
        return (
            "candidate",
            screen,
            "Verify terms, animal identity, assembly level and other external copies",
        )
    return "unresolved", screen, "Review the duplicate evidence and release history"


def newer_releases(rows):
    """Find newer provider versions without assuming that the files or specimens match."""
    versions = {}
    active = defaultdict(lambda: defaultdict(list))
    for row in rows:
        if row["source"] == "GWH":
            base, version = dedup._version(row)
        elif row["source"] == "figshare" and row["source_version"].isdigit():
            base, version = row["source_id"], int(row["source_version"])
        else:
            continue
        if base:
            origin = row["source"], base
            key = row["catalog_id"]
            versions[key] = (origin, version)
            if not row["missing_since"]:
                active[origin][version].append(key)
    newest = {origin: max(releases) for origin, releases in active.items()}
    return {
        key: active[origin][newest[origin]]
        for key, (origin, version) in versions.items()
        if newest.get(origin, -1) > version
    }


def shared_files(present):
    """Check a shared object against taxa, samples and haplotype labels, including bundles."""
    by_file = defaultdict(list)
    for row in present:
        for field, width in (("genome_url", 0), ("genome_md5", 32), ("genome_sha256", 64)):
            value = row.get(field, "").strip()
            if width:
                value = value.lower()
                if len(value) != width or not re.fullmatch(r"[0-9a-f]+", value):
                    continue
            elif not value:
                continue
            by_file[field, value].append(row)
    conflicts = defaultdict(list)
    for (field, _), members in by_file.items():
        if len(members) < 2:
            continue
        for row in members:
            for peer in members:
                if peer is row:
                    continue
                for k in ("species_id", "ncbi_taxid", "biosample", "specimen", "haplotype"):
                    if row.get(k) and peer.get(k) and row[k] != peer[k]:
                        conflicts[row["catalog_id"]].append((field, peer["catalog_id"], k, peer[k]))
    return {k: sorted(v) for k, v in conflicts.items()}


def screen(inventory, listing, tax, sites, chrom, lengths, decisions, cohort=None, indexes=None):
    """Preserve normal dedup fields verbatim. The separate queue is for human review only."""
    holds = {
        key: r["hold"] or "Open in the review cohort"
        for r in (cohort or {}).values()
        for key in r["catalog_ids"].split(";")
    }
    active, groups = current_groups(listing)
    by_taxon, by_span, taxa = defaultdict(list), defaultdict(set), {}
    for acc, record in active.items():
        sp = str(tax.species_of(int(record[feeds.TAXON])))
        by_taxon[sp].append(acc)
        taxa[acc] = sp
        if record[feeds.TOTAL]:
            by_span[record[feeds.TOTAL]].add(acc)
    # Re-evaluate even unchanged releases when their comparison evidence changes.
    pool_keys = {
        sp: feeds.digest([(active[a], chrom.get(a)) for a in sorted(ids)]) for sp, ids in by_taxon.items()
    }
    rows = [dict(inventory[k]) for k in sorted(inventory)]
    taxonomy.annotate(rows, tax)
    present = [r for r in rows if not r["missing_since"]]
    missing = [r for r in rows if r["missing_since"]]
    for subset in (present, missing):
        if subset:
            dedup.check(subset, list(active.values()), tax, chrom, lengths)
    for row in rows:
        row["species_id"] = str(tax.species_of(int(row["ncbi_taxid"]))) if row["ncbi_taxid"] else ""
    conflicts = shared_files(present)
    older = newer_releases(rows)
    for original in sorted(holds):
        for release in older.get(original, ()):
            holds.setdefault(release, "Check the earlier review group and compare the new release")

    for row in rows:
        key = row["catalog_id"]
        site = sites[row["site_id"]]
        row["newer_catalog_ids"] = joined(older.get(key, ()))
        sp = row["species_id"]
        peers = conflicts.get(key, [])
        row.update(
            terms=site["terms"],
            policy_url=site["policy_url"],
            disposition="",
            shared_file_ids=joined(p[1] for p in peers),
            shared_file_fields=joined(p[0] for p in peers),
            shared_file_conflicts=joined(p[2] for p in peers),
        )
        row["queue"], row["reason"], row["next_check"] = decide(
            row, active, groups, taxa, by_taxon, by_span, older
        )
        deposit = (indexes or {}).get(row["site_id"], {}).get(row["source_doi"].lower(), {})
        conflict = deposits.compare(row, deposit)
        if conflict and row["queue"] in {"candidate", "unresolved"}:
            row.update(
                queue="unresolved",
                reason=conflict,
                next_check="Compare the file, checksum and access with the current deposit",
            )
        if peers and row["queue"] == "candidate":
            row.update(
                queue="unresolved",
                reason="shared_file_conflict",
                next_check="Check the species, sample, haplotype and any member within a shared file",
            )
        if key in holds and row["queue"] == "candidate":
            row.update(queue="unresolved", reason="prior_review_hold", next_check=holds[key])
        row["review_key"] = feeds.digest(
            [
                *peers,
                holds.get(key, ""),
                row["newer_catalog_ids"],
                deposit.get("revision"),
                [inventory[key][k] for k in RAW],
                sp,
                row["reason"],
                row["terms"],
                row["policy_url"],
                pool_keys.get(sp),
                lengths.get(key),
                row["comparison_accessions"],
                row["other_source_matches"],
                [listing.get(a) for a in row["comparison_accessions"].split(";")],
            ]
        )
        if key in decisions:
            review = decisions[key]
            if review["review_key"] != row["review_key"]:
                row["disposition"] = "stale"
            elif row["queue"] in {"candidate", "unresolved"}:
                action = review["decision"]
                if action == "covered" and taxa.get(review["accession"]) != sp:
                    raise ValueError("A covered decision needs a current same-species accession")
                row["disposition"] = action
                row["queue"] = "reviewed"
                row["next_check"] = "Reopen if the release, terms or comparison evidence changes"
    return {r["catalog_id"]: r for r in rows}


WATCHLIST = (
    "group catalog_ids species species_id hold check_next landing_url same_species_example"
).split()
TRACKING = (
    WATCHLIST + "status missing_ids newer_catalog_ids compared_to queues reason current_evidence".split()
)


def watch(cohort, checked, listing):
    """Track a frozen group list separately. Never silently reassign membership or resolve a conflict."""
    for key, original in sorted(cohort.items()):
        ids = set(original["catalog_ids"].split(";"))
        members = [checked[i] for i in sorted(ids) if i in checked and not checked[i]["missing_since"]]
        missing = ids - {r["catalog_id"] for r in members}
        newer = sorted(
            {
                release
                for k in ids
                if k in checked
                for release in checked[k].get("newer_catalog_ids", "").split(";")
                if release and release not in ids
            }
        )
        candidates = joined(
            a
            for r in members
            for a in r["comparison_accessions"].split(";")
            if a in listing and listing[a]["Assembly Status"] == "current"
        )
        status = "open"
        if missing:
            status = "missing_members"
        elif all(r["queue"] == "reviewed" for r in members):
            status = "reviewed"
        elif original["hold"]:
            status = "conflict"
        elif any(r["species_id"] != original["species_id"] for r in members):
            status = "verify_taxon"
        elif newer:
            status = "newer_release"
        elif candidates or any(r["queue"] in {"candidate", "archive_link"} for r in members):
            status = "review_evidence"
        yield dict(
            original,
            status=status,
            missing_ids=joined(missing),
            newer_catalog_ids=joined(newer),
            compared_to=candidates,
            queues=joined(r["queue"] for r in members),
            reason=joined(r["reason"] for r in members),
            current_evidence=feeds.digest(
                [r["review_key"] for r in members] + [checked[k]["review_key"] for k in newer]
            ),
        )


def changes(before, after):
    """Separate provider edits, changes at NCBI and curation decisions."""
    for key, row in sorted(after.items()):
        old = before.get(key)
        labels = []
        if not old:
            labels.append("added")
        else:
            if bool(old["missing_since"]) != bool(row["missing_since"]):
                labels.append("absent" if row["missing_since"] else "returned")
            ignored = {"taxid_method", "ncbi_taxid", "lineage_metazoa", "organism_name"}
            if any(str(old[k]) != str(row[k]) for k in RAW if k not in ignored):
                labels.append("metadata")
            if row["review_key"] != old["review_key"]:
                labels.append("evidence")
            if row["queue"] != old["queue"]:
                labels.append("queue")
            if row["disposition"] != old["disposition"]:
                labels.append("review")
        if labels:
            yield dict(
                catalog_id=key,
                change=joined(labels),
                old_queue=(old or {}).get("queue", ""),
                queue=row["queue"],
                reason=row["reason"],
                organism_name=row["organism_name"],
                landing_url=row["landing_url"],
            )


def lead_hints(leads, tax, reference):
    """Use exact animal names from titles for prioritization only. Never infer a build from a title."""
    covered = {
        tax.species_of(int(r[feeds.TAXON]))
        for r in reference.values()
        if r["Assembly Status"] == "current" and r[feeds.LEVEL] in dedup.CHROMOSOME_LEVELS
    }
    for row in leads.values():
        animals = set()
        for name in re.findall(r"\b[A-Z][a-z]{2,} [a-z]{2,}\b", row["title"]):
            taxid, method = tax.resolve(name)
            if (
                taxid
                and method != "genus only"
                and not tax.above_species(taxid)
                and tax.is_metazoan(taxid)
            ):
                sp = tax.species_of(taxid)
                if sp != 9606:
                    animals.add(sp)
        row["animal_taxa"] = joined(map(str, animals))
        row["without_ncbi_chromosome"] = joined(map(str, animals - covered))


REVIEW_LINKS = (
    "catalog_id organism_name species_id site_id queue reason level assembly_name genome_file landing_url "
    "species_url basis accession ncbi_status ncbi_organism ncbi_species_id ncbi_build ncbi_level "
    "ncbi_bp accession_url next_check refresh_hold total_length genome_bytes license terms policy_url"
).split()


def _build_spacing(label):
    """Normalize the delimiter in labels like Root_2.1 and Root2.1. Keep version digits intact."""
    return re.sub(r"(?<=[a-z])[_ -]+(?=\d)", "", label)


def review_links(checked, listing, tax):
    """Connect open records to possible comparisons without changing a single intake decision."""
    species, by_species, by_accession = {}, defaultdict(list), defaultdict(list)
    for acc, ref in listing.items():
        sp = str(tax.species_of(int(ref[feeds.TAXON])))
        species[acc] = sp
        if ref["Assembly Status"] == "current":
            by_species[sp].append(acc)
            by_accession[acc.partition(".")[0]].append(acc)

    for key in sorted(checked):
        row = checked[key]
        if row["queue"] not in {"unresolved", "ungraded"}:
            continue
        sp = row["species_id"]
        targets = defaultdict(set)
        for acc in row["comparison_accessions"].split(";"):
            if not feeds.ACC.fullmatch(acc):
                continue
            targets[acc].add("screen")
            ref = listing.get(acc, {})
            if ref.get("Assembly Status") == "current":
                continue
            # A suppressed RefSeq accession may have a current GenBank partner, or vice versa.
            # Require both archive records to point to one another, even for a review hint.
            pair = ref.get(feeds.PAIR)
            partner = listing.get(pair, {})
            if (
                partner.get("Assembly Status") == "current"
                and partner.get(feeds.PAIR) == acc
                and pair[:3] != acc[:3]
            ):
                targets[pair].add("current_partner")
            base, _, version = acc.partition(".")
            for other in by_accession[base]:
                if int(other.partition(".")[2]) > int(version):
                    targets[other].add("later_version")

        # A shared build label does not establish file equality. Preserve the original labels.
        build = row["assembly_name"].casefold()
        filename = row["genome_file"].casefold()
        for acc in by_species.get(sp, ()):
            name = listing[acc]["Assembly Name"].casefold()
            if len(name) < 4 or not any(c.isdigit() for c in name):
                continue
            if name == build:
                targets[acc].add("build_label")
            elif build and _build_spacing(name) == _build_spacing(build):
                targets[acc].add("label_separator")
            if filename and re.search(
                r"(?<![a-z0-9])" + re.escape(name) + r"(?![a-z0-9]|\.\d)", filename
            ):
                targets[acc].add("filename_label")
        if row["ncbi_example"] and not any(
            species.get(acc) == sp and listing[acc]["Assembly Status"] == "current" for acc in targets
        ):
            targets[row["ncbi_example"]].add("species_example")
        if not targets:
            targets[""].add("no_target")
        for acc, basis in sorted(targets.items()):
            ref = listing.get(acc, {})
            yield dict(
                row,
                species_url=f"https://www.ncbi.nlm.nih.gov/datasets/genome/?taxon={sp}" if sp else "",
                basis=joined(basis),
                accession=acc,
                ncbi_status=ref.get("Assembly Status", "outside_listing" if acc else ""),
                ncbi_organism=ref.get("Organism Name", ""),
                ncbi_species_id=species.get(acc, ""),
                ncbi_build=ref.get("Assembly Name", ""),
                ncbi_level=ref.get(feeds.LEVEL, ""),
                ncbi_bp=ref.get(feeds.TOTAL, ""),
                accession_url=f"https://www.ncbi.nlm.nih.gov/datasets/genome/{acc}/" if acc else "",
            )
