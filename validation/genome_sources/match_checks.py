"""One evidence row per positive screen test, including the exact target and test inputs."""

from collections import defaultdict
import re

from external_genomes import dedup
from validation.genome_sources import feeds, triage

FIELDS = (
    "catalog_id target target_kind basis check_performed source_value target_value "
    "criterion result review_key landing_url target_url"
).split()


def _ids(row, ref):
    """Report the actual shared token even when one project names several assemblies."""
    tokens = set(s.strip() for s in row["insdc_mentions"].split(";"))
    tokens.update(row[k].strip() for k in ("biosample", "bioproject"))
    for field in (feeds.ACC_KEY, feeds.WGS, feeds.SAMPLE, feeds.PROJECT):
        target = ref.get(field, "").strip()
        if target:
            for token in sorted(tokens - {""}):
                if token == target or (
                    field == feeds.WGS and token.split(".")[0] == target.split(".")[0]
                ):
                    yield field, token, target


def _archive_tests(row, ref, bases, chrom, lengths):
    acc = ref.get(feeds.ACC_KEY, "")
    if "named_release" in bases:
        yield "named_release", acc, acc, "Exact assembly version", "cited"
    if "derived_from" in bases:
        yield "draft", row["derived_from"], acc, "Source describes the input", "draft_only"
    if {"duplicate_declared", "lower_level"} & bases:
        for field, left, right in _ids(row, ref):
            rule = "WGS project stem" if field == feeds.WGS else "Exact identifier"
            yield "identifier", left, right, f"{field} · {rule}", "shared_identifier"
    if {"probable_duplicate_length", "lower_level"} & bases:
        a, b = dedup._int(row["total_length"]), dedup._int(ref.get(feeds.TOTAL))
        if a and b and abs(a - b) <= dedup.TOTAL_TOLERANCE * b:
            yield "total_length", a, b, f"Within {dedup.TOTAL_TOLERANCE:.2%} of NCBI bp", "close_span"
    if "duplicate_lengths" in bases:
        theirs = chrom[acc]
        source = lengths[row["catalog_id"]]
        count = dedup._int(row["chromosome_count"])
        top = source[:count] if count and count <= len(source) else source
        mine = top[: len(theirs)]
        if not dedup.lengths_match(mine, theirs):
            raise ValueError("Chromosome length evidence disagrees with duplicate screen")
        yield (
            "chromosome_lengths",
            ",".join(map(str, mine)),
            ",".join(map(str, theirs)),
            f"Longest {len(mine)} of {len(source)}. Each within {dedup.LENGTH_TOLERANCE:.2%} of larger",
            "close_lengths",
        )


def _line(row, target, kind, bases, method, left, right, rule, outcome, link):
    return dict(
        catalog_id=row["catalog_id"],
        target=target,
        target_kind=kind,
        basis=triage.joined(bases),
        check_performed=method,
        source_value=left,
        target_value=right,
        criterion=rule,
        result=outcome,
        review_key=row["review_key"],
        landing_url=row["landing_url"],
        target_url=link,
    )


def screen(checked, listing, chrom, lengths):
    """Reproduce each hit without promoting metadata, species examples or sample IDs to identity."""
    for key, row in sorted(checked.items()):
        targets = defaultdict(set)
        for acc in filter(None, row["matched_ncbi"].split(";")):
            targets[acc].add(row["dedup_class"])
        for clue in row["upgrades_ncbi"].split(";"):
            match = re.match(r"\s*(GC[AF]_\d{9}\.\d+)\s+\(", clue)
            if match:
                targets[match[1]].add("lower_level")
        for acc in re.findall(r"\bGC[AF]_\d{9}\.\d+\b", row["insdc_mentions"]):
            targets[acc].add("named_release")
        if feeds.ACC.fullmatch(row["derived_from"]):
            targets[row["derived_from"]].add("derived_from")
        for acc, bases in sorted(targets.items()):
            ref = listing.get(acc, {feeds.ACC_KEY: acc})
            tests = list(_archive_tests(row, ref, bases, chrom, lengths))
            if not tests:
                raise ValueError("A duplicate-screen hit has no matching evidence")
            url = f"https://www.ncbi.nlm.nih.gov/datasets/genome/{acc}/"
            for test in tests:
                yield _line(row, acc, "archive", bases, *test, url)
        for other in sorted(filter(None, row["other_source_matches"].split(";"))):
            peer = checked[other]
            yield _line(
                row,
                other,
                "source",
                ["other_source_matches"],
                "species_and_total_length",
                row["total_length"],
                peer["total_length"],
                f"Same species. Within {dedup.TOTAL_TOLERANCE:.2%} of larger total",
                "close_span",
                peer["landing_url"],
            )
        for other in sorted(filter(None, row["shared_file_ids"].split(";"))):
            peer = checked[other]
            for field in row["shared_file_fields"].split(";"):
                value, target = row[field], peer[field]
                if field != "genome_url":
                    value, target = value.lower(), target.lower()
                if value and value == target:
                    yield _line(
                        row,
                        other,
                        "source",
                        ["shared_file"],
                        field,
                        value,
                        target,
                        "Same locator or checksum with conflicting metadata",
                        "check_object",
                        peer["landing_url"],
                    )
