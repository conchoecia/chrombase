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
    if "span_other_taxon" in bases:
        yield (
            "exact_span",
            row["total_length"],
            ref[feeds.TOTAL],
            "Equal bp with different species assignments",
            "check_taxonomy",
        )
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


def screen(checked, listing, chrom, lengths, tax):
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
        for acc in row["comparison_accessions"].split(";"):
            ref = listing.get(acc, {})
            if (
                row["total_length"]
                and ref.get("Assembly Status") == "current"
                and row["total_length"] == ref[feeds.TOTAL]
                and str(tax.species_of(int(ref[feeds.TAXON]))) != row["species_id"]
            ):
                targets[acc].add("span_other_taxon")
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


def _suggestions(row, link, listing):
    """A review link can be an example or relative, including several reasons for one lead."""
    acc = link["accession"]
    for hint in link["basis"].split(";"):
        if hint in ("no_target", "screen"):
            continue
        if hint == "species_example":
            yield hint, row["species_id"], link["ncbi_species_id"], "Same species only"
        elif hint in ("build_label", "label_separator", "filename_label"):
            field = "genome_file" if hint == "filename_label" else "assembly_name"
            rule = {
                "build_label": "Same build label ignoring case",
                "label_separator": "Same build label after normalizing separators",
                "filename_label": "Build label in filename with token boundaries",
            }[hint]
            yield hint, row[field], link["ncbi_build"], rule
        elif hint in ("current_partner", "later_version"):
            for old in row["comparison_accessions"].split(";"):
                if (
                    not feeds.ACC.fullmatch(old)
                    or listing.get(old, {}).get("Assembly Status") == "current"
                ):
                    continue
                if hint == "current_partner":
                    if listing[acc].get(feeds.PAIR) == old:
                        yield hint, old, acc, "Reciprocal GenBank and RefSeq partners"
                elif old.partition(".")[0] == acc.partition(".")[0] and int(old.partition(".")[2]) < int(
                    acc.partition(".")[2]
                ):
                    yield hint, old, acc, "Later version of the same accession"
        else:
            raise ValueError(f"Unknown review link basis {hint}")


def audit(checked, listing, chrom, lengths, tax, links):
    """Log screen evidence and distinguish additional hints used in the review queue."""
    yield from screen(checked, listing, chrom, lengths, tax)
    for link in links:
        row = checked[link["catalog_id"]]
        for method, left, right, rule in _suggestions(row, link, listing):
            yield _line(
                row,
                link["accession"],
                "suggestion",
                [method],
                method,
                left,
                right,
                rule,
                "review_only",
                link["accession_url"],
            )


PAIR_FIELDS = (
    "catalog_id target positive_archive_screen source_cites_version archive_index_target "
    "proposal checks check_performed result "
    "comparison_states holds evidence_sha256 landing_url target_urls"
).split()


def pair_index(checked, audit_rows, comparisons, work):
    """Number the methods and results for each source and target, including failed rechecks."""
    pairs = defaultdict(list)
    archive_checks = set()
    cited = set()
    for row in audit_rows:
        key = row["catalog_id"], row["target"]
        kind = row["target_kind"]
        if kind == "archive":
            archive_checks.add(key)
            if row["check_performed"] == "named_release":
                cited.add(key)
        label = "review lead" if kind == "suggestion" else "metadata"
        method = f"{label} / {row['check_performed']} — {row['criterion']}"
        pairs[key].append((method, row["result"], "", "", row["target_url"]))
    hits = {
        (k, acc)
        for k, row in checked.items()
        for acc in filter(None, row.get("matched_ncbi", "").split(";"))
    }
    if not hits <= archive_checks:
        raise ValueError("A positive archive screen pair has no metadata check")
    expected = {
        (key, acc)
        for key, row in checked.items()
        for acc in re.findall(r"\bGC[AF]_\d{9}\.\d+\b", row.get("insdc_mentions", ""))
    }
    if not expected <= cited:
        raise ValueError("A cited version lacks a named release check")
    indexed = {key for key in cited if checked[key[0]].get("queue") == "archive_link"}
    sources = {k for k, row in checked.items() if row.get("queue") == "archive_link"}
    if sources != {k for k, _ in indexed}:
        raise ValueError("An archive index entry lacks a named release check")
    for row in comparisons:
        if not row["accession"]:
            continue  # A source-only finding has no counterpart.
        key = row["catalog_id"], row["accession"]
        state = row["state"]
        if row["reason"]:
            state += f" ({row['reason']})"
        method = f"{row['role']} / {row['finding']} — {row['check_performed']}"
        result = f"{state} — {row['result']}"
        pairs[key].append(
            (method, result, row["state"], row["evidence_sha256"], row["evidence_url"])
        )

    for (source, target), tests in sorted(pairs.items()):
        item = work.get(source, {})
        methods, results, states, digests, urls = zip(*sorted(tests))
        yield dict(
            catalog_id=source,
            target=target,
            positive_archive_screen="yes" if (source, target) in hits else "no",
            source_cites_version="yes" if (source, target) in cited else "no",
            archive_index_target="yes" if (source, target) in indexed else "no",
            proposal=target if target in item.get("proposal", "").split(";") else "",
            checks=len(tests),
            check_performed=" | ".join(f"[{i}] {v}" for i, v in enumerate(methods, 1)),
            result=" | ".join(f"[{i}] {v}" for i, v in enumerate(results, 1)),
            comparison_states=triage.joined(states),
            holds=item.get("flags", ""),
            evidence_sha256=triage.joined(digests),
            landing_url=checked.get(source, {}).get("landing_url", ""),
            target_urls=triage.joined(urls),
        )
