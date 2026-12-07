"""Select miniprot hits and preserve the equally scoring family placements."""
import csv
import gzip


def family_of(query):
    return query.rsplit("_", 1)[0]


def read_hits(path):
    opener = gzip.open if str(path).endswith(".gz") else open
    with opener(path, "rt") as stream:
        for number, line in enumerate(stream, 1):
            if not line.strip() or line.startswith("#"):
                continue
            fields = line.rstrip("\n").split("\t")
            if len(fields) < 12:
                raise ValueError(f"{path}:{number}: expected 12 PAF columns")
            if fields[5] == "*":
                continue
            scores = {tag[:2]: int(tag[5:]) for tag in fields[12:]
                      if tag.startswith(("AS:i:", "ms:i:"))}
            if scores.keys() != {"AS", "ms"}:
                raise ValueError(f"{path}:{number}: mapped miniprot hit is missing AS or ms")
            yield fields[:12], scores["AS"], scores["ms"]


def collect_hits(path, reference_queries=None):
    by_family = {}
    by_query = {}
    for fields, alignment_score, score in read_hits(path):
        query = fields[0]
        family = family_of(query)
        locus = (fields[5], int(fields[7]), int(fields[8]), fields[4])
        if family not in by_family or score > by_family[family][0]:
            by_family[family] = score, {locus}
        elif score == by_family[family][0]:
            by_family[family][1].add(locus)

        if reference_queries is not None:
            if query not in reference_queries:
                raise ValueError(f"Query missing from the submitted marker FASTA: {query}")
            rank = (score, int(fields[6]))
            if query not in by_query or rank > by_query[query][0]:
                by_query[query] = rank, [*fields, alignment_score, score]

    return {family: loci for family, (_, loci) in by_family.items()}, by_query


def filter_projected_markers(paf, reference, filtered, support):
    """Keep the historic longest-target tiebreak for the PAF and report all top loci."""
    with open(reference) as fasta:
        queries = {line[1:].split()[0] for line in fasta if line.startswith(">")}
    loci_by_family, by_query = collect_hits(paf, queries)
    with open(filtered, "w", newline="") as out:
        writer = csv.writer(out, delimiter="\t", lineterminator="\n")
        for query in sorted(by_query, reverse=True):
            writer.writerow(by_query[query][1])
    with open(support, "w", newline="") as out:
        writer = csv.writer(out, delimiter="\t", lineterminator="\n")
        writer.writerow(["family", "top_loci", "target_records", "status"])
        for family in sorted({family_of(query) for query in queries}):
            loci = loci_by_family.get(family, set())
            records = sorted({locus[0] for locus in loci})
            status = "unobserved"
            if loci:
                status = "placed" if len(loci) == 1 else "ambiguous"
            writer.writerow([family, len(loci), "|".join(records), status])
