"""Compare reported marker assignments and ALG enrichment on matched assemblies."""
import argparse
from collections import Counter, defaultdict
import csv
from dataclasses import dataclass
import gzip
import hashlib
from itertools import combinations
from pathlib import Path
import sys

import pandas as pd
from scipy.stats import hypergeom

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "src"))
from projected_markers import collect_hits


@dataclass(frozen=True)
class Assignment:
    status: str = "unobserved"
    records: tuple = ()
    loci: int = 0

    @property
    def chromosome(self):
        if self.status in {"placed", "tied loci"} and len(self.records) == 1:
            return self.records[0]
        return None


def located(loci):
    records = tuple(sorted({locus[0] for locus in loci}))
    return Assignment("placed" if len(loci) == 1 else "tied loci", records, len(loci))


def archived_tiebreak(hits, coordinates):
    """Replay ODP's top-five cutoff and single-winner reciprocal assignment."""
    best_for_protein = {}
    for family, candidates in hits.items():
        for rank, protein in candidates[:5]:
            if protein not in best_for_protein or rank < best_for_protein[protein][0]:
                best_for_protein[protein] = rank, family
    best_for_family = {}
    for protein, (rank, family) in sorted(best_for_protein.items()):
        if family not in best_for_family or rank < best_for_family[family][0]:
            best_for_family[family] = rank, protein
    return {family: {locus[0] for locus in coordinates[protein]}
            for family, (_, protein) in best_for_family.items()}


def annotation_assignments(folder, retained):
    coordinates = defaultdict(set)
    with gzip.open(folder / "coordinates.tsv.gz", "rt") as stream:
        for gene, record, strand, left, right in csv.reader(stream, delimiter="\t"):
            if record not in retained:
                raise ValueError(f"Annotation coordinate outside the retained FASTA: {record}")
            coordinates[gene].add((record, strand, int(left), int(right)))

    hits = defaultdict(list)
    with gzip.open(folder / "annotation.tbl.gz", "rt") as stream:
        for line in stream:
            if line.startswith("#") or not line.strip():
                continue
            parts = line.split()
            family, protein = parts[2].removesuffix(".aligned"), parts[0]
            # Lower E-value, then higher full-sequence bitscore.
            hits[family].append(((float(parts[4]), -float(parts[5])), protein))

    # ODP takes five candidates before reciprocal assignment. Retain the
    # entire tied group at rank five so file order cannot settle ambiguity.
    competitors = defaultdict(list)
    for family, candidates in hits.items():
        ordered = sorted(candidates)
        cutoff = ordered[min(len(ordered), 5) - 1][0]
        for rank, protein in ordered:
            if rank > cutoff:
                break
            competitors[protein].append((rank, family))

    accepted = defaultdict(list)
    for protein, candidates in competitors.items():
        best = min(rank for rank, _ in candidates)
        families = {family for rank, family in candidates if rank == best}
        for family in families:
            accepted[family].append((best, protein, len(families) > 1))

    result = {family: Assignment("no reciprocal assignment") for family in hits}
    for family, candidates in accepted.items():
        best = min(rank for rank, _, _ in candidates)
        top = [(protein, shared) for rank, protein, shared in candidates if rank == best]
        loci = {locus for protein, _ in top for locus in coordinates[protein]}
        observed = located(loci) if loci else Assignment()
        if any(shared for _, shared in top):
            observed = Assignment("tied families", observed.records, observed.loci)
        elif any(not coordinates[protein] for protein, _ in top):
            observed = Assignment("missing coordinates", observed.records, observed.loci)
        result[family] = observed
    return result, archived_tiebreak(hits, coordinates)


def linkage(placed, markers, alpha):
    # ODP whole-chromosome one-sided Fisher exact test, Bonferroni corrected
    # across the Cartesian product of represented ALGs and FASTA records.
    counts = Counter((markers[f], target) for f, target in placed.items())
    alg_totals = Counter(markers[f] for f in placed)
    target_totals = Counter(placed.values())
    tests = len(alg_totals) * len(target_totals)
    return {(alg, target) for (alg, target), n in counts.items()
            if hypergeom.sf(n - 1, len(placed), alg_totals[alg], target_totals[target]) * tests <= alpha}


def colocalized(calls):
    by_record = defaultdict(set)
    for alg, chrom in calls:
        by_record[chrom].add(alg)
    return {pair for algs in by_record.values() for pair in combinations(sorted(algs), 2)}


def check_reference(folder, markers):
    for name in ("hmm_families.txt", "projected_families.txt"):
        observed = set((folder / name).read_text().splitlines())
        if observed != set(markers):
            raise ValueError(f"{folder.name}: {name} differs from marker RBH by {len(observed ^ set(markers))} families")
    records = set((folder / "retained_records.txt").read_text().splitlines())
    if not records:
        raise ValueError(f"No retained FASTA records for {folder.name}")
    return records


def comparison(folder, reference, sample_file, cutoffs):
    if reference.rbh.duplicated().any() or reference[["rbh", "gene_group"]].isna().any().any():
        raise ValueError("Each marker family must map to exactly one reference ALG")
    if sample_file["Assembly Accession"].duplicated().any() or sample_file["sample"].duplicated().any():
        raise ValueError("Repeated accession or sample name in the pilot")
    markers = dict(zip(reference.rbh, reference.gene_group))
    shared_references = {}
    families, calls, pairs, manifest, summaries = [], [], [], [], []
    for acc, sample, fraction in sample_file[["Assembly Accession", "sample", "retained_fraction"]].itertuples(index=False, name=None):
        p = folder / acc
        retained = check_reference(p, markers)
        annotated, historical = annotation_assignments(p, retained)
        loci_by_family, _ = collect_hits(p / "projection.paf.gz")
        projected = {family: located(loci) for family, loci in loci_by_family.items()}
        archive = pd.read_csv(p / "annotated.rbh", sep="\t").set_index("rbh", verify_integrity=True)[sample + "_scaf"].to_dict()
        if (set(annotated) | set(projected) | set(archive)) - markers.keys():
            raise ValueError(f"{acc}: hits absent from the marker reference")
        if set(archive.values()) - retained or any(set(hit.records) - retained for hit in projected.values()):
            raise ValueError(f"{acc}: reported placement outside the retained FASTA")
        annotation_calls, projection_calls = {}, {}
        stats = Counter()
        for family, alg in markers.items():
            a = annotated.get(family, Assignment())
            b = projected.get(family, Assignment())
            if a.chromosome:
                annotation_calls[family] = a.chromosome
            if b.chromosome:
                projection_calls[family] = b.chromosome
            agreement = "unresolved"
            if a.chromosome and b.chromosome:
                agreement = "same" if a.chromosome == b.chromosome else "different"
            stats[agreement] += 1
            stats["annotation_only"] += bool(a.chromosome and not b.chromosome)
            stats["projection_only"] += bool(b.chromosome and not a.chromosome)
            stats["annotation_ties"] += a.status in {"tied families", "tied loci"}
            stats["projection_ties"] += b.status == "tied loci"
            stats["archived_historical_match"] += family in archive and historical.get(family) == {archive[family]}
            stats["archived_tie_aware_match"] += family in archive and a.chromosome == archive[family]
            families.append((acc, family, alg, a.status, "|".join(a.records), a.loci,
                             b.status, "|".join(b.records), b.loci, agreement, archive.get(family, ""), "|".join(sorted(historical.get(family, set())))))
        for alpha in cutoffs:
            ac = linkage(annotation_calls, markers, alpha)
            pc = linkage(projection_calls, markers, alpha)
            for alg, chrom in sorted(ac | pc):
                calls.append((acc, alpha, alg, chrom, (alg, chrom) in ac, (alg, chrom) in pc))
            ap, pp = colocalized(ac), colocalized(pc)
            for pair in sorted(ap | pp):
                pairs.append((acc, alpha, *pair, pair in ap, pair in pp))
            summaries.append((acc, sample, fraction, len(retained), len(markers), len(archive),
                              len(historical), stats["archived_historical_match"], stats["archived_tie_aware_match"],
                              len(annotation_calls), len(projection_calls),
                              stats["same"], stats["different"], stats["annotation_only"], stats["projection_only"],
                              stats["annotation_ties"], stats["projection_ties"], alpha,
                              len(ac-pc), len(pc-ac), len(ap-pp), len(pp-ap)))
        for filename in ("inputs.sha256", "annotation.sha256"):
            for line in (p / filename).read_text().splitlines():
                sha, name = line.split(maxsplit=1)
                name = Path(name).name
                if name.endswith(".hmm") or filename == "inputs.sha256" and name.endswith(".fasta"):
                    role = "family HMMs" if name.endswith(".hmm") else "projection proteins"
                    if shared_references.setdefault(role, sha) != sha:
                        raise ValueError(f"{acc}: {role} changed between assemblies")
                if name.endswith(".rbh") and hashlib.sha256((p / "annotated.rbh").read_bytes()).hexdigest() != sha:
                    raise ValueError(f"{acc}: archived annotation result differs from the hashed input")
                manifest.append((acc, name, sha))

    return {
        "families": pd.DataFrame(families, columns="accession family ALG annotation annotation_targets annotation_top_loci projection projection_targets projection_top_loci chromosome_agreement published_annotation_target historical_tiebreak_targets".split()),
        "linkage": pd.DataFrame(calls, columns="accession alpha ALG chromosome annotation projection".split()),
        "colocalization": pd.DataFrame(pairs, columns="accession alpha ALG1 ALG2 annotation projection".split()),
        "inputs": pd.DataFrame(manifest, columns=["accession", "input", "sha256"]),
        "summary": pd.DataFrame(summaries, columns="accession sample retained_fraction records families archived_assignment historical_replay_assignment historical_replay_match tie_aware_archived_match annotation_resolved projection_resolved same_record different_record annotation_only_resolved projection_only_resolved annotation_ties projection_ties alpha enriched_annotation_only enriched_projection_only colocalized_annotation_only colocalized_projection_only".split()),
    }


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("runs", type=Path)
    parser.add_argument("marker_rbh")
    parser.add_argument("samples")
    parser.add_argument("output", type=Path)
    parser.add_argument("--alpha", type=float, nargs="+", default=[.005, .05])
    args = parser.parse_args()
    if not all(0 < a <= 1 for a in args.alpha):
        parser.error("Each alpha must be in (0,1]")
    result = comparison(args.runs, pd.read_csv(args.marker_rbh, sep="\t"),
                        pd.read_csv(args.samples, sep="\t"), args.alpha)
    args.output.mkdir(exist_ok=True, parents=True)
    for name, frame in result.items():
        if name == "families":
            frame.to_csv(args.output / "families.tsv.gz", sep="\t", index=False,
                         compression={"method": "gzip", "mtime": 0})
        else:
            frame.to_csv(args.output / (name + ".tsv"), sep="\t", index=False)
