"""Check external genomes against the NCBI (INSDC) listing that the scrape uses.

The evidence is tiered, strongest first, and each row keeps all of it:

  duplicate_declared         the record names an INSDC assembly, WGS project or BioSample that NCBI lists
                             for the same species
  duplicate_lengths          its chromosome lengths match an NCBI assembly of the same species
  probable_duplicate_length  same species, total length within TOTAL_TOLERANCE of an NCBI assembly
  same_species_chromosome    a different assembly of a species NCBI already has at chromosome level
  same_species_lower_level   NCBI has the species, but no chromosome-level assembly of it
  new_species                NCBI lists no assembly of the species
  not_metazoan / too_small / not_chromosome_level / no_ncbi_taxid / genus_only   set aside

too_small marks assemblies under MIN_GENOME_BP: GWH files complete mitochondrial
genomes under the level "Complete genome".

Only a chromosome-level NCBI assembly can make a row a duplicate. A match to a
scaffold- or contig-level NCBI assembly (the same contigs, for example a DNA Zoo
Hi-C assembly built on an INSDC draft) is kept in match_evidence and
upgrades_ncbi, and the row is classed by species: it would add chromosome
scale that NCBI does not have.
"""
import csv
import re
from collections import defaultdict

TOTAL_TOLERANCE = 0.0005      # 0.05% of the total length
LENGTH_TOLERANCE = 0.005      # 0.5% per chromosome; DNA Zoo layouts only approximate gap lengths
CHROMOSOME_LEVELS = {"Chromosome", "Complete Genome"}
MIN_GENOME_BP = 10_000_000
RESULT_COLUMNS = ["dedup_class", "matched_ncbi", "match_evidence", "upgrades_ncbi", "ncbi_species_assemblies",
                  "ncbi_species_chromosome_assemblies", "ncbi_species_best_level", "checks_possible", "other_source_matches", "selection"]

# NCBI comes first: an external assembly is a candidate only where NCBI has nothing at chromosome level.
SELECTION = {
    "duplicate_declared": "use the NCBI copy",
    "duplicate_lengths": "use the NCBI copy",
    "probable_duplicate_length": "use the NCBI copy",
    "older_version": "use the newer version",
    "same_species_chromosome": "use NCBI: the species is chromosome-level there (this one only as a second assembly)",
    "same_species_lower_level": "candidate: adds chromosome scale for a species NCBI has only below it",
    "new_species": "candidate: species not in NCBI",
}
_LEVEL_ORDER = ["Complete Genome", "Chromosome", "Scaffold", "Contig"]
# A Tree of Life ID (VGP, DToL, EBP): lower-case clade prefix, 3+3 or 3+4 letters of the binomial, individual number.
# NCBI assembly names start with it ("fAbrBra2.1", "bAcaCab1.hap1.1"), so it names the individual sequenced.
TOLID = re.compile(r"^([a-z]{1,2}[A-Z][a-z]{2}[A-Z][a-z]{2,3}\d+)(?:\.|$)")
# A WGS project: 4 or 6 letters, then the version and record digits (JBWDIK000000000, JBYQQL01, AAAA00000000.1).
WGS = re.compile(r"^([A-Z]{4}|[A-Z]{6})\d{2,9}(?:\.\d+)?$")
ASSEMBLY = re.compile(r"^GC[AF]_\d{9}(?:\.\d+)?$")
SELECTION_HELD = ("candidate, but check first: names {ids}, which the NCBI listing does not hold "
                  "(held until publication, or withdrawn)")


def _wgs(token):
    """'wgs:<letters>' for a WGS project or master accession, else ''."""
    match = WGS.match(token)
    return "wgs:" + match.group(1) if match and not token.startswith(("SAM", "PRJ")) else ""


def tolid(name):
    match = TOLID.match((name or "").strip())
    return match.group(1) if match else ""


def load_listing(path):
    with open(path, newline="") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def load_chromosome_map(path, accessions=None):
    """Sorted chromosome lengths per NCBI accession, longest first."""
    lengths = defaultdict(list)
    with open(path, newline="") as handle:
        for row in csv.DictReader(handle, delimiter="\t"):
            if accessions is None or row["accession"] in accessions:
                lengths[row["accession"]].append(int(row["length_bp"]))
    return {acc: sorted(v, reverse=True) for acc, v in lengths.items()}


def lengths_match(a, b, tolerance=LENGTH_TOLERANCE):
    """Same number of chromosomes and each length within the tolerance."""
    if not a or not b or len(a) != len(b):
        return False
    return all(abs(x - y) <= tolerance * max(x, y) for x, y in zip(a, b))


def _int(value):
    try:
        return int(float(value))
    except (TypeError, ValueError):
        return None


def check(rows, listing, taxonomy, chromosome_map=None, external_lengths=None):
    """Add RESULT_COLUMNS to each catalog row. external_lengths: catalog_id -> chromosome lengths."""
    chromosome_map = chromosome_map or {}
    external_lengths = external_lengths or {}
    by_species = defaultdict(list)
    by_id = {}
    for n in listing:
        try:
            species = taxonomy.species_of(int(n["Organism Taxonomic ID"]))
        except (TypeError, ValueError):
            continue
        by_species[species].append(n)
        for key in ("Assembly Accession", "WGS project accession", "Assembly BioSample Accession",
                    "Assembly BioSample BioProject Accession"):
            value = (n.get(key) or "").strip()
            if value:
                by_id.setdefault(value.split(".")[0] if key == "WGS project accession" else value, []).append(n)
                if key == "Assembly Accession":
                    by_id.setdefault(value.split(".")[0], []).append(n)
                if key == "WGS project accession" and _wgs(value):
                    by_id.setdefault(_wgs(value), []).append(n)
        if tolid(n.get("Assembly Name")):
            by_id.setdefault("tolid:" + tolid(n["Assembly Name"]), []).append(n)

    held = {}                              # catalog_id -> INSDC assemblies or WGS projects it names that NCBI lacks
    newest = {}
    for row in rows:                       # GWH lists some assemblies twice: GWHxxxx00000000 and GWHxxxx00000000.1
        base, version = _version(row)
        if base:
            newest[base] = max(newest.get(base, -1), version)

    for row in rows:
        result = dict.fromkeys(RESULT_COLUMNS, "")
        base, version = _version(row)
        if base and version < newest[base]:
            row.update(result, dedup_class="older_version",
                       match_evidence=f"{base}.{newest[base]} is a newer version in this catalog")
            continue
        taxid = _int(row.get("ncbi_taxid"))
        species = taxonomy.species_of(taxid) if taxid else None
        ncbi = by_species.get(species, []) if species else []
        # A DNA Zoo assembly built on an NCBI draft filed under another species is
        # also compared with that species' assemblies.
        compare = {species}
        draft_rows = by_id.get((row.get("derived_from") or "").strip(), [])
        if draft_rows:
            other = taxonomy.species_of(int(draft_rows[0]["Organism Taxonomic ID"]))
            if other and other != species:
                compare.add(other)
        pool = [n for sp in compare if sp for n in by_species.get(sp, [])]   # for the duplicate tiers only
        if species:
            levels = [n["Assembly Level"] for n in ncbi]
            result["ncbi_species_assemblies"] = len(ncbi)
            result["ncbi_species_chromosome_assemblies"] = sum(level in CHROMOSOME_LEVELS for level in levels)
            result["ncbi_species_best_level"] = next((l for l in _LEVEL_ORDER if l in levels), "")
        row.update(result)
        if row.get("lineage_metazoa") == "False":
            row["dedup_class"] = "not_metazoan"
            continue
        size = _int(row.get("total_length"))
        if size is not None and size < MIN_GENOME_BP:
            row["dedup_class"] = "too_small"
            continue
        if not taxid:
            row["dedup_class"] = "no_ncbi_taxid"
            continue
        if row.get("taxid_method", "").split(" (")[0].endswith(" only"):        # genus only, family only
            row["dedup_class"] = "genus_only"
        evidence, matched = [], []

        lower = []           # same assembly or contigs, but NCBI has it below chromosome level

        def note(n, text):
            if n["Assembly Level"] in CHROMOSOME_LEVELS:
                matched.append(n["Assembly Accession"])
                evidence.append(text)
            else:
                lower.append(f"{n['Assembly Accession']} ({n['Assembly Level']}): {text}")

        mentions = row.get("insdc_mentions") or ""
        mentions = ";".join(mentions) if isinstance(mentions, (list, tuple)) else str(mentions)
        tokens = [t.strip() for t in mentions.split(";")
                  + [row.get("biosample", ""), row.get("bioproject", "")] if t and t.strip()]
        if tolid(row.get("assembly_name")):
            tokens.append("tolid:" + tolid(row["assembly_name"]))
        mine = external_lengths.get(row["catalog_id"])
        total = _int(row.get("total_length"))
        row["checks_possible"] = ",".join(name for name, ok in (("identifiers", tokens), ("chromosome lengths", mine),
                                                                ("total length", total)) if ok) or "none"

        # 1. Declared INSDC identifiers: assembly, WGS project, BioSample or BioProject; or the same ToLID.
        unlisted = [t for t in tokens if (ASSEMBLY.match(t) or _wgs(t)) and not
                    (by_id.get(t) or by_id.get(t.split(".")[0]) or by_id.get(_wgs(t)))]
        held[row["catalog_id"]] = unlisted
        for token in tokens:
            found = (by_id.get(token, []) + (by_id.get(token.split(".")[0], []) if "." in token else [])
                     + (by_id.get(_wgs(token), []) if _wgs(token) else []))
            for n in {id(n): n for n in found}.values():
                if taxonomy.species_of(int(n["Organism Taxonomic ID"])) in compare:
                    note(n, f"names {token}")
        row["upgrades_ncbi"] = "; ".join(dict.fromkeys(lower))
        if matched:
            row.update(dedup_class="duplicate_declared", matched_ncbi=";".join(dict.fromkeys(matched)),
                       match_evidence="; ".join(dict.fromkeys(evidence)))
            continue

        # 2. Chromosome lengths.
        count = _int(row.get("chromosome_count"))
        if mine:
            top = mine[:count] if count and count <= len(mine) else mine
            for n in pool:
                theirs = chromosome_map.get(n["Assembly Accession"])
                if theirs and lengths_match(top[:len(theirs)], theirs) and len(top) >= len(theirs):
                    matched.append(n["Assembly Accession"])
            if matched:
                row.update(dedup_class="duplicate_lengths", matched_ncbi=";".join(matched),
                           match_evidence=f"{len(top)} longest sequences within {LENGTH_TOLERANCE:.1%} of the NCBI chromosomes")
                continue

        # 3. Total length.
        if total:
            for n in pool:
                theirs = _int(n.get("Assembly Stats Total Sequence Length"))
                if theirs and abs(total - theirs) <= TOTAL_TOLERANCE * theirs:
                    note(n, f"total {theirs:,} bp against {total:,} bp")
            row["upgrades_ncbi"] = "; ".join(dict.fromkeys(lower))
            if matched:
                row.update(dedup_class="probable_duplicate_length", matched_ncbi=";".join(matched),
                           match_evidence="; ".join(f"{a} {e}" for a, e in zip(matched, evidence)))
                continue

        if row.get("level") not in CHROMOSOME_LEVELS:
            row["dedup_class"] = row["dedup_class"] or "not_chromosome_level"
            continue
        if row["dedup_class"] == "genus_only":
            continue
        if not ncbi:
            row["dedup_class"] = "new_species"
        elif row["ncbi_species_chromosome_assemblies"]:
            row["dedup_class"] = "same_species_chromosome"
        else:
            row["dedup_class"] = "same_species_lower_level"
        draft = (row.get("derived_from") or "").strip()
        if draft:
            found = by_id.get(draft, [])
            if not found:
                row["match_evidence"] = f"built on {draft}, which the NCBI listing does not hold"
            else:
                n = found[0]
                text = f"built on {draft} ({n['Assembly Level']}, NCBI organism {n.get('Organism Name', '?')})"
                if taxonomy.species_of(int(n["Organism Taxonomic ID"])) != species:
                    text += "; NCBI files the draft under another species"
                row["match_evidence"] = text
                if n["Assembly Level"] not in CHROMOSOME_LEVELS:
                    row["upgrades_ncbi"] = "; ".join(filter(None, [row["upgrades_ncbi"], f"{draft} ({n['Assembly Level']})"]))

    _cross_source(rows, taxonomy)
    for row in rows:
        row["selection"] = SELECTION.get(row["dedup_class"], "set aside")
        if row["selection"].startswith("candidate") and held.get(row["catalog_id"]):
            row["selection"] = SELECTION_HELD.format(ids=", ".join(held[row["catalog_id"]]))
    return rows


def _version(row):
    """(base accession, version) for a versioned source accession, else ("", 0). Unversioned counts as 0."""
    if row.get("source") != "GWH":
        return "", 0
    accession = row.get("catalog_id", "").split(":", 1)[-1]        # source_id drops the version; catalog_id keeps it
    match = re.fullmatch(r"(GWH[A-Z]{4}\d{8})(?:\.(\d+))?", accession)
    return (match.group(1), int(match.group(2) or 0)) if match else ("", 0)


def _cross_source(rows, taxonomy):
    """Flag the same assembly shared through two external sources (same species, same total length)."""
    groups = defaultdict(list)
    for row in rows:
        taxid, total = _int(row.get("ncbi_taxid")), _int(row.get("total_length"))
        if taxid and total:
            groups[taxonomy.species_of(taxid)].append((total, row))
    for members in groups.values():
        for i, (a_total, a) in enumerate(members):
            for b_total, b in members[i + 1:]:
                if a["source"] != b["source"] and abs(a_total - b_total) <= TOTAL_TOLERANCE * max(a_total, b_total):
                    a["other_source_matches"] = ";".join(filter(None, [a["other_source_matches"], b["catalog_id"]]))
                    b["other_source_matches"] = ";".join(filter(None, [b["other_source_matches"], a["catalog_id"]]))


EXPORT_COLUMNS = [
    "catalog_id", "source", "accession", "organism_name", "ncbi_taxid", "taxid_method", "level", "chromosome_count",
    "total_length", "release_date", "assembly_name", "title", "landing_url", "source_doi", "source_doi_url",
    "download_folder",
    "doi", "doi_url", "pmid", "pubmed_url", "paper_title", "publication", "bioproject", "biosample",
    "insdc_mentions", "derived_from", "genome_url", "genome_bytes", "gff_url", "protein_url", "checksum_url",
    "license", "dedup_class", "selection", "matched_ncbi", "match_evidence", "upgrades_ncbi", "checks_possible",
    "ncbi_species_assemblies", "ncbi_species_chromosome_assemblies", "ncbi_species_best_level",
    "other_source_matches", "notes",
]


def export_row(row):
    """A checked catalog row in reading order, with resolvable links for its DOI and PubMed ID."""
    doi = (row.get("doi") or "").split(";")[0]
    pmid = (row.get("pmid") or "").split(";")[0]
    genome = row.get("genome_url") or ""
    out = {column: row.get(column, "") for column in EXPORT_COLUMNS}
    out.update(accession=row["catalog_id"].split(":", 1)[-1],
               download_folder=genome.rsplit("/", 1)[0] + "/" if "download.cncb.ac.cn" in genome else "",
               doi_url=f"https://doi.org/{doi}" if doi else "",
               source_doi_url=f"https://doi.org/{row['source_doi']}" if row.get("source_doi") else "",
               pubmed_url=f"https://pubmed.ncbi.nlm.nih.gov/{pmid}/" if pmid else "")
    return out

