"""Read GenomeArk, the Vertebrate Genomes Project's public assembly archive.

The assemblies sit in the public S3 bucket s3://genomeark. The GenomeArk
website is built from one page per species in the GitHub repository
genomeark/genomeark.github.io (folder _genomeark/). Each page's front matter
gives every assembly: its S3 URL, version folder (assembly_curated for a
curated release), length, scaffold N50, date, and the GenBank accessions
already deposited for each individual (genbank_pri: "<ToLID>:<accession> ...").

One catalog row per individual (ToLID): its curated release if there is one,
else its newest assembly. The primary or first haplotype is the genome; the
other haplotype is named in the notes. A curated VGP release is chromosome
scale; an uncurated one gets no level and is set aside by the duplicate check.

VGP data use: genome-wide analyses of an unpublished assembly are reserved to
its producers until publication (the G10K data use policy, POLICY below).
"""
import re

import yaml

from .catalog import empty_row

REPOSITORY = "genomeark/genomeark.github.io"
LISTING = f"https://api.github.com/repos/{REPOSITORY}/contents/_genomeark"
RAW = f"https://raw.githubusercontent.com/{REPOSITORY}/main/_genomeark/"
POLICY = "https://genome10k.soe.ucsc.edu/data-use-policies/"
_ROLES = ("pri", "hpa", "mat", "mgd", "alt", "hpb", "pat")       # the genome comes from the earliest role present
_SEQ = re.compile(r"^(pri|alt|hpa|hpb|mat|pat|mgd)(\d*)seq$")


def front_matter(text):
    parts = text.split("---", 2)
    return (yaml.safe_load(parts[1]) or {}) if len(parts) == 3 else {}


def _assemblies(page):
    """Each assembly on a page: role, set number, URL, version folder, length, scaffold N50, date, ToLID, file stem."""
    out = []
    for key, url in page.items():
        match = _SEQ.match(key)
        if not match or not url:
            continue
        role, number = match.groups()
        prefix = role + number
        parts = str(url).split("/")
        if len(parts) < 4:
            continue
        stem = re.sub(r"\.(?:fa|fasta)(?:\.gz)?$", "", parts[-1])
        out.append({"role": role, "set": number, "url": str(url), "version": str(page.get(prefix + "version") or parts[-2]),
                    "length": str(page.get(prefix + "length") or "").strip("'"),
                    "n50": str(page.get(prefix + "n50scf") or "").strip("'"),
                    "date": str(page.get(prefix + "date") or ""), "tolid": parts[-3], "stem": stem})
    return out


def _genbank(page):
    """ToLID -> GenBank accessions the page lists for that individual."""
    out = {}
    for key, value in page.items():
        if key.startswith("genbank_") and value:
            for token in str(value).split():
                if ":" in token:
                    tolid, accession = token.split(":", 1)
                    out.setdefault(tolid, []).append(accession)
    return out


def records(page):
    """Catalog rows for one species page's front matter."""
    name = page.get("name") or str(page.get("name_") or "").replace("_", " ")
    folder = page.get("name_") or name.replace(" ", "_")
    genbank = _genbank(page)
    by_tolid = {}
    for assembly in _assemblies(page):
        by_tolid.setdefault(assembly["tolid"], []).append(assembly)
    rows = []
    for tolid, assemblies in sorted(by_tolid.items()):
        curated = [a for a in assemblies if a["version"].startswith("assembly_curated")]
        pool = curated or assemblies
        newest = max(a["date"] for a in pool)
        pool = [a for a in pool if a["date"] == newest]
        genome = min(pool, key=lambda a: _ROLES.index(a["role"]))
        others = [a["stem"] for a in pool if a is not genome]
        accessions = genbank.get(tolid, [])
        notes = [f"version folder {genome['version']}"]
        if others:
            notes.append("other haplotype: " + ", ".join(others))
        if not accessions:
            notes.append("no GenBank accession on GenomeArk: VGP reserves genome-wide analyses to the producers "
                         "until publication")
        if not curated:
            notes.append("not a curated release")
        rows.append(empty_row(
            catalog_id=f"GENOMEARK:{genome['stem']}", source="GenomeArk", source_id=tolid,
            source_version=genome["date"], landing_url=f"https://www.genomeark.org/genomeark-all/{folder}.html",
            title=f"{name} {genome['stem']}", organism_name=name, source_taxid=str(page.get("taxon_id") or ""),
            assembly_name=genome["stem"],
            level="Chromosome" if curated else "",
            level_evidence="VGP curated release (assembly_curated)" if curated else "",
            total_length=genome["length"], release_date=genome["date"],
            license=f"VGP data use policy: {POLICY}", insdc_mentions=accessions,
            genome_url=genome["url"].replace("https://s3.amazonaws.com/genomeark/", "https://genomeark.s3.amazonaws.com/"),
            has_annotation=False, notes="; ".join(notes)))
    return rows


def catalog(client, limit=None, progress=None):
    listing = [f for f in client.get_json(LISTING) if f["name"].endswith(".md")][:limit]
    rows = []
    for n, entry in enumerate(listing, 1):
        text = client.get(RAW + entry["name"], allow_missing=True)
        if text:
            rows.extend(records(front_matter(text)))
        if progress and n % 100 == 0:
            progress(f"GenomeArk {n}/{len(listing)}, {len(rows)} rows")
    return one_per_assembly(rows)


def one_per_assembly(rows):
    """One row per catalog_id. A renamed species keeps two pages for one individual (Ammodramus and Ammospiza);
    the row whose page name matches the S3 species folder is kept, and the other name goes in its notes."""
    by_id = {}
    for row in rows:
        by_id.setdefault(row["catalog_id"], []).append(row)
    kept = []
    for same in by_id.values():
        home = lambda r: ("/species/" + r["organism_name"].replace(" ", "_") + "/") in r["genome_url"]
        best = max(same, key=home)                   # max keeps the first of equals
        others = sorted({r["organism_name"] for r in same if r is not best and r["organism_name"] != best["organism_name"]})
        if others:
            best["notes"] = "; ".join(filter(None, [best["notes"], "also on the GenomeArk page for " + ", ".join(others)]))
        kept.append(best)
    return kept
