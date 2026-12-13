"""Genome assemblies shared on figshare (including the journal portals hosted there, such as Scientific Data's).

figshare has no assembly metadata, so each item is read as text: the title and
description are searched for a chromosome-scale claim and a chromosome count,
the tags and title for the species, and the file list for a genome FASTA, a
GFF or GTF, and a protein FASTA. Every call from text is marked as such in
level_evidence and notes so it can be checked.
"""
import json
import re

from .catalog import CHROMOSOME_CLAIM, claimed_chromosome_count, empty_row, insdc_mentions, plain

API = "https://api.figshare.com/v2"
QUERIES = [
    '"chromosome-level genome"', '"chromosome-scale genome"', '"chromosome-level assembly"',
    '"chromosome-scale assembly"', '"chromosome-level reference genome"', '"chromosome-length"',
    '"telomere-to-telomere"', '"T2T genome"', '"gap-free genome"', '"haplotype-resolved genome"',
    '"Hi-C" "genome assembly"', '"genome assembly" chromosome', '"reference genome" chromosome',
    '"pseudochromosome"', '"pseudo-chromosome"',
]
_FASTA = re.compile(r"\.(?:fa|fasta|fna|fas|fsa|faa|seq)(?:\.gz|\.bgz|\.bz2|\.xz|\.zst)?$", re.I)
_ARCHIVE = re.compile(r"\.(?:zip|tar|tar\.gz|tgz|tar\.bz2|rar|7z)$", re.I)
_GFF = re.compile(r"\.(?:gff3?|gtf)(?:\.gz|\.bz2|\.xz)?$", re.I)
_NOT_GENOME = re.compile(r"prot|pep|cds|transcript|mrna|rna|repeat|\bte\b|telib|_lib|library|mito|\bmt\b|chloro|plastid"
                         r"|busco|\best\b|ortho|align|\.aln|primer|probe|contig[s]?[._]|unplaced|unanchored|kmer"
                         r"|reads|maker|braker|ncrna|trna|lncrna|mirna|snp|vcf|_te[._]|\bte[._]", re.I)
_PROTEIN = re.compile(r"prot|pep|\.faa", re.I)
_REPEAT = re.compile(r"repeat|\bte\b|_te[._]|transpos|rmsk|trf", re.I)
_GENOMIC_WORDS = re.compile(r"genom|assembl|chromosom", re.I)
BINOMIAL = re.compile(r"\b([A-Z][a-z]{2,}(?:\s\([A-Z][a-z]+\))?\s[a-z]{3,}(?:\s(?:subsp\.\s)?[a-z]{3,})?)\b")
_STOP = {"genome", "assembly", "chromosome", "level", "scale", "reference", "annotation", "data", "high", "quality",
         "the", "and", "with", "from", "using", "files", "file", "dataset", "telomere", "complete", "draft",
         "haplotype", "resolved", "gap", "free", "phased", "sequencing", "analysis", "sequence", "sequences"}

MIN_GENOME_BYTES = 20_000_000   # smaller FASTAs are almost never a whole animal genome


def search(client, query, page_size=1000, max_pages=50, progress=None):
    """Ids of the hits whose titles mention a genome, assembly or chromosome, following pages until one comes back short.

    figshare refuses pages past its result window (HTTP 422); the search stops
    there and says so, because the query has more hits than it returned.
    """
    import urllib.error
    ids = []
    for page in range(1, max_pages + 1):
        body = json.dumps({"search_for": query, "page": page, "page_size": page_size})
        try:
            hits = client.get_json(f"{API}/articles/search", data=body) or []
        except urllib.error.HTTPError as error:
            if error.code != 422:
                raise
            if progress:
                progress(f"figshare search {query}: stopped at figshare's result window after {len(ids)} hits")
            break
        ids += [hit["id"] for hit in hits if _GENOMIC_WORDS.search(plain(hit.get("title", "")))]
        if len(hits) < page_size:
            break
    return ids


def classify_files(files):
    """Pick the genome FASTA, annotation and protein FASTA from an item's file list."""
    genomes, archives, gffs, proteins, other = [], [], [], [], []
    for f in files:
        name, size = f.get("name", ""), int(f.get("size") or 0)
        if _GFF.search(name):
            (other if _REPEAT.search(name) else gffs).append(f)
        elif _FASTA.search(name):
            if _PROTEIN.search(name) and not re.search(r"genom", name, re.I):
                proteins.append(f)
            elif size >= MIN_GENOME_BYTES and not _NOT_GENOME.search(name):
                genomes.append(f)
            else:
                other.append(f)
        elif _ARCHIVE.search(name) and size >= MIN_GENOME_BYTES:
            archives.append(f)
        else:
            other.append(f)
    return genomes, archives, gffs, proteins


def _choose(candidates, prefer=r"hap1|primary|pri\b|\bp_ctg|final|genome", avoid=r"hap2|alt|mat|pat|haplotype2"):
    """The primary assembly when several FASTAs are shared: prefer hap1/primary, then the largest."""
    if not candidates:
        return None
    kept = [f for f in candidates if not re.search(avoid, f["name"], re.I)] or candidates
    preferred = [f for f in kept if re.search(prefer, f["name"], re.I)] or kept
    return max(preferred, key=lambda f: int(f.get("size") or 0))


def species_candidates(item):
    """Possible scientific names, most specific source first: tags, italic text in the title, then the title."""
    names = []
    tags = item.get("tags") or []
    title = item.get("title", "")
    sources = [t for t in tags if isinstance(t, str)] + re.findall(r"<i>(.*?)</i>", title) + [plain(title)]
    for text in sources:
        for match in BINOMIAL.findall(plain(text)):
            name = re.sub(r"\s\([A-Z][a-z]+\)", "", match)       # drop a subgenus
            words = name.lower().split()
            if any(w in _STOP for w in words):
                continue
            if name not in names:
                names.append(name)
    return names


def record(item):
    """One catalog row for a figshare item that shares a genome, or None."""
    files = item.get("files") or []
    genomes, archives, gffs, proteins = classify_files(files)
    text = plain(item.get("title", "")) + " " + plain(item.get("description", ""))
    if not (genomes or archives) or not _GENOMIC_WORDS.search(text):
        return None
    genome = _choose(genomes) or _choose(archives)
    gff = _choose(gffs, prefer=r"gff3|final|evm|braker|maker|annotation", avoid=r"repeat|te\b")
    protein = _choose(proteins, prefer=r"final|longest|evm|braker", avoid=r"cds")
    claim = CHROMOSOME_CLAIM.search(text)
    names = species_candidates(item)
    notes = []
    if not genomes:
        notes.append(f"genome only inside an archive ({genome['name']})")
    if len(genomes) > 1:
        notes.append("several genome FASTAs: " + ", ".join(f["name"] for f in genomes[:6]))
    if len(names) > 1:
        notes.append("species candidates: " + ", ".join(names[:5]))
    license_ = (item.get("license") or {}).get("name") or ""
    version = item.get("version") or 1
    links = [r for r in (item.get("references") or []) if isinstance(r, str)]
    url = lambda f: f["download_url"] if f else ""
    return empty_row(
        catalog_id=f"FIGSHARE:{item['id']}.{version}", source="figshare", source_id=str(item["id"]),
        source_version=str(version), landing_url=item.get("url_public_html") or item.get("figshare_url", ""),
        title=plain(item.get("title", "")), organism_name=names[0] if names else "",
        claimed_level=claim.group(0) if claim else "", level="Chromosome" if claim else "",
        level_evidence="claimed in the figshare title or description" if claim else "",
        chromosome_count=claimed_chromosome_count(text) or "",
        release_date=(item.get("published_date") or "")[:10], doi=item.get("doi", ""),
        publication=";".join(links), license=license_,
        insdc_mentions=insdc_mentions(text, " ".join(links)),
        genome_url=url(genome), genome_bytes=(genome or {}).get("size", ""),
        genome_md5=(genome or {}).get("computed_md5", "") or (genome or {}).get("supplied_md5", ""),
        gff_url=url(gff), gff_bytes=(gff or {}).get("size", ""), gff_md5=(gff or {}).get("computed_md5", ""),
        protein_url=url(protein), protein_bytes=(protein or {}).get("size", ""),
        protein_md5=(protein or {}).get("computed_md5", ""),
        has_annotation=bool(gff), notes="; ".join(notes + ([f"genome file {genome['name']}"] if genome else [])),
    )


REFUSALS_BEFORE_PAUSE = 25
PAUSE_SECONDS = 600
MAX_PAUSES = 30


def catalog(client, queries=QUERIES, progress=None, sleep=None):
    """Read every matching item, one at a time.

    figshare blocks a client for some minutes after a few hundred requests
    (HTTP 403 for every request). After REFUSALS_BEFORE_PAUSE 403s in a row this
    waits PAUSE_SECONDS and goes back to the first refused item, at most
    MAX_PAUSES times. A 403 followed by a success is a private item: skipped,
    never cached.
    """
    import time
    import urllib.error
    sleep = sleep or time.sleep
    ids = []
    for query in queries:
        found = search(client, query, progress=progress)
        seen = set(ids)
        ids += [i for i in dict.fromkeys(found) if i not in seen]
        if progress:
            progress(f"figshare search {query}: {len(found)} hits, {len(ids)} items so far")
    rows = [None] * len(ids)
    refused, private, pauses, k = [], [], 0, 0
    while k < len(ids):
        try:
            item = client.get_json(f"{API}/articles/{ids[k]}", allow_missing=True)
        except urllib.error.HTTPError as error:
            if error.code != 403:
                raise
            refused.append(k)
            k += 1
            if len(refused) >= REFUSALS_BEFORE_PAUSE:
                if pauses >= MAX_PAUSES:
                    raise RuntimeError(f"figshare still blocks this client after {MAX_PAUSES} pauses; "
                                       "rerun later: finished items are cached.") from error
                pauses += 1
                if progress:
                    progress(f"figshare is blocking this client at item {refused[0]}/{len(ids)}; "
                             f"pause {pauses}, {PAUSE_SECONDS} s")
                sleep(PAUSE_SECONDS)
                k, refused = refused[0], []
            continue
        private += refused
        refused = []
        rows[k] = record(item) if item else None
        k += 1
        if progress and k % 500 == 0:
            progress(f"figshare items {k}/{len(ids)}")
    private += refused
    if progress and private:
        progress(f"figshare: {len(private)} items refused as private: {[ids[i] for i in private][:20]}")
    return [r for r in rows if r]
