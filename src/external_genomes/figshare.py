"""Genome assemblies shared on figshare (including the journal portals hosted there, such as Scientific Data's).

figshare has no assembly metadata, so each item is read as text: the title and
description are searched for a chromosome-scale claim and a chromosome count,
the tags and title for the species, and the file list for a genome FASTA, a
GFF or GTF, and a protein FASTA. Every call from text is marked as such in
level_evidence and notes so it can be checked.
"""
import html
import json
import re
import urllib.error
from urllib.parse import quote

from .catalog import CHROMOSOME_CLAIM, claimed_chromosome_count, empty_row, insdc_mentions, plain

API = "https://api.figshare.com/v2"
QUERIES = [
    '"chromosome-level genome"', '"chromosome-scale genome"', '"chromosome-level assembly"',
    '"chromosome-scale assembly"', '"chromosome-level reference genome"', '"chromosome-length"',
    '"telomere-to-telomere"', '"T2T genome"', '"gap-free genome"', '"haplotype-resolved genome"',
    '"Hi-C" "genome assembly"', '"genome assembly" chromosome', '"reference genome" chromosome',
    '"pseudochromosome"', '"pseudo-chromosome"',
]
_FASTA = re.compile(r"\.(?:fa|fasta|fna|fas|fsa|faa|seq)(?:\.(?:soft|hard)?masked)?(?:\.gz|\.bgz|\.bz2|\.xz|\.zst)?$", re.I)
_ARCHIVE = re.compile(r"\.(?:zip|tar|tar\.gz|tgz|tar\.bz2|rar|7z)$", re.I)
_GFF = re.compile(r"\.(?:gff3?|gtf)(?:\.gz|\.bz2|\.xz)?$", re.I)
# File names are matched word by word ("Pep" in Peponocephala or "rna" in infernalis is not a match).
_NOT_GENOME_WORDS = {"cds", "mrna", "rna", "cdna", "te", "tes", "telib", "lib", "library", "mt", "mtdna", "chloroplast",
                     "plastid", "cp", "busco", "est", "ests", "aln", "unplaced", "unanchored", "kmer", "kmers", "reads",
                     "ncrna", "trna", "rrna", "lncrna", "mirna", "snp", "snps", "vcf", "gene", "genes", "longestiso",
                     "trinity", "utr", "exon", "exons", "intron", "introns", "centromere", "telomere", "telomeres",
                     "iso", "longest", "mito", "mitogenome", "mitochondria", "mitochondrion", "mitochondrial",
                     "primer", "primers", "probe", "probes", "rmsk"}
# Stems only where no genus starts the same way (Peponocephala, Protopterus: so no "pep" or "prot" stems).
_NOT_GENOME_STEMS = ("transcript", "repeat", "ortholog", "orthogroup", "alignment", "isoform", "unigene", "transpos")
_PROTEIN_WORDS = {"prot", "protein", "proteins", "proteome", "pep", "peps", "peptide", "peptides", "aa"}
_REPEAT_WORDS = {"te", "tes", "trf", "rmsk", "edta"}
_REPEAT_STEMS = ("repeat", "transpos")


def _words(name):
    """Lower-case words of a file name: split at punctuation, digits and camelCase boundaries."""
    name = re.sub(r"([a-z])([A-Z])", r"\1 \2", name)          # longestIso -> longest Iso
    name = re.sub(r"([A-Z]{2,})(?=[a-z])", r"\1 ", name)       # TEanno -> TE anno
    return [w for w in re.split(r"[^a-z]+", name.lower()) if w]


def _named(name, words=(), stems=()):
    return any(w in words or w.startswith(stems) for w in _words(name)) if (words or stems) else False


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
        except LookupError:                  # offline: the page past the window was never cached
            break
        ids += [hit["id"] for hit in hits if _GENOMIC_WORDS.search(plain(hit.get("title", "")))]
        if len(hits) < page_size:
            break
    return ids


def _non_genome(name):
    # A nuclear release may explicitly include or omit the mitochondrion.
    name = re.sub(r"(?<![a-z])(?:with|without|wo)[._ -]+(?:mt|mito)(?![a-z])", " ", name, flags=re.I)
    # cDNA, mRNA and ncRNA can be split in the middle by camelCase tokenization.
    return (bool(re.search(r"(?<![a-z])(?:cdna|[mr]rna|ncrna|lncrna)(?![a-z])", name, re.I))
            or _named(name, _NOT_GENOME_WORDS, _NOT_GENOME_STEMS))


def classify_files(files):
    """Pick the genome FASTA, annotation and protein FASTA from an item's file list."""
    genomes, archives, gffs, proteins, other = [], [], [], [], []
    for f in files:
        name, size = f.get("name", ""), int(f.get("size") or 0)
        if _GFF.search(name):
            (other if _named(name, _REPEAT_WORDS, _REPEAT_STEMS) else gffs).append(f)
        elif _FASTA.search(name):
            if (_named(name, _PROTEIN_WORDS) or name.lower().endswith((".faa", ".faa.gz"))) \
                    and not re.search(r"genom", name, re.I):
                proteins.append(f)
            elif size >= MIN_GENOME_BYTES and not _non_genome(name):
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


def _file_key(file):
    """Group related files before ranking alternative annotations."""
    return file["name"].rsplit("/", 1)[-1].split(".")[0]


def _binomial(file):
    hit = re.fullmatch(r"([A-Z][a-z]{2,})_([A-Za-z][a-z]{2,})", _file_key(file))
    if not hit or any(w.lower() in _STOP or w.lower() in _NOT_GENOME_WORDS for w in hit.groups()):
        return ""
    return f"{hit[1]} {hit[2].lower()}"


def _haplotype(file):
    hit = re.search(r"(?:^|[._ -])(hap(?:lotype)?[._ -]?[12]|mat(?:ernal)?|pat(?:ernal)?)(?=[._ -]|$)",
                    file["name"], re.I)
    if not hit:
        return ""
    label = hit[1].lower()
    return label[-1] if label.startswith("hap") else label[:3]


def _file_context(genome, genomes, gffs, proteins, names):
    """Separate species, coordinate releases and haplotypes in multi-file deposits."""
    labels = {_binomial(f) for f in genomes} - {""}
    keys = {_file_key(f) for f in genomes}
    codes = {k for k in keys if re.fullmatch("[A-Z]{2,5}", k)}
    prefixed = {k.split("_")[0] for k in keys if re.search("_pseudochrom", k, re.I)}
    mixed = len(labels) > 1 or len(codes) > 1 or len(prefixed) > 1
    hap = _haplotype(genome)
    key = _file_key(genome).casefold()

    def compatible(file):
        if mixed and _file_key(file).casefold() != key:
            return False
        if _haplotype(file) and _haplotype(file) != hap:
            return False
        acc = re.search(r"GC[AF]_\d{9}\.\d+", file["name"])
        if acc and acc[0] not in genome["name"]:
            # An annotation remapped to an archive release may use different coordinates.
            return False
        return True

    if mixed:
        # Short codes and common names need a separate file-to-taxon key.
        candidate = _binomial(genome)
        names = [candidate] if candidate and len(labels) > 1 else []
    return names, [f for f in gffs if compatible(f)], [f for f in proteins if compatible(f)], mixed


def record(item, *, selected=None):
    """One catalog row for a figshare item that shares a genome, or None."""
    files = item.get("files") or []
    genomes, archives, gffs, proteins = classify_files(files)
    text = plain(item.get("title", "")) + " " + plain(item.get("description", ""))
    if not (genomes or archives) or not _GENOMIC_WORDS.search(text):
        return None
    if selected is not None and selected not in genomes:
        raise ValueError("Selected file is not a genomic candidate in this deposit")
    genome = selected or _choose(genomes) or _choose(archives)
    names, gffs, proteins, mixed = _file_context(genome, genomes, gffs, proteins, species_candidates(item))
    gff = _choose(gffs, prefer=r"gff3|final|evm|braker|maker|annotation", avoid=r"repeat|te\b")
    protein = _choose(proteins, prefer=r"final|longest|evm|braker", avoid=r"cds")
    claim = CHROMOSOME_CLAIM.search(text)
    notes = []
    if mixed:
        notes.append("Distinct file prefixes. Verify the species and assembly for this file.")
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
        release_date=(item.get("published_date") or "")[:10], source_doi=item.get("doi", ""),
        doi=(paper_dois(item) or [""])[0], paper_title=plain(item.get("resource_title") or ""),
        publication=";".join(links), license=license_,
        insdc_mentions=[] if mixed else insdc_mentions(text, " ".join(links)),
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


# ------------------------------------------------------------------ inventory

INVENTORY_COLUMNS = [
    "figshare_id", "version", "status", "item_type", "portal", "group_id", "title", "published",
    "doi", "doi_url", "landing_url", "paper_doi", "paper_doi_source", "paper_doi_url", "paper_title", "paper_title_source",
    "other_dois", "reference_links", "license", "file_count", "total_bytes", "largest_file", "largest_bytes",
    "genome_fasta_files", "archive_files", "annotation_files", "protein_files", "other_sequence_files",
    "link_only_files", "chromosome_claim", "chromosome_count_claim", "species_candidates", "insdc_mentions",
    "genome_assembly", "genome_assembly_reason", "genome_file_urls",
]

_DOI = re.compile(r"\b(10\.\d{4,9}/[^\s\"'<>,;]+[^\s\"'<>,;.)\]])")
FIGSHARE_DOI = "10.6084/"


def paper_dois(item):
    """DOIs the record names besides its own: the linked paper first, then reference links, then the description."""
    found = []
    sources = [item.get("resource_doi") or ""] + [r for r in (item.get("references") or []) if isinstance(r, str)] \
        + [html.unescape(item.get("description") or "")]
    for text in sources:
        for doi in _DOI.findall(text):
            doi = doi.lower()
            if not doi.startswith(FIGSHARE_DOI) and doi not in found:
                found.append(doi)
    return found


def _names(files, limit=8):
    shown = [f"{f.get('name', '')} ({int(f.get('size') or 0):,} B)" for f in files[:limit]]
    return "; ".join(shown + ([f"... {len(files) - limit} more"] if len(files) > limit else []))


def _verdict(item, genomes, archives, other_sequences, link_only, text):
    """yes / possible / no, by file names and sizes alone, with the reason."""
    files = item.get("files") or []
    if item.get("is_metadata_record") or (not files and item.get("has_linked_file") is not True):
        return "no", "no files deposited (metadata record or empty item)"
    if genomes and _GENOMIC_WORDS.search(text):
        return "yes", f"FASTA of at least {MIN_GENOME_BYTES // 1_000_000} MB not named as proteins, transcripts, " \
                      "organelles or repeats"
    if archives:
        return "possible", "a large archive, which may hold a genome FASTA"
    if link_only:
        return "possible", "files are links to another host"
    if genomes:
        return "possible", "a large FASTA, but the title and description never mention a genome or assembly"
    if other_sequences:
        return "no", "sequence files only below the size of a genome, or named as proteins, transcripts or similar"
    return "no", "no sequence files"


def inventory_row(item_id, item):
    """One inventory row for a figshare item; item is None when it could not be read."""
    row = dict.fromkeys(INVENTORY_COLUMNS, "")
    row["figshare_id"] = str(item_id)
    if item is None:
        row.update(status="not read", genome_assembly="unknown",
                   genome_assembly_reason="item not read (private, withdrawn or not fetched yet)")
        return row
    files = item.get("files") or []
    genomes, archives, gffs, proteins = classify_files(files)
    chosen = {id(f) for f in genomes + archives + gffs + proteins}
    other_sequences = [f for f in files if id(f) not in chosen and _FASTA.search(f.get("name", ""))]
    link_only = [f for f in files if f.get("is_link_only")]
    text = plain(item.get("title", "")) + " " + plain(item.get("description", ""))
    claim = CHROMOSOME_CLAIM.search(text)
    largest = max(files, key=lambda f: int(f.get("size") or 0)) if files else {}
    host = re.match(r"https?://([^/]+)/", item.get("url_public_html") or "")
    verdict, reason = _verdict(item, genomes, archives, other_sequences, link_only, text)
    dois = paper_dois(item)
    row.update(
        version=str(item.get("version") or ""), status="read", item_type=item.get("defined_type_name", ""),
        portal=host.group(1) if host else "", group_id=str(item.get("group_id") or ""),
        title=plain(item.get("title", "")), published=(item.get("published_date") or "")[:10],
        doi=item.get("doi", ""), doi_url=f"https://doi.org/{item['doi']}" if item.get("doi") else "",
        paper_doi=dois[0] if dois else "", paper_doi_source=_doi_source(item, dois[0]) if dois else "",
        paper_doi_url=f"https://doi.org/{dois[0]}" if dois else "",
        paper_title=item.get("resource_title") or "",
        paper_title_source="figshare" if item.get("resource_title") else "",
        other_dois="; ".join(dois[1:6]),
        reference_links="; ".join(r for r in (item.get("references") or [])[:6] if isinstance(r, str)),
        license=(item.get("license") or {}).get("name", ""), file_count=len(files),
        total_bytes=sum(int(f.get("size") or 0) for f in files),
        largest_file=largest.get("name", ""), largest_bytes=largest.get("size", ""),
        genome_fasta_files=_names(genomes), archive_files=_names(archives), annotation_files=_names(gffs),
        protein_files=_names(proteins), other_sequence_files=_names(other_sequences),
        link_only_files=_names(link_only), chromosome_claim=claim.group(0) if claim else "",
        chromosome_count_claim=claimed_chromosome_count(text) or "",
        species_candidates="; ".join(species_candidates(item)[:5]),
        insdc_mentions=insdc_mentions(text, " ".join(r for r in (item.get("references") or []) if isinstance(r, str))),
        genome_assembly=verdict, genome_assembly_reason=reason,
        genome_file_urls="; ".join(f.get("download_url", "") for f in (genomes or archives)[:4]),
        landing_url=item.get("url_public_html") or "",
    )
    return row


def _doi_source(item, doi):
    """Where the record names the DOI. One named only in the description may be a cited method, not the paper."""
    if doi == (item.get("resource_doi") or "").lower():
        return "figshare paper link"
    if any(doi in r.lower() for r in (item.get("references") or []) if isinstance(r, str)):
        return "reference link"
    return "description (check: may be a cited method)"


def crossref_titles(rows, client, progress=None):
    """Fill paper_title from Crossref where figshare gives a paper DOI but no title."""
    todo = [r for r in rows if r["paper_doi"] and not r["paper_title"]]
    for i, row in enumerate(todo, 1):
        try:
            answer = client.get_json("https://api.crossref.org/works/" + quote(row["paper_doi"], safe="/"),
                                     allow_missing=True)
        except LookupError:
            continue                                         # offline and not cached
        except urllib.error.HTTPError as error:
            if error.code != 400:                            # 400: not a well-formed DOI
                raise
            answer = None
        titles = ((answer or {}).get("message") or {}).get("title") or []
        if titles:
            row["paper_title"] = plain(titles[0])
            row["paper_title_source"] = "Crossref"
        else:
            row["paper_title_source"] = "DOI not found in Crossref"
        if progress and i % 200 == 0:
            progress(f"Crossref {i}/{len(todo)}")
    return rows


def inventory(client, queries=QUERIES, progress=None):
    """One row for every item the searches found, whether or not it shares a genome.

    Reads from the cache a catalog run filled; with an offline client, items not
    fetched yet are listed as "not read".
    """
    ids = []
    for query in queries:
        seen = set(ids)
        ids += [i for i in dict.fromkeys(search(client, query)) if i not in seen]
    rows = []
    for item_id in ids:
        try:
            item = client.get_json(f"{API}/articles/{item_id}", allow_missing=True)
        except LookupError:                                   # offline and not cached
            item = None
        rows.append(inventory_row(item_id, item))
    if progress:
        progress(f"figshare inventory: {len(rows)} items")
    return rows
