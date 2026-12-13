"""Genome Warehouse (GWH) at the China National Center for Bioinformation (CNCB-NGDC).

The animal assemblies are listed by the download server's folder index. The
public API (/gwh/api/public/assembly/<accession>) answers only for older,
unversioned accessions, so each assembly's page is read instead; it gives the
species, level, chromosome count, size, BioProject, BioSample and publication.
Submitter contact details on the page are never read into the catalog.
"""
import html
import re

from .catalog import CHROMOSOME_CLAIM, empty_row, insdc_mentions, normalise_level, plain

DOWNLOAD = "https://download.cncb.ac.cn/gwh/Animals/"
PAGE = "https://ngdc.cncb.ac.cn/gwh/Assembly/{}"
ACCESSION = re.compile(r"(GWH[A-Z]{4}\d{8}(?:\.\d+)?)/?$")
_ENTRY = re.compile(r'^<a href="([^"]+)">[^<]*</a>[ \t]+(\S+ \S+)[ \t]+(\d+|-)[ \t\r]*$', re.M)
# Fields read from an assembly page, in the order the page shows them. Contacts are left out on purpose.
_FIELDS = {"Scientific Name": "organism_name", "Bioproject": "bioproject", "Biosample": "biosample",
           "Accession No.": "accession", "Assembly Level": "claimed_level", "Released Date": "release_date",
           "Genome size (bp)": "total_length", "Chromosomes sequence No.": "chromosome_count",
           "Publication(s)": "publication", "Assembly method": "assembly_method"}


def list_index(text):
    """(name, size or None) for each entry of an nginx folder index."""
    entries = []
    for name, _, size in _ENTRY.findall(text):
        if name.startswith(("/", "..")):
            continue
        entries.append((html.unescape(name), None if size == "-" else int(size)))
    return entries


def assembly_folders(client):
    """(folder, accession) for every animal assembly on the download server."""
    folders = []
    for name, _ in list_index(client.get(DOWNLOAD)):
        match = ACCESSION.search(name)
        if name.endswith("/") and match:
            folders.append((name, match.group(1)))
    return folders


def parse_page(text):
    """The fields of an assembly page, as plain strings, plus the DOIs it links."""
    body = re.sub(r"(?is)<script.*?</script>|<style.*?</style>|<!--.*?-->", "", text)
    lines = [line.strip() for line in html.unescape(re.sub(r"<[^>]+>", "\n", body)).split("\n")]
    lines = [line for line in lines if line]
    fields = {}
    for i, line in enumerate(lines[:-1]):
        key = _FIELDS.get(line)
        if key and key not in fields:
            fields[key] = lines[i + 1]
    fields["dois"] = sorted(set(re.findall(r'href="https?://(?:dx\.)?doi\.org/([^"]+)"', text)))
    # GWH links most papers through its literature pages, named by PubMed ID.
    fields["pmids"] = sorted(set(re.findall(r'openlb/publication/OLB-PM-(\d+)', text)), key=int)
    return fields


def parse_md5(text):
    sums = {}
    for line in (text or "").splitlines():
        parts = line.split()
        if len(parts) == 2 and re.fullmatch(r"[0-9a-fA-F]{32}", parts[0]):
            sums[parts[1].lstrip("*").split("/")[-1]] = parts[0].lower()
    return sums


def _pick(files, *patterns):
    for pattern in patterns:
        hits = [(name, size) for name, size in files if re.search(pattern, name, re.I)]
        if len(hits) == 1:
            return hits[0]
    return None, None


API = "https://ngdc.cncb.ac.cn/gwh/api/public/assembly/{}"
TRANSCRIPTOME = re.compile(r"TRINITY_DN\d+", re.I)


def _metadata(client, accession):
    """Fields for one assembly: the JSON API for unversioned accessions (fast), else the assembly page."""
    fields = {}
    if "." not in accession:
        api = client.get_json(API.format(accession), allow_missing=True) or {}
        if api.get("assemblyAccession"):
            fields = {"organism_name": api.get("organism") or "", "source_taxid": api.get("taxId") or "",
                      "claimed_level": api.get("assemblyLevel") or "", "bioproject": api.get("bioprojectAccession") or "",
                      "biosample": api.get("biosampleAccession") or "",
                      "release_date": (api.get("releaseTime") or "")[:10],
                      "publication": api.get("publication") or "", "from": "api"}
    if not fields or normalise_level(fields.get("claimed_level")) in ("Chromosome", "Complete Genome"):
        # The page adds the chromosome count, size and DOI; it is read for every chromosome-level assembly.
        page = client.get(PAGE.format(accession), allow_missing=True) or ""
        if page:
            parsed = parse_page(page)
            fields = {**parsed, **{k: v for k, v in fields.items() if v}}
            fields.setdefault("from", "page")
    return fields


def record(client, folder, accession):
    """One catalog row for one GWH assembly folder."""
    base = DOWNLOAD + folder
    title = folder.rstrip("/")
    if TRANSCRIPTOME.search(folder):
        return empty_row(catalog_id=f"GWH:{accession}", source="GWH", source_id=accession.split(".")[0],
                         title=title, claimed_level="transcriptome", notes="transcriptome assembly (Trinity), not read")
    fields = _metadata(client, accession)
    level = normalise_level(fields.get("claimed_level"))
    files, md5_name = [], ""
    if level in ("Chromosome", "Complete Genome"):
        files = [(n, s) for n, s in list_index(client.get(base)) if not n.endswith("/")]
        # The checksum file answers slowly (about a minute each), so the catalog records its URL and the
        # converter reads it when the genome is downloaded.
        md5_name = next((n for n, _ in files if n.endswith("_md5.txt")), "")
    genome, genome_size = _pick(files, r"\.genome\.fasta\.gz$", r"\.(?:fa|fasta|fna)\.gz$")
    gff, gff_size = _pick(files, r"\.gff3?\.gz$")
    protein, protein_size = _pick(files, r"protein\.(?:faa|fasta|fa)\.gz$", r"\.pep\.(?:fa|fasta)\.gz$")
    count = re.sub(r"[^\d]", "", fields.get("chromosome_count", ""))
    notes = []
    if not fields:
        notes.append("no metadata from the API or the assembly page")
    if fields.get("accession") and fields["accession"] != accession:
        notes.append(f"page shows {fields['accession']}")
    if level in ("Chromosome", "Complete Genome") and not genome:
        notes.append("no genome FASTA in the download folder")
    organism = fields.get("organism_name") or " ".join(title.split("_")[:2])
    return empty_row(
        catalog_id=f"GWH:{accession}", source="GWH", source_id=accession.split(".")[0],
        source_version=accession.split(".")[1] if "." in accession else "",
        landing_url=PAGE.format(accession), title=title, organism_name=organism,
        source_taxid=fields.get("source_taxid", ""),
        assembly_name=_assembly_name(folder, organism, accession),
        claimed_level=fields.get("claimed_level", ""), level=level,
        level_evidence=f"GWH assembly level ({fields.get('from', '')})" if level else "",
        chromosome_count=count if count not in ("", "0") else "",
        total_length=re.sub(r"[^\d]", "", fields.get("total_length", "")),
        release_date=fields.get("release_date", ""),
        bioproject=fields.get("bioproject", ""), biosample=fields.get("biosample", ""),
        doi=";".join(fields.get("dois", [])), pmid=";".join(fields.get("pmids", [])), publication=plain(fields.get("publication", "")).strip("- "),
        license="GWH data policy (https://ngdc.cncb.ac.cn/gwh/policy)",
        insdc_mentions=insdc_mentions(fields.get("publication", "")),
        genome_url=base + genome if genome else "", genome_bytes=genome_size or "",
        gff_url=base + gff if gff else "", gff_bytes=gff_size or "",
        protein_url=base + protein if protein else "", protein_bytes=protein_size or "",
        has_annotation=bool(gff), checksum_url=base + md5_name if md5_name else "",
        notes="; ".join(notes + (["claims chromosome scale in title"] if CHROMOSOME_CLAIM.search(folder) else [])),
    )


def _assembly_name(folder, organism, accession):
    """The folder is <Organism_name>_<assembly name>_<accession>/."""
    name = folder.rstrip("/")
    if name.endswith("_" + accession):
        name = name[:-len(accession) - 1]
    prefix = organism.replace(" ", "_") + "_"
    return name[len(prefix):] if organism and name.startswith(prefix) else name


def catalog(client, limit=None, progress=None, workers=3):
    """Rows in folder order. Requests from the worker threads share the client's spacing."""
    from concurrent.futures import ThreadPoolExecutor
    folders = assembly_folders(client)[:limit]
    rows = [None] * len(folders)

    def one(i):
        folder, accession = folders[i]
        try:
            rows[i] = record(client, folder, accession)
        except Exception as error:  # noqa: BLE001 - one bad page must not stop the catalog
            rows[i] = empty_row(catalog_id=f"GWH:{accession}", source="GWH", source_id=accession.split(".")[0],
                                title=folder.rstrip("/"), notes=f"not read: {type(error).__name__}: {error}")
        return i

    with ThreadPoolExecutor(workers) as pool:
        for done, _ in enumerate(pool.map(one, range(len(folders))), 1):
            if progress and done % 100 == 0:
                progress(f"GWH {done}/{len(folders)}")
    return rows
