"""The catalog of genomes from repositories outside INSDC: one row per assembly, one schema for every source."""
import csv
import html
import re

COLUMNS = [
    "catalog_id",          # SOURCE:identifier, unique across sources; also the accession the converter writes
    "source", "source_id", "source_version", "landing_url",
    "source_doi",          # the deposit's own DOI (a figshare item), when it has one; doi is the paper's
    "title",
    "organism_name", "source_taxid", "ncbi_taxid", "taxid_method", "lineage_metazoa",
    "assembly_name", "claimed_level", "level", "level_evidence", "chromosome_count", "karyotype",
    "total_length", "release_date",
    "bioproject", "biosample", "doi", "pmid", "publication", "paper_title", "license",
    "insdc_mentions",      # INSDC accessions named in the record (assemblies, projects, samples)
    "derived_from",        # an INSDC assembly this one was built from (DNA Zoo draft), not a duplicate by itself
    "genome_url", "genome_bytes", "genome_md5",
    "gff_url", "gff_bytes", "gff_md5",
    "protein_url", "protein_bytes", "protein_md5",
    "assembly_layout_url", # DNA Zoo .assembly file: chromosome lengths without the FASTA
    "checksum_url",        # a file of MD5 sums for the downloads, when the source has one
    "has_annotation", "notes",
]

# Assembly levels as NCBI spells them, which src/nuclear.py LEVELS expects.
_LEVELS = {"chromosome": "Chromosome", "complete genome": "Complete Genome", "complete": "Complete Genome",
           "scaffold": "Scaffold", "contig": "Contig"}

CHROMOSOME_CLAIM = re.compile(                    # "near-chromosome scale" is a claim of less
    r"(?<!near-)(?<!near )(?<!nearly )"
    r"(?:chromosome[- ]?(?:level|scale|length|anchored|resolved)|telomere[- ]to[- ]telomere|\bT2T\b|gap[- ]free"
    r"|pseudo-?chromosome|chromosomal[- ](?:level|scale|genome|assembly))", re.I)
_COUNT = re.compile(
    r"\b(\d{1,3}|one|two|three|four|five|six|seven|eight|nine|ten|eleven|twelve)\s+"
    r"(?:\w+[- ])?(?:(?:pseudo-?)?chromosomes|pseudo-?molecules)\b|\b(?:anchored|assigned|organi[sz]ed|placed|clustered)\s+"
    r"(?:in|into|onto|to)\s+(\d{1,3})\s+(?:\w+\s+)?(?:(?:pseudo-?)?chromosomes|pseudo-?molecules)", re.I)
_WORDS = dict(one=1, two=2, three=3, four=4, five=5, six=6, seven=7, eight=8, nine=9, ten=10, eleven=11, twelve=12)
INSDC = re.compile(r"\b(GC[AF]_\d{9}\.\d+|PRJ(?:NA|EB|DB)\d+|SAM(?:N|EA|D)\d+|[A-Z]{4}(?:[A-Z]{2})?\d{2}0{6,7}(?:\.\d+)?)\b")


def normalise_level(text):
    """NCBI's spelling of an assembly level, or '' when the text names none."""
    text = str(text or "").strip().lower()
    if text in _LEVELS:
        return _LEVELS[text]
    if re.search(r"\bchromosom", text):     # GWH: "Draft genome in chromosome level"
        return "Chromosome"
    if re.search(r"\bscaffold", text):
        return "Scaffold"
    if re.search(r"\bcontig", text):
        return "Contig"
    return ""


def plain(text):
    """Text without HTML tags or entities, on one line."""
    return re.sub(r"\s+", " ", html.unescape(re.sub(r"<[^>]+>", " ", str(text or "")))).strip()


def claimed_chromosome_count(text):
    """The number of chromosomes a description claims, if it states exactly one number."""
    counts = set()
    for match in _COUNT.finditer(plain(text)):
        word = (match.group(1) or match.group(2)).lower()
        number = _WORDS.get(word) or int(word)
        if 0 < number < 400:
            counts.add(number)
    return counts.pop() if len(counts) == 1 else None


def insdc_mentions(*texts):
    found = []
    for text in texts:
        for accession in INSDC.findall(plain(text)):
            if accession not in found:
                found.append(accession)
    return found


def haploid_from_karyotype(text):
    """'2n=38' -> 19. None when the karyotype is missing or odd."""
    match = re.search(r"2n\s*=\s*(\d+)", str(text or ""))
    if match and int(match.group(1)) % 2 == 0:
        return int(match.group(1)) // 2
    return None


def empty_row(**values):
    row = dict.fromkeys(COLUMNS, "")
    unknown = set(values) - set(COLUMNS)
    if unknown:
        raise KeyError(f"unknown catalog columns: {sorted(unknown)}")
    row.update({k: "" if v is None else v for k, v in values.items()})
    return row


def write(rows, path):
    with open(path, "w", newline="") as handle:
        writer = csv.DictWriter(handle, COLUMNS, delimiter="\t", lineterminator="\n")
        writer.writeheader()
        for row in rows:
            writer.writerow({k: _cell(row.get(k, "")) for k in COLUMNS})


def read(path):
    """Rows of a catalog TSV; columns added since it was written are present and empty."""
    with open(path, newline="") as handle:
        rows = list(csv.DictReader(handle, delimiter="\t"))
    for row in rows:
        for column in COLUMNS:
            row.setdefault(column, "")
    return rows


def _cell(value):
    if isinstance(value, (list, tuple)):
        value = ";".join(map(str, value))
    return re.sub(r"[\t\r\n]+", " ", str(value))
