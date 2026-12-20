"""DNA Zoo chromosome-length assemblies (https://www.dnazoo.org).

The public bucket is listed through its Wasabi endpoint; the AWS endpoint lists
it but refuses object reads. Each folder holds one assembly and a README.json
with the organism, the karyotype and the draft assembly it was scaffolded from.
The draft's INSDC accession goes in derived_from: a Hi-C assembly built on an
INSDC draft is a different assembly unless its chromosome lengths match one.
"""
import json
import re
import xml.etree.ElementTree as ET
from urllib.parse import quote

from .catalog import empty_row, haploid_from_karyotype, insdc_mentions

BUCKET = "https://dnazoo.s3.wasabisys.com/"
_NS = {"s3": "http://s3.amazonaws.com/doc/2006-03-01/"}


def _list(client, prefix="", delimiter=""):
    """(keys with sizes and ETags, common prefixes) for one bucket listing, following continuation tokens."""
    keys, prefixes, token = [], [], None
    while True:
        url = f"{BUCKET}?list-type=2&prefix={quote(prefix)}" + (f"&delimiter={delimiter}" if delimiter else "")
        if token:
            url += "&continuation-token=" + quote(token)
        root = ET.fromstring(client.get(url))
        for item in root.findall("s3:Contents", _NS):
            keys.append((item.findtext("s3:Key", namespaces=_NS), int(item.findtext("s3:Size", namespaces=_NS)),
                         item.findtext("s3:ETag", namespaces=_NS).strip('"')))
        prefixes += [p.findtext("s3:Prefix", namespaces=_NS) for p in root.findall("s3:CommonPrefixes", _NS)]
        token = root.findtext("s3:NextContinuationToken", namespaces=_NS)
        if not token:
            return keys, prefixes


def _version(name):
    numbers = re.findall(r"_v(\d+)", name)
    return int(numbers[-1]) if numbers else 0


def _best(files, pattern, exclude=r"repeat|trf|windowmask|transcript|cds"):
    hits = [f for f in files if re.search(pattern, f[0], re.I) and not re.search(exclude, f[0], re.I)]
    return max(hits, key=lambda f: (_version(f[0]), f[1]), default=(None, None, None))


def _md5(etag):
    """An S3 ETag is the MD5 only for single-part uploads."""
    return etag if re.fullmatch(r"[0-9a-f]{32}", etag or "") else ""


def record(client, folder):
    keys, _ = _list(client, folder)
    top = [(k[len(folder):], size, etag) for k, size, etag in keys if "/" not in k[len(folder):]]
    readme = next((k for k, _, _ in top if k == "README.json"), None)
    info = {}
    if readme:
        try:
            info = json.loads(client.get(BUCKET + quote(folder + readme)))
        except ValueError:
            info = {}
    organism = (info.get("organism") or {})
    chrom = info.get("chromlengthAssembly") or {}
    draft = info.get("draftAssembly") or {}
    name = chrom.get("name", "")
    # Use the release named by README, including a published product under supp/.
    # An earlier processing stage can be the only FASTA at the top level.
    available = {k[len(folder):]: (k[len(folder):], size, etag) for k, size, etag in keys}
    genome = None
    if name and "/" not in name and "\\" not in name and name not in (".", ".."):
        genome = available.get(name + ".fasta.gz") or available.get("supp/" + name + ".fasta.gz")
    genome = genome or _best(top, r"_HiC\.fasta\.gz$")
    gff = _best(top, r"\.gff3?\.gz$")
    protein = _best(top, r"protein[s]?.*\.fa(?:sta)?\.gz$")
    # A similarly named layout may describe the input draft. Only use an exact sibling.
    stem = genome[0][:-len(".fasta.gz")] if genome[0] else ""
    layout = available.get(stem + ".assembly") if stem else None
    if stem.startswith("supp/"):
        gff = available.get(stem + ".gff3.gz") or available.get(stem + ".gff.gz") or (None, None, None)
        protein = _best([v for k, v in available.items() if k.startswith(stem + ".")],
                        r"protein[s]?.*\.fa(?:sta)?\.gz$")
    notes = chrom.get("notes") or []
    karyotype = chrom.get("karyotype", "")
    url = lambda f: BUCKET + quote(folder + f[0]) if f and f[0] else ""
    if not readme and not (genome and genome[0]):
        return None                     # not an assembly folder ("annotations", "Preliminary")
    from_folder = " ".join(folder.rstrip("/").split("__")[0].split("_")[:3])
    binomial = organism.get("binomial") or from_folder
    notes = [str(n) for n in notes if str(n).strip() not in ("", "}")]
    if from_folder.lower() != binomial.lower():
        notes.append(f"species candidates: {from_folder}")   # README typos and common names
    return empty_row(
        catalog_id=f"DNAZOO:{folder.rstrip('/')}", source="DNA Zoo", source_id=folder.rstrip("/"),
        landing_url=f"https://www.dnazoo.org/assemblies/{binomial.lower().replace(' ', '_')}",
        title=f"{organism.get('vernacular', '')} ({binomial}) {name}".strip(),
        organism_name=binomial, assembly_name=name,
        claimed_level="chromosome-length" if chrom else "", level="Chromosome" if chrom and genome and genome[0] else "",
        level_evidence="DNA Zoo chromosome-length assembly" if chrom else "",
        chromosome_count=haploid_from_karyotype(karyotype) or "", karyotype=karyotype,
        total_length=re.sub(r"[^\d]", "", str(chrom.get("totalScaffoldLength", ""))),
        publication=draft.get("reference", ""),
        license="DNA Zoo terms (https://www.dnazoo.org/methods): open use, cite DNA Zoo",
        insdc_mentions=insdc_mentions(" ".join(map(str, notes))),
        derived_from=draft.get("ncbiAccession", ""),
        genome_url=url(genome), genome_bytes=(genome or (0, ""))[1] or "", genome_md5=_md5((genome or ("", "", ""))[2]),
        gff_url=url(gff), gff_bytes=gff[1] or "", gff_md5=_md5(gff[2]),
        protein_url=url(protein), protein_bytes=protein[1] or "", protein_md5=_md5(protein[2]),
        assembly_layout_url=url(layout), has_annotation=bool(gff[0]),
        notes="; ".join(notes),
    )


def catalog(client, limit=None, progress=None):
    _, folders = _list(client, "", "/")
    folders = [f for f in folders if f not in ("./",)][:limit]
    rows = []
    for i, folder in enumerate(folders, 1):
        row = record(client, folder)
        if row:
            rows.append(row)
        if progress and i % 50 == 0:
            progress(f"DNA Zoo {i}/{len(folders)}")
    return rows


def layout_lengths(text, gap=500):
    """Scaffold lengths from a Juicebox .assembly file, longest first.

    Each > line declares a component name, index and length. A signed path can
    explicitly refer to a named hic_gap component many times. Each occurrence
    already contributes its declared length. Only paths without gap components
    use the legacy implicit gap between neighboring components.
    """
    if "\x00" in text:
        raise ValueError("binary data in layout")
    contig = {}
    gaps = set()
    scaffolds = []
    for line in text.splitlines():
        if line.startswith(">"):
            fields = line[1:].split()
            if len(fields) != 3:
                raise ValueError(f"not a Juicebox .assembly contig line: {line[:80]!r}")
            index, length = int(fields[1]), int(fields[2])
            if index <= 0 or length <= 0 or index in contig:
                raise ValueError("invalid or repeated layout component")
            contig[index] = length
            if re.fullmatch(r"hic_gap(?:_\d+)?", fields[0], re.I):
                gaps.add(index)
        elif line.strip():
            members = [abs(int(x)) for x in line.split()]
            missing = [m for m in members if m not in contig]
            if missing:
                raise ValueError(f"layout names contig {missing[0]}, which it does not define")
            implicit = gap * (len(members) - 1) if gaps.isdisjoint(members) else 0
            scaffolds.append(sum(contig[m] for m in members) + implicit)
    return sorted(scaffolds, reverse=True)
