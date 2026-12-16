"""From the download store to converted build files, for many catalog rows at once.

Some sources share a genome inside a zip or tar archive, sometimes with the
annotation and proteins beside it. unpack() copies the genome, GFF and protein
FASTA it finds into <accession dir>/unpacked/, leaving the archive in place:
nothing in the store is deleted. convert_row() then runs convert.convert on the
row's files.
"""
import re
import shutil
import tarfile
import zipfile
from pathlib import Path

from . import convert, fetch
from .figshare import classify_files

_TAR_NAME = re.compile(r"\.(?:tar|tar\.gz|tgz|tar\.bz2|tbz2|tar\.xz)$", re.I)


def local_files(row, store):
    """{role: path} for each of the row's files that the store holds complete."""
    folder = fetch.accession_dir(store, row)
    out = {}
    for role in fetch.ROLES:
        url = row.get(f"{role}_url")
        if url:
            path = folder / fetch._name(url, role)
            if path.exists():
                out[role] = path
    return out


def _archive(path, name):
    """'zip', 'tar' or '' for a downloaded file, judged by its first bytes and its file name."""
    with open(path, "rb") as handle:
        magic = handle.read(4)
    if magic.startswith(b"PK\x03\x04"):
        return "zip"
    if _TAR_NAME.search(name) or name.lower().endswith(".tar") or not re.search(r"\.(?:fa|fasta|fna)(?:\.gz)?$", name, re.I):
        return "tar" if tarfile.is_tarfile(path) else ""   # figshare files often have no name: judge by the tar header
    return ""


def _safe(name):
    return re.sub(r"[^A-Za-z0-9_.-]", "_", Path(name).name) or "member"


def _genome_member(genomes):
    """The scaffolded genome among an archive's FASTAs: chromosome or final files before contigs, then the largest."""
    def rank(f):
        name = f["name"].lower()
        return (bool(re.search(r"(?<![a-z])chr|chromosome|final|scaffold|hic", name)),
                not re.search(r"ctg|contig|hap2|alt(?![a-z])", name), f["size"])
    return max(genomes, key=rank, default=None)


def unpack(path, dest, name=None):
    """Copy the genome, GFF and protein FASTA out of a zip or tar archive into dest. {role: path}, or {} if not an archive."""
    kind = _archive(path, name or Path(path).name)
    if not kind:
        return {}
    if kind == "zip":
        archive = zipfile.ZipFile(path)
        members = [{"name": Path(i.filename).name, "size": i.file_size, "member": i}
                   for i in archive.infolist() if not i.is_dir() and not Path(i.filename).name.startswith("._")]
        opener = archive.open
    else:
        archive = tarfile.open(path)
        members = [{"name": Path(m.name).name, "size": m.size, "member": m}
                   for m in archive.getmembers() if m.isfile() and not Path(m.name).name.startswith("._")]
        opener = archive.extractfile
    genomes, _, gffs, proteins = classify_files(members)
    genome = _genome_member(genomes)
    stem = genome["name"].split(".")[0].lower() if genome else ""

    def paired(f):                                # annotation of the chosen genome before others, then the largest
        return (bool(stem) and f["name"].split(".")[0].lower() == stem, f["size"])
    picks = {"genome": genome,
             "gff": max(gffs, key=paired, default=None),
             "protein": max(proteins, key=paired, default=None)}
    dest = Path(dest)
    dest.mkdir(parents=True, exist_ok=True)
    out = {}
    for role, member in picks.items():
        if not member:
            continue
        target = dest / _safe(member["name"])
        if not (target.exists() and target.stat().st_size == member["size"]):
            staged = target.with_name(target.name + ".partial")
            with opener(member["member"]) as source, open(staged, "wb") as sink:
                shutil.copyfileobj(source, sink, 1 << 22)
            staged.replace(target)
        out[role] = target
    archive.close()
    return out


def convert_row(row, store, out_dir, threads=2):
    """Convert one downloaded catalog row; returns the converter's report with the files used."""
    files = local_files(row, store)
    if "genome" not in files:
        raise FileNotFoundError(f"{row['catalog_id']}: no downloaded genome in the store")
    inside = unpack(files["genome"], files["genome"].parent / "unpacked")
    if inside:
        if "genome" not in inside:
            raise convert.ConversionError(f"{row['catalog_id']}: the archive holds no genome FASTA")
        files = {**{k: v for k, v in inside.items()}, **{k: v for k, v in files.items() if k != "genome"}}
    count = int(row["chromosome_count"]) if str(row.get("chromosome_count") or "").isdigit() else None
    report = convert.convert(row["catalog_id"], files["genome"], Path(out_dir) / convert.file_accession(row["catalog_id"]),
                             gff=files.get("gff"), protein=files.get("protein"), source=row.get("source", ""),
                             chromosome_count=count, organism=row.get("organism_name", ""), threads=threads)
    report["files_used"] = {role: str(path) for role, path in files.items()}
    return report
