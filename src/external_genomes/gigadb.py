"""Read GigaDB, the GigaScience journals' data repository.

GigaDB's public API lists every dataset DOI (https://gigadb.org/api/list) and
returns each dataset as JSON (https://gigadb.org/api/dataset/?doi=<number>):
title, description, samples with NCBI taxids, linked papers, INSDC accessions,
and every file with its type, size and download URL. Datasets are CC0.

A dataset becomes one catalog row per species whose genome FASTA it shares. A
dataset of several species gives a row only for a species a genome file can be
tied to by name. Submitter contact details in the JSON are never read.
"""
import re

from .catalog import CHROMOSOME_CLAIM, claimed_chromosome_count, empty_row, insdc_mentions, plain
from .figshare import _GENOMIC_WORDS, _choose, _words, classify_files

API = "https://gigadb.org/api"
LICENSE = "CC0 1.0 (GigaDB)"
# GigaDB's own file types that are never the genome, annotation or proteins, whatever the file is called.
_SKIP_TYPES = {"coding sequence", "transcriptome sequence", "repeat sequence", "alignments", "sequence variants", "snps",
               "phylogenetic tree", "image", "tabular data", "readme", "script", "busco", "text", "video",
               "expression data", "mass spectrometry data"}
_CHROMOSOME_FILE = r"(?<![a-z])chr|chromosome|(?<![a-z])hic|hi-c|final|genome"
_GENERIC = {"fa", "fasta", "fna", "gz", "gff", "gff3", "gtf", "pep", "protein", "proteins", "genome", "assembly",
            "annotation", "final", "v", "sequence", "sequences", "cds", "gene", "genes"}


def _closest(candidates, genome, prefer, avoid):
    """The annotation or protein file that belongs with the chosen genome: most shared name words, then preference."""
    mine = set(_words(genome["name"])) - _GENERIC
    kept = [f for f in candidates if not re.search(avoid, f["name"], re.I)] or candidates
    if not kept:
        return None
    return max(kept, key=lambda f: (len(mine & set(_words(f["name"]))), bool(re.search(prefer, f["name"], re.I)),
                                    int(f.get("size") or 0)))


def dataset_dois(client):
    return [doi for doi in client.get_json(f"{API}/list")["data"] if doi.startswith("10.5524/")]


def dataset(client, doi):
    return client.get_json(f"{API}/dataset/?doi={doi.split('/', 1)[1]}", allow_missing=True)


def _files(data):
    """GigaDB files in the shape figshare.classify_files reads, without types that are never wanted."""
    out = []
    for f in data.get("files") or []:
        kind = (f.get("data_type") or "").strip().lower()
        if kind in _SKIP_TYPES:
            continue
        attributes = f.get("file_attributes") or []
        md5 = next((a["MD5 checksum"] for a in attributes if isinstance(a, dict) and a.get("MD5 checksum")), "")
        out.append({"name": f.get("file_name", ""), "size": int(f.get("file_size") or 0), "download_url": f.get("url", ""),
                    "computed_md5": md5, "description": f.get("description") or "", "kind": kind})
    return out


def _species(data):
    """(scientific name, taxid) of each sample species, in sample order, without duplicates."""
    seen = {}
    for sample in data.get("samples") or []:
        name = plain(sample.get("scientific_name") or "").strip()
        if name and name.lower() not in ("none", "null") and name not in seen:
            seen[name] = str(sample.get("taxonomic_id") or "")
    return list(seen.items())


def _title_species(title, files):
    """A binomial in a dataset title that a genome file name also points at, for datasets that list no sample."""
    for match in re.finditer(r"\b([A-Z][a-z]{2,}) ([a-z]{3,})\b", title):
        name = match.group(0)
        if any(_ties(name, f["name"]) for f in files):
            return name
    return ""


def _ties(name, file_name):
    """Whether a file name points at a species: its epithet or genus as a word, or a code such as Hmac or HM."""
    words = name.split()
    if len(words) < 2:
        return False
    genus, epithet = words[0].lower(), words[1].lower()
    tokens = _words(file_name)
    if epithet in tokens or genus in tokens:
        return True
    compact = re.sub(r"[^a-z]", "", file_name.lower())
    codes = {genus[0] + epithet[:3], genus[:3] + epithet[:3], genus[0] + epithet[:2]}
    return any(compact.startswith(code) for code in codes)


def _accessions(details):
    out = []
    for entry in ((details or {}).get("accessions") or {}).get("gigadb") or []:
        value = entry.split(":", 1)[-1].strip()
        if re.match(r"^(PRJ|SAM|GC[AF]_)", value):
            out.append(value)
    return out


def records(data):
    """Catalog rows for one GigaDB dataset JSON ({"dataset", "files", "samples"}); [] when it shares no genome."""
    ds = data.get("dataset") or {}
    files = _files(data)
    genomes, archives, gffs, proteins = classify_files(files)
    proteins += [f for f in genomes if f["kind"] == "protein sequence"]       # GigaDB's type outranks the name
    genomes = [f for f in genomes if f["kind"] not in ("protein sequence", "annotation")]
    text = plain(ds.get("title", "")) + " " + plain(ds.get("description", ""))
    if not (genomes or archives) or not _GENOMIC_WORDS.search(text):
        return []
    species = _species(data)
    from_title = not species and _title_species(plain(ds.get("title", "")), genomes + archives)
    if from_title:
        species = [(from_title, "")]
    details = ds.get("additional_details") or {}
    pubs = details.get("peer_reviewed_pubs") or []
    accessions = _accessions(details)
    number = str(ds.get("dataset_id") or ds.get("doi", "").split("/")[-1])
    rows = []
    groups = [(name, taxid, genomes, gffs, proteins) for name, taxid in species] if len(species) <= 1 else [
        (name, taxid, [f for f in genomes if _ties(name, f["name"])], [f for f in gffs if _ties(name, f["name"])],
         [f for f in proteins if _ties(name, f["name"])]) for name, taxid in species]
    if not species:
        groups = [("", "", genomes, gffs, proteins)]
    for name, taxid, mine, my_gffs, my_proteins in groups:
        if len(species) > 1 and not mine:
            continue                                  # a sample species with no genome file of its own
        genome = _choose(mine, prefer=_CHROMOSOME_FILE + r"|hap1|primary") or (
            _choose(archives) if len(species) <= 1 else None)
        if not genome:
            continue
        gff = _closest(my_gffs, genome, prefer=r"gff3|final|evm|braker|maker|gene", avoid=r"repeat|(?<![a-z])te(?![a-z])|rna|snp")
        protein = _closest(my_proteins, genome, prefer=r"final|longest|evm|braker", avoid=r"cds")
        claim = CHROMOSOME_CLAIM.search(text + " " + genome["description"] + " " + genome["name"].replace("_", " "))
        named = not claim and bool({"chr", "chrs", "chromosome", "chromosomes", "lg"} & set(_words(genome["name"])))
        notes = [f"genome file {genome['name']}"] + (["species from the title: the dataset lists no sample"] if from_title else [])
        if len(mine) > 1:
            notes.append("several genome FASTAs: " + ", ".join(f["name"] for f in mine[:6]))
        if len(species) > 1:
            notes.append(f"dataset has {len(species)} species; files tied to this one by name")
        catalog_id = f"GIGADB:{number}" if len(species) <= 1 else f"GIGADB:{number}:{name.replace(' ', '_')}"
        rows.append(empty_row(
            catalog_id=catalog_id, source="GigaDB", source_id=number, source_version="",
            landing_url=f"https://gigadb.org/dataset/{number}", source_doi=ds.get("doi", ""),
            title=plain(ds.get("title", "")), organism_name=name, source_taxid=taxid,
            claimed_level=claim.group(0) if claim else "", level="Chromosome" if claim or named else "",
            level_evidence="claimed in the GigaDB title, description or genome file" if claim else
            "genome file named as chromosomes (name only)" if named else "",
            chromosome_count=claimed_chromosome_count(text) or "",
            release_date=ds.get("publication_date", ""),
            bioproject=";".join(a for a in accessions if a.startswith("PRJ")),
            doi=(pubs[0].get("doi") or "").lower() if pubs else "", pmid=(pubs[0].get("pmid") or "") if pubs else "",
            publication=";".join(p.get("doi", "") for p in pubs if p.get("doi")), license=LICENSE,
            insdc_mentions=insdc_mentions(text, " ".join(accessions)),
            genome_url=genome["download_url"], genome_bytes=genome["size"], genome_md5=genome["computed_md5"],
            gff_url=(gff or {}).get("download_url", ""), gff_bytes=(gff or {}).get("size", ""),
            gff_md5=(gff or {}).get("computed_md5", ""),
            protein_url=(protein or {}).get("download_url", ""), protein_bytes=(protein or {}).get("size", ""),
            protein_md5=(protein or {}).get("computed_md5", ""),
            has_annotation=bool(gff), notes="; ".join(notes)))
    return rows


def catalog(client, limit=None, progress=None):
    dois = dataset_dois(client)[:limit]
    rows = []
    for n, doi in enumerate(dois, 1):
        answer = dataset(client, doi)
        if answer and answer.get("data"):
            rows.extend(records(answer["data"]))
        if progress and n % 200 == 0:
            progress(f"GigaDB {n}/{len(dois)}, {len(rows)} rows")
    return rows
