"""Convert an external genome into the files the Chrombase build writes for an NCBI assembly.

For accession ACC (a catalog_id with ':' replaced by '_') the output folder gets:

  ACC.scaffold_df.all.tsv   every sequence, in NCBI sequence-report columns, plus chromosome_call
  ACC.scaffold_df.chr.tsv   the nuclear chromosome-scale rows that src/nuclear.py keeps
  ACC.chr.fasta.gz          those sequences, 80 columns, checked as the NCBI download is
  ACC.gff                   with an annotation: NCBI-style gene/mRNA/CDS lines, protein_id on each CDS
  ACC.pep                   the matching proteins, one per protein_id in the GFF
  ACC.conversion.json       how chromosomes and proteins were identified, and every warning

These are the inputs prep_chrom_file_from_NCBI (scripts/NCBIgff2chrom.py) reads,
so the rest of the build runs unchanged. NCBI marks chromosomes in a sequence
report; an external FASTA does not, so the chromosome call is inferred and
recorded per sequence.
"""
import bz2
import csv
import gzip
import io
import json
import lzma
import re
import zlib
from collections import defaultdict
from pathlib import Path

import GenDB
from nuclear import exclusion

ORGANELLE = re.compile(r"mito|chrM\b|^MT$|^mt\b|_mt$|chloroplast|plastid|apicoplast|kinetoplast", re.I)
_CHR_NAME = re.compile(
    r"(?:^|[_.|-])(?:chr(?:omosome)?|lg|linkage[_-]?group|pseudo[_-]?chr(?:omosome)?|super(?:[_-]?scaffold)?)"
    r"[_.-]?(\d{1,3}[A-Za-z]?|[XYZWUV]\d{0,2}|[IVX]{1,6}|[A-Z])$", re.I)
_BARE_CHR = re.compile(r"^(?:\d{1,3}[A-Za-z]?|[XYZW]\d{0,2})$")
_NOT_CHR = re.compile(r"random|unloc|unplaced|^chrun|^un\b|_un_|contig|ctg|fragment|debris|alt|hap2", re.I)
_GWH_DESC = re.compile(r"^(Chromosome|Linkage Group|Plasmid|Mitochondrion|Chloroplast)\s*(\S*)", re.I)
MIN_BREAK = 2.0          # smallest chromosome / largest other sequence, for a call made from sizes
MIN_SHARE = 0.70         # the chromosomes must hold this share of the assembly
CHROMOSOME_ONLY_MAX = 100              # a file this short with no sequence under the minimum holds only chromosomes
CHROMOSOME_ONLY_MIN_BP = 1_000_000


class ConversionError(ValueError):
    pass


def file_accession(catalog_id):
    """FIGSHARE:35275384.1 -> FIGSHARE_35275384.1, usable as a Snakemake wildcard and a file prefix."""
    safe = re.sub(r"[^A-Za-z0-9_.-]", "_", catalog_id.replace(":", "_"))
    if not safe or safe.startswith((".", "-")):
        raise ConversionError(f"cannot make a file name from {catalog_id!r}")
    return safe


def open_text(path):
    """Open plain, gzip, bzip2 or xz text, told apart by the first bytes (figshare files have no suffix)."""
    with open(path, "rb") as handle:
        magic = handle.read(6)
    if magic.startswith(b"\x1f\x8b"):
        raw = gzip.open(path, "rb")
    elif magic.startswith(b"BZh"):
        raw = bz2.open(path, "rb")
    elif magic.startswith(b"\xfd7zXZ\x00"):
        raw = lzma.open(path, "rb")
    else:
        raw = open(path, "rb")
    return io.TextIOWrapper(raw, encoding="utf-8", errors="replace")


def index_fasta(path):
    """[(name, description, length)] in file order."""
    records, name, desc, length = [], None, "", 0
    seen = set()
    with open_text(path) as handle:
        for line in handle:
            if line.startswith(">"):
                if name is not None:
                    records.append((name, desc, length))
                fields = line[1:].strip().split(None, 1)
                if not fields:
                    raise ConversionError("empty FASTA header")
                name, desc, length = fields[0], fields[1] if len(fields) > 1 else "", 0
                if name in seen:
                    raise ConversionError(f"duplicate sequence name {name}")
                seen.add(name)
            elif name is not None:
                length += len(line.strip())
    if name is not None:
        records.append((name, desc, length))
    if not records:
        raise ConversionError("no sequences in the genome FASTA")
    return records


def call_chromosomes(records, source="", chromosome_count=None):
    """Per record: (location, chr_name, role, method); plus the overall method and warnings."""
    warnings = []
    calls = {}
    nuclear = []
    for name, desc, length in records:
        if ORGANELLE.search(name) or ORGANELLE.search(desc.split("OriSeqID=")[0]):
            calls[name] = ("Mitochondrion", "MT", "assembled-molecule", "organelle name")
        else:
            nuclear.append((name, desc, length))

    # GWH writes the molecule type into each header: "Chromosome 1  Complete=T  OriSeqID=Chr1  Len=..."
    gwh = [(n, _GWH_DESC.match(d)) for n, d, _ in nuclear] if source.lower() == "gwh" else []
    if gwh and any(m for _, m in gwh):
        for name, match in gwh:
            if match and match.group(1).lower() in ("chromosome", "linkage group"):
                calls[name] = ("Chromosome", match.group(2) or name, "assembled-molecule", "GWH header")
            else:
                calls[name] = ("", "Un", "unplaced-scaffold", "GWH header")
        method = "GWH header"
    else:
        named = {n: m.group(1) for n, _, _ in nuclear
                 if (m := _CHR_NAME.search(n)) and not _NOT_CHR.search(n)}
        if not named:                              # bare names: 1, 2, ... 38, Z, W
            bare = {n: n for n, _, _ in nuclear if _BARE_CHR.match(n)}
            numbered_scaffolds = len(bare) == len(nuclear) and min(r[2] for r in nuclear) < CHROMOSOME_ONLY_MIN_BP
            named = bare if len(bare) >= 5 and not numbered_scaffolds else {}
        by_size = sorted(nuclear, key=lambda r: -r[2])
        if named and len(named) <= 200:
            chosen, method = set(named), "sequence names"
            if chromosome_count and not (chromosome_count - 2 <= len(chosen) <= chromosome_count + 3):
                warnings.append(f"{len(chosen)} sequences are named as chromosomes; the source states {chromosome_count}")
        elif chromosome_count and chromosome_count <= len(by_size):
            chosen, method = {r[0] for r in by_size[:chromosome_count]}, "the stated number of longest sequences"
        elif len(by_size) <= CHROMOSOME_ONLY_MAX and by_size[-1][2] >= CHROMOSOME_ONLY_MIN_BP:
            chosen, method = {r[0] for r in by_size}, "every sequence (a file of chromosomes only)"
            warnings.append(f"all {len(by_size)} sequences were taken as chromosomes: the file has no small sequences")
        else:
            chosen, method = _size_break(by_size), "a break in sequence sizes"
            if not chosen:                         # a weaker drop (3-fold), still holding MIN_SHARE of the assembly
                chosen, method = _size_break(by_size, min_ratio=3.0), "a 3-fold break in sequence sizes"
            if not chosen:                         # a 2.5-fold drop with nearly all of the assembly above it
                chosen, method = _size_break(by_size, min_ratio=2.5, min_share=0.95), "a 2.5-fold break in sequence sizes"
            if not chosen:
                raise ConversionError("chromosomes could not be identified from names, a stated count or sizes")
            warnings.append("chromosomes were called from sizes alone; check before use")
        chosen_lengths = [r[2] for r in by_size if r[0] in chosen]
        others = [r[2] for r in by_size if r[0] not in chosen]
        total = sum(r[2] for r in by_size)
        if others and chosen_lengths and min(chosen_lengths) < MIN_BREAK * max(others):
            warnings.append(f"the smallest chromosome ({min(chosen_lengths):,} bp) is less than {MIN_BREAK:g} times "
                            f"the largest other sequence ({max(others):,} bp)")
        if total and sum(chosen_lengths) < MIN_SHARE * total:
            warnings.append(f"chromosomes hold {sum(chosen_lengths) / total:.0%} of the assembly")
        for name, _, _ in nuclear:
            if name in chosen:
                calls[name] = ("Chromosome", named.get(name, name), "assembled-molecule", method)
            else:
                calls[name] = ("", "Un", "unplaced-scaffold", method)
    return calls, method, warnings


def _size_break(by_size, max_chromosomes=200, min_ratio=5.0, min_share=MIN_SHARE):
    """The longest sequences above the first drop in length of min_ratio or more, if they hold min_share."""
    lengths = [r[2] for r in by_size]
    total = sum(lengths)
    running = 0
    for i in range(min(len(lengths) - 1, max_chromosomes)):
        running += lengths[i]
        if lengths[i] >= min_ratio * lengths[i + 1] and running >= min_share * total:
            return {r[0] for r in by_size[:i + 1]}
    return set()


def scaffold_table(accession, records, calls):
    rows = []
    for name, desc, length in records:
        location, chr_name, role, method = calls[name]
        rows.append({"assembly_accession": accession,
                     "assembly_unit": "non-nuclear" if location == "Mitochondrion" else "Primary Assembly",
                     "assigned_molecule_location_type": location, "chr_name": chr_name,
                     "genbank_accession": name, "length": length, "refseq_accession": "",
                     "role": role, "sequence_name": name, "chromosome_call": method})
    return rows


def _write_tsv(rows, path):
    with open(path, "w", newline="") as handle:
        writer = csv.DictWriter(handle, list(rows[0]), delimiter="\t", lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


# ----------------------------------------------------------------------------- annotation

def _attributes(field):
    """GFF3 key=value; or GTF key "value"; attributes as a dict of lists."""
    attrs = defaultdict(list)
    if re.search(r'\w+ "[^"]*"', field):
        for key, value in re.findall(r'(\w+) "([^"]*)"', field):
            attrs[key].append(value)
    else:
        for part in field.strip().strip(";").split(";"):
            if "=" in part:
                key, value = part.split("=", 1)
                attrs[key.strip()] += [v for v in value.split(",") if v]
    return attrs


def read_annotation(path):
    """Transcripts with CDS: {tid: {seqid, strand, gene, cds:[(start, end, phase)], protein_id}}."""
    transcripts, parent_gene = {}, {}
    with open_text(path) as handle:
        for line in handle:
            if line.startswith("#") or not line.strip():
                if line.startswith("##FASTA"):
                    break
                continue
            f = line.rstrip("\n").split("\t")
            if len(f) < 9:
                continue
            kind = f[2]
            attrs = _attributes(f[8])
            if kind in ("mRNA", "transcript") and attrs.get("ID"):
                parent_gene[attrs["ID"][0]] = (attrs.get("Parent") or attrs.get("gene_id") or [""])[0]
            if kind != "CDS":
                continue
            parents = attrs.get("Parent") or attrs.get("transcript_id") or []
            for tid in parents:
                t = transcripts.setdefault(tid, {"seqid": f[0], "strand": f[6], "cds": [],
                                                 "gene": (attrs.get("gene_id") or [""])[0],
                                                 "protein_id": (attrs.get("protein_id") or [""])[0]})
                if t["seqid"] != f[0] or t["strand"] != f[6]:
                    t["conflict"] = True
                phase = int(f[7]) if f[7] in ("0", "1", "2") else 0
                t["cds"].append((int(f[3]), int(f[4]), phase))
    for tid, t in transcripts.items():
        t["gene"] = t["gene"] or parent_gene.get(tid, "") or tid
    return transcripts


def read_proteins(path):
    """{id: sequence}, plus {token: id} for transcript names written in the headers."""
    sequences, aliases, name, parts = {}, {}, None, []
    with open_text(path) as handle:
        for line in handle:
            if line.startswith(">"):
                if name:
                    sequences[name] = "".join(parts)
                fields = line[1:].split()
                name, parts = fields[0], []
                for token in fields[1:]:
                    key, _, value = token.partition("=")
                    # GWH writes mRNA=<GWHT accession> and OriTrascriptID=<submitter's transcript id>.
                    if key.lower() in ("transcript", "mrna", "parent", "transcript_id", "rna", "tid",
                                       "oritrascriptid", "oritranscriptid", "oriid") and value:
                        aliases.setdefault(value.strip(";"), name)
            else:
                parts.append(line.strip())
    if name:
        sequences[name] = "".join(parts)
    return sequences, aliases


def _protein_candidates(tid, t):
    yield t.get("protein_id", "")
    yield tid
    for a, b in (("-RA", "-PA"), ("-R", "-P"), ("mRNA", "protein"), ("transcript", "protein"), ("rna-", ""),
                 ("rna", "pep"), (".t", ".p"), ("-T", "-P"), ("_t", "_p"), ("T", "P")):
        if a in tid:
            yield tid.replace(a, b)
            yield tid[::-1].replace(a[::-1], b[::-1], 1)[::-1]
    yield tid + ".p1"
    yield tid + "-P1"
    yield "cds." + tid
    yield tid.split("|")[-1]


def match_proteins(transcripts, proteins, aliases):
    matched = {}
    for tid, t in transcripts.items():
        for candidate in _protein_candidates(tid, t):
            pid = candidate if candidate in proteins else aliases.get(candidate)
            if candidate and pid:
                matched[tid] = pid
                break
    return matched


_CODONS = {a + b + c: aa for (a, b, c), aa in zip(
    ((x, y, z) for x in "TCAG" for y in "TCAG" for z in "TCAG"),
    "FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG")}
_COMPLEMENT = str.maketrans("ACGTacgtNn", "TGCAtgcaNn")


def translate(dna):
    dna = dna.upper()
    return "".join(_CODONS.get(dna[i:i + 3], "X") for i in range(0, len(dna) - 2, 3))


def translate_transcripts(genome, transcripts, keep):
    """Translate the CDS of each transcript on the kept sequences, holding one sequence in memory at a time."""
    by_seq = defaultdict(list)
    for tid, t in transcripts.items():
        if t["seqid"] in keep and not t.get("conflict"):
            by_seq[t["seqid"]].append(tid)
    out = {}
    with open_text(genome) as handle:
        name, parts = None, []

        def flush():
            if name in by_seq:
                seq = "".join(parts)
                for tid in by_seq[name]:
                    t = transcripts[tid]
                    cds = sorted(t["cds"], reverse=t["strand"] == "-")
                    pieces = [seq[s - 1:e] for s, e, _ in cds]
                    if t["strand"] == "-":
                        pieces = [p.translate(_COMPLEMENT)[::-1] for p in pieces]
                    dna = "".join(pieces)[cds[0][2]:]
                    out[tid] = translate(dna)

        for line in handle:
            if line.startswith(">"):
                flush()
                name, parts = line[1:].split(None, 1)[0], []
            elif name in by_seq:
                parts.append(line.strip())
        flush()
    return out


def _wrap(seq, width=80):
    return "\n".join(seq[i:i + width] for i in range(0, len(seq), width)) + "\n"


def write_annotation(accession, transcripts, sequences, gff_out, pep_out):
    """NCBI-style GFF3 and protein FASTA with one protein_id per transcript."""
    stops, used = 0, set()
    with open(gff_out, "w") as gff, open(pep_out, "w") as pep:
        gff.write(f"##gff-version 3\n#!converted-by chrombase external_genomes for {accession}\n")
        for tid in sorted(transcripts, key=lambda k: (transcripts[k]["seqid"], min(c[0] for c in transcripts[k]["cds"]))):
            if tid not in sequences:
                continue
            t = transcripts[tid]
            pid = f"{accession}-{re.sub(r'[^A-Za-z0-9_.-]', '_', tid)}"
            if pid in used:
                continue
            used.add(pid)
            protein = sequences[tid].rstrip("*")
            if "*" in protein:
                stops += 1
                protein = protein.replace("*", "X")
            start = min(c[0] for c in t["cds"])
            end = max(c[1] for c in t["cds"])
            gene = re.sub(r"[^A-Za-z0-9_.-]", "_", t["gene"])
            gff.write(f"{t['seqid']}\texternal\tgene\t{start}\t{end}\t.\t{t['strand']}\t.\tID=gene-{accession}-{gene}\n")
            gff.write(f"{t['seqid']}\texternal\tmRNA\t{start}\t{end}\t.\t{t['strand']}\t.\t"
                      f"ID=rna-{pid};Parent=gene-{accession}-{gene};source_transcript={tid}\n")
            for s, e, phase in sorted(t["cds"]):
                gff.write(f"{t['seqid']}\texternal\tCDS\t{s}\t{e}\t.\t{t['strand']}\t{phase}\t"
                          f"ID=cds-{pid};Parent=rna-{pid};protein_id={pid}\n")
            pep.write(f">{pid} source_transcript={tid} gene={t['gene']}\n" + _wrap(protein))
    return len(used), stops


# ----------------------------------------------------------------------------- main entry

def _annotate(accession, genome, gff, protein, kept, out, warnings):
    """Write <accession>.gff and .pep for the transcripts on the kept chromosomes; returns report fields."""
    keep = {r["genbank_accession"] for r in kept}
    transcripts = read_annotation(gff)
    on_chromosomes = {k: v for k, v in transcripts.items() if v["seqid"] in keep}
    sequences, how = {}, ""
    if protein:
        proteins, protein_aliases = read_proteins(protein)
        matched = match_proteins(on_chromosomes, proteins, protein_aliases)
        share = len(matched) / max(1, len(on_chromosomes))
        if share >= 0.9:
            sequences = {tid: proteins[pid] for tid, pid in matched.items()}
            how = f"protein FASTA, {len(matched)} of {len(on_chromosomes)} transcripts matched by name"
        else:
            warnings.append(f"only {share:.0%} of transcripts matched a protein in the FASTA; "
                            "proteins were translated from the CDS instead")
    if not sequences:
        sequences = translate_transcripts(genome, on_chromosomes, keep)
        how = how or f"translated from the CDS of {len(sequences)} transcripts"
    n, stops = write_annotation(accession, on_chromosomes, sequences,
                                out / f"{accession}.gff", out / f"{accession}.pep")
    if not n:
        raise ConversionError("the annotation has no CDS on the chromosome-scale sequences")
    if stops:
        warnings.append(f"{stops} proteins have internal stop codons (written as X)")
    return dict(annotation_transcripts=len(transcripts), proteins_on_chromosomes=n, proteins_from=how,
                internal_stops=stops)


def convert(catalog_id, genome, out_dir, gff=None, protein=None, source="", chromosome_count=None,
            organism="", threads=2):
    accession = file_accession(catalog_id)
    out = Path(out_dir)
    out.mkdir(parents=True, exist_ok=True)
    records = index_fasta(genome)
    calls, method, warnings = call_chromosomes(records, source, chromosome_count)
    table = scaffold_table(accession, records, calls)
    kept = [row for row in table if not exclusion(row)]
    if not kept:
        raise ConversionError("no nuclear chromosome-scale sequences after the call")
    _write_tsv(table, out / f"{accession}.scaffold_df.all.tsv")
    _write_tsv(kept, out / f"{accession}.scaffold_df.chr.tsv")

    import pandas as pd
    chr_df = pd.DataFrame(kept)
    aliases, lengths = GenDB._scaffold_lookup(chr_df)
    fasta_out = out / f"{accession}.chr.fasta.gz"
    staged = out / f".{accession}.chr.fasta.gz.partial"
    digest = __import__("hashlib").md5()
    with open_text(genome) as source_handle, GenDB._gzip_writer(staged, threads) as sink:
        def write(text):
            data = text.encode("utf-8")
            digest.update(data)
            sink.write(data)
        GenDB._write_selected_scaffolds(source_handle, write, aliases, lengths, accession)
    GenDB._verify_filtered_gzip(staged, digest.digest())
    staged.replace(fasta_out)

    report = {"accession": accession, "catalog_id": catalog_id, "organism": organism,
              "sequences": len(records), "chromosomes": len(kept),
              "chromosome_bp": int(sum(r["length"] for r in kept)),
              "total_bp": int(sum(r[2] for r in records)), "chromosome_call": method,
              "chromosome_count_stated": chromosome_count, "warnings": warnings}
    if gff:
        try:
            report.update(_annotate(accession, genome, gff, protein, kept, out, warnings))
        except (ConversionError, EOFError, gzip.BadGzipFile, zlib.error) as error:   # the genome is still usable
            if not isinstance(error, ConversionError):                              # without its annotation
                error = ConversionError(f"the annotation file cannot be read to its end ({error})")
            for suffix in (".gff", ".pep"):
                (out / f"{accession}{suffix}").unlink(missing_ok=True)
            warnings.append(f"annotation not used: {error}")
            report["annotation_dropped"] = str(error)
    (out / f"{accession}.conversion.json").write_text(json.dumps(report, indent=2) + "\n")
    return report
