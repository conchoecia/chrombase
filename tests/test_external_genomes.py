"""External genome catalog, duplicate check and conversion, on synthetic data only (no network)."""
import csv
import gzip
import json
import subprocess
import sys
from pathlib import Path

import os

import pytest

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
from external_genomes import catalog, convert, dedup, dnazoo, figshare, genomeark, gigadb, gwh  # noqa: E402
from external_genomes.taxonomy import Taxonomy, annotate  # noqa: E402

# ---------------------------------------------------------------- helpers


def fasta_text(records, width=60):
    out = []
    for header, seq in records:
        out.append(f">{header}\n")
        out += [seq[i:i + width] + "\n" for i in range(0, len(seq), width)]
    return "".join(out)


def write_gz(path, text):
    with gzip.open(path, "wt") as handle:
        handle.write(text)
    return path


def tsv(path):
    with open(path, newline="") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def run_ncbigff2chrom(prefix, out_prefix):
    subprocess.run([sys.executable, str(ROOT / "scripts" / "NCBIgff2chrom.py"),
                    "-f", f"{prefix}.chr.fasta.gz", "-p", f"{prefix}.pep", "-g", f"{prefix}.gff",
                    "--union", "-o", str(out_prefix)], check=True, capture_output=True)
    chrom = [line.split("\t") for line in Path(f"{out_prefix}.chrom").read_text().splitlines()]
    return chrom, Path(f"{out_prefix}.pep").read_text()


def seq(n, seed):
    import random
    rng = random.Random(seed)
    return "".join(rng.choice("ACGT") for _ in range(n))


# A gene on Chr1 with two exons; CDS = ATG AAA | TTT GGG TAA  -> M K F G
GENE = "ATGAAA" + "CCCCCC" + "TTTGGGTAA"


def chromosome_with_gene(n, seed, at):
    s = seq(n, seed)
    return s[:at] + GENE + s[at + len(GENE):]


def reverse_complement(s):
    return s.translate(str.maketrans("ACGT", "TGCA"))[::-1]


# ---------------------------------------------------------------- catalog helpers


def test_levels_counts_and_insdc_mentions():
    assert catalog.normalise_level("Complete genome") == "Complete Genome"
    assert catalog.normalise_level("Draft genome in chromosome level") == "Chromosome"
    assert catalog.normalise_level("Scaffold") == "Scaffold"
    assert catalog.claimed_chromosome_count("98.25% of the bases are anchored to 14 chromosomes") == 14
    assert catalog.claimed_chromosome_count("24 chromosomes and 2 sex chromosomes") is None   # ambiguous
    assert catalog.claimed_chromosome_count("assigned into 19 pseudo-chromosomes") == 19
    assert catalog.claimed_chromosome_count("95.33% of the sequences anchored to 31 pseudomolecules") == 31
    assert catalog.insdc_mentions("Deposited as GCA_012345678.1 (PRJNA123456, SAMN0001); WGS JAKXYZ000000000") == \
        ["GCA_012345678.1", "PRJNA123456", "SAMN0001", "JAKXYZ000000000"]
    assert catalog.haploid_from_karyotype("2n=38") == 19
    with pytest.raises(KeyError):
        catalog.empty_row(no_such_column=1)


def test_gwh_index_and_page_parsing():
    index = ('<pre><a href="../">../</a>\r\n'
             '<a href="Danio_rerio_T2T_GWHAAAA00000000.1/">Danio_rerio_T2T_GWHAAAA00000000.1/</a>   '
             '08-Nov-2025 13:19        -\r\n'
             '<a href="GWHAAAA00000000.1.genome.fasta.gz">GWHAAAA00000000.1.genome.fasta.gz</a>   '
             '24-Nov-2025 23:57   205120824\r\n</pre>')
    assert gwh.list_index(index) == [("Danio_rerio_T2T_GWHAAAA00000000.1/", None),
                                     ("GWHAAAA00000000.1.genome.fasta.gz", 205120824)]
    page = ("<html><div>Scientific Name</div><div>Danio rerio</div><div>Bioproject</div><div>PRJCA000001</div>"
            "<div>Submitter</div><div>Someone (person@example.org)</div>"
            "<div>Assembly Level</div><div>Complete genome</div><div>Released Date</div><div>2026-04-07</div>"
            "<div>Genome size (bp)</div><div>1,373,454,788</div><div>Chromosomes sequence No.</div><div>25</div>"
            '<a href="https://doi.org/10.1000/example">paper</a></html>')
    fields = gwh.parse_page(page)
    assert fields["organism_name"] == "Danio rerio" and fields["claimed_level"] == "Complete genome"
    assert fields["total_length"] == "1,373,454,788" and fields["chromosome_count"] == "25"
    assert fields["dois"] == ["10.1000/example"]
    assert "person@example.org" not in json.dumps(fields)          # contacts are never read
    assert gwh._assembly_name("Danio_rerio_T2T_GWHAAAA00000000.1/", "Danio rerio", "GWHAAAA00000000.1") == "T2T"


def test_dnazoo_layout_lengths():
    layout = ">ctg1 1 100\n>ctg2 2 50\n>ctg3 3 7\n1 -2\n3\n"
    assert dnazoo.layout_lengths(layout) == [650, 7]


def test_figshare_item_to_row():
    item = {"id": 123, "version": 2, "title": "<b>Chromosome-level genome of the cricket <i>Gryllus testus</i></b>",
            "description": "<p>The assembly was anchored to 14 chromosomes. Also at NCBI as GCA_000000001.1.</p>",
            "tags": ["Gryllus testus", "Chromosome-level genome assembly"], "published_date": "2026-12-10T00:00:00Z",
            "doi": "10.6084/m9.figshare.123.v2", "license": {"name": "CC BY 4.0"},
            "resource_doi": "10.1038/s41597-026-00001-1", "resource_title": "A cricket genome",
            "files": [{"name": "Gt_protein.fa", "size": 9_000_000, "download_url": "u/p", "computed_md5": "p"},
                      {"name": "Gt_repeats.fa", "size": 30_000_000, "download_url": "u/r"},
                      {"name": "Gt_hap2.fa.gz", "size": 400_000_000, "download_url": "u/h2"},
                      {"name": "Gt_hap1.fa.gz", "size": 390_000_000, "download_url": "u/h1", "computed_md5": "g"},
                      {"name": "Gt.gtf", "size": 40_000_000, "download_url": "u/a"},
                      {"name": "Gt_repeat_anno.gff", "size": 280_000_000, "download_url": "u/ra"}]}
    row = figshare.record(item)
    assert row["catalog_id"] == "FIGSHARE:123.2" and row["organism_name"] == "Gryllus testus"
    assert row["level"] == "Chromosome" and row["chromosome_count"] == 14
    assert row["genome_url"] == "u/h1" and row["genome_md5"] == "g"       # hap1 over the larger hap2
    assert row["gff_url"] == "u/a" and row["protein_url"] == "u/p"
    assert row["insdc_mentions"] == ["GCA_000000001.1"] and row["license"] == "CC BY 4.0"
    assert row["source_doi"] == "10.6084/m9.figshare.123.v2"               # the deposit's own DOI
    assert row["doi"] == "10.1038/s41597-026-00001-1" and row["paper_title"] == "A cricket genome"
    assert figshare.record({**item, "files": item["files"][:2]}) is None   # no genome FASTA
    contigs_and_chromosomes = [{"name": "Gt.fasta", "size": 700_000_000, "download_url": "u/ctg"},
                               {"name": "Gt.chr.v1.fa.gz", "size": 180_000_000, "download_url": "u/chr"}]
    assert figshare.record({**item, "files": contigs_and_chromosomes})["genome_url"] == "u/chr"


# ---------------------------------------------------------------- taxonomy and duplicate check


@pytest.fixture
def taxdump(tmp_path):
    nodes = [(1, 1, "no rank"), (33208, 1, "kingdom"), (33090, 1, "kingdom"), (7000, 33208, "genus"),
             (7001, 7000, "species"), (7002, 7000, "species"), (7003, 7001, "subspecies"), (8000, 33090, "genus"),
             (8001, 8000, "species")]
    names = [(1, "root"), (33208, "Metazoa"), (33090, "Viridiplantae"), (7000, "Gryllus"),
             (7001, "Gryllus testus"), (7002, "Gryllus novus"), (7003, "Gryllus testus minor"), (8000, "Plantago"),
             (8001, "Plantago testus")]
    (tmp_path / "nodes.dmp").write_text("".join(f"{t}\t|\t{p}\t|\t{r}\t|\t\n" for t, p, r in nodes))
    (tmp_path / "names.dmp").write_text("".join(f"{t}\t|\t{n}\t|\t\t|\tscientific name\t|\n" for t, n in names)
                                        + "7001\t|\tGryllus olderus\t|\t\t|\tsynonym\t|\n")
    return Taxonomy(tmp_path)


def test_taxonomy(taxdump):
    assert taxdump.resolve("Gryllus testus") == (7001, "scientific name")
    assert taxdump.resolve("Gryllus olderus") == (7001, "synonym")
    assert taxdump.resolve("Gryllus testus", "1000001703") == (7001, "scientific name")   # GWH-only taxid ignored
    assert taxdump.resolve("Gryllus unknownus") == (7000, "genus only")
    rows = annotate([catalog.empty_row(organism_name="Gryllus", source_taxid="7000")], taxdump)
    assert rows[0]["taxid_method"] == "genus only (source taxid)"           # a source taxid naming a genus
    assert taxdump.species_of(7003) == 7001 and not taxdump.is_metazoan(8001)
    rows = annotate([catalog.empty_row(organism_name="Plantago testus")], taxdump)
    assert rows[0]["lineage_metazoa"] == "False"


def test_dedup_tiers(taxdump):
    listing = [
        {"Assembly Accession": "GCA_000000001.1", "Organism Taxonomic ID": "7001", "Assembly Level": "Chromosome",
         "Assembly Stats Total Sequence Length": "1000000000", "WGS project accession": "JAAAAA000000000",
         "Assembly BioSample Accession": "SAMN1", "Assembly BioSample BioProject Accession": "PRJNA1"},
        {"Assembly Accession": "GCA_000000002.1", "Organism Taxonomic ID": "7003", "Assembly Level": "Scaffold",
         "Assembly Stats Total Sequence Length": "500000000"},
    ]
    chromosome_map = {"GCA_000000001.1": [400_000_000, 300_000_000, 200_000_000]}

    def row(cid, **kw):
        kw.setdefault("level", "Chromosome")
        kw.setdefault("lineage_metazoa", "True")
        return catalog.empty_row(catalog_id=cid, source=kw.pop("source", "figshare"), **kw)
    rows = [
        row("A", ncbi_taxid=7001, insdc_mentions="GCA_000000001.1"),                  # declared
        row("B", ncbi_taxid=7001, total_length=1_000_200_000),                         # within 0.05%
        row("C", ncbi_taxid=7003, total_length=900_000_000, chromosome_count=3),      # lengths (subspecies)
        row("D", ncbi_taxid=7001, total_length=700_000_000),                           # other assembly
        row("E", ncbi_taxid=7002, total_length=700_000_000),                           # new species
        row("F", ncbi_taxid=8001, lineage_metazoa="False"),
        row("G", ncbi_taxid=7001, total_length=1_200_000_000, level="Scaffold"),
        row("H", ncbi_taxid=7003, total_length=480_000_000, source="GWH", derived_from="GCA_000000002.1"),
        row("I", ncbi_taxid=7001, total_length=700_100_000, source="GWH"),
        row("J", ncbi_taxid=7001, total_length=16_000, source="GWH", level="Complete Genome"),
        row("K", ncbi_taxid=7001, total_length=500_100_000, source="DNA Zoo", derived_from="GCA_000000002.1"),
        row("L", ncbi_taxid=7001, bioproject="PRJNA1"),                                # BioProject, same species
        row("M", ncbi_taxid=7002, bioproject="PRJNA1"),                                # BioProject, other species
        row("N", ncbi_taxid=7002, total_length=1_000_100_000, source="DNA Zoo",       # draft filed under 7001
            derived_from="GCA_000000001.1"),
        row("GWH:GWHAAAA00000000", ncbi_taxid=7002, source="GWH", source_id="GWHAAAA00000000"),   # superseded
        row("GWH:GWHAAAA00000000.1", ncbi_taxid=7002, source="GWH", source_id="GWHAAAA00000000", source_version="1"),
    ]
    lengths = {"C": [401_000_000, 299_000_000, 199_500_000, 1_000]}
    dedup.check(rows, listing, taxdump, chromosome_map, lengths)
    got = {r["catalog_id"]: r["dedup_class"] for r in rows}
    assert got == {"A": "duplicate_declared", "B": "probable_duplicate_length", "C": "duplicate_lengths",
                   "D": "same_species_chromosome", "E": "new_species", "F": "not_metazoan",
                   "G": "not_chromosome_level", "H": "same_species_chromosome", "I": "same_species_chromosome",
                   "J": "too_small", "K": "same_species_chromosome", "L": "duplicate_declared",
                   "M": "new_species", "N": "probable_duplicate_length", "GWH:GWHAAAA00000000": "older_version",
                   "GWH:GWHAAAA00000000.1": "new_species"}
    checks = {r["catalog_id"]: r["checks_possible"] for r in rows}
    assert checks["A"] == "identifiers" and checks["D"] == "total length" and checks["M"] == "identifiers"
    assert checks["C"] == "chromosome lengths,total length"
    # K re-scaffolds the contigs of a scaffold-level NCBI assembly: not a duplicate, an upgrade.
    assert rows[10]["upgrades_ncbi"].startswith("GCA_000000002.1 (Scaffold): total 500,000,000 bp")
    assert "built on GCA_000000002.1" in rows[7]["match_evidence"]
    assert rows[3]["other_source_matches"] == "I" and rows[8]["other_source_matches"] == "D"


# ---------------------------------------------------------------- conversion


def test_convert_named_chromosomes_with_gff3_and_proteins(tmp_path):
    chr1 = chromosome_with_gene(3000, 1, 100)
    chr2 = seq(2500, 2)
    chr2 = chr2[:500] + reverse_complement(GENE) + chr2[500 + len(GENE):]   # same gene on the minus strand
    genome = write_gz(tmp_path / "g.fa.gz", fasta_text(
        [("Gt_Chr1 len=3000", chr1), ("Gt_Chr2", chr2), ("chrM", seq(400, 3)), ("scaffold_77", seq(300, 4))]))
    gff = tmp_path / "a.gff3"
    gff.write_text(
        "##gff-version 3\n"
        "Gt_Chr1\tmaker\tgene\t101\t121\t.\t+\t.\tID=g1\n"
        "Gt_Chr1\tmaker\tmRNA\t101\t121\t.\t+\t.\tID=g1-RA;Parent=g1\n"
        "Gt_Chr1\tmaker\tCDS\t101\t106\t.\t+\t0\tID=g1-RA:cds;Parent=g1-RA\n"
        "Gt_Chr1\tmaker\tCDS\t113\t121\t.\t+\t0\tID=g1-RA:cds;Parent=g1-RA\n"
        "Gt_Chr2\tmaker\tgene\t501\t521\t.\t-\t.\tID=g2\n"
        "Gt_Chr2\tmaker\tmRNA\t501\t521\t.\t-\t.\tID=g2-RA;Parent=g2\n"
        "Gt_Chr2\tmaker\tCDS\t501\t509\t.\t-\t0\tParent=g2-RA\n"
        "Gt_Chr2\tmaker\tCDS\t516\t521\t.\t-\t0\tParent=g2-RA\n"
        "scaffold_77\tmaker\tCDS\t1\t9\t.\t+\t0\tParent=g3-RA\n")
    proteins = tmp_path / "p.fa"
    proteins.write_text(">g1-PA\nMKFG*\n>g2-PA\nMKFG\n>g3-PA\nMMM\n")
    report = convert.convert("FIGSHARE:123.2", genome, tmp_path / "out", gff=gff, protein=proteins,
                             source="figshare", chromosome_count=2)
    assert report["chromosomes"] == 2 and report["chromosome_call"] == "sequence names" and not report["warnings"]
    assert report["proteins_on_chromosomes"] == 2 and report["proteins_from"].startswith("protein FASTA")
    prefix = tmp_path / "out" / "FIGSHARE_123.2"
    table = tsv(f"{prefix}.scaffold_df.all.tsv")
    assert [(r["genbank_accession"], r["chr_name"], r["role"]) for r in table] == [
        ("Gt_Chr1", "1", "assembled-molecule"), ("Gt_Chr2", "2", "assembled-molecule"),
        ("chrM", "MT", "assembled-molecule"), ("scaffold_77", "Un", "unplaced-scaffold")]
    assert [r["genbank_accession"] for r in tsv(f"{prefix}.scaffold_df.chr.tsv")] == ["Gt_Chr1", "Gt_Chr2"]
    with gzip.open(f"{prefix}.chr.fasta.gz", "rt") as handle:
        text = handle.read()
    assert text.startswith(">Gt_Chr1 len=3000\n") and max(len(l) for l in text.splitlines()) == 80
    assert "".join(text.split(">Gt_Chr2")[0].splitlines()[1:]) == chr1
    chrom, pep = run_ncbigff2chrom(prefix, tmp_path / "built")
    assert sorted((c[1], c[2], c[3], c[4]) for c in chrom) == [("Gt_Chr1", "+", "101", "121"),
                                                               ("Gt_Chr2", "-", "501", "521")]
    assert pep.count(">") == 2 and "*" not in pep and "MKFG" in pep


def test_convert_gtf_without_proteins_translates_the_cds(tmp_path):
    chr1 = chromosome_with_gene(3000, 5, 100)
    chr2 = seq(2600, 6)
    chr2 = chr2[:500] + reverse_complement(GENE) + chr2[500 + len(GENE):]
    genome = tmp_path / "g.fa"
    genome.write_text(fasta_text([("HiC_scaffold_1", chr1), ("HiC_scaffold_2", chr2), ("HiC_scaffold_3", seq(90, 7))]))
    gtf = tmp_path / "a.gtf"
    gtf.write_text(
        'HiC_scaffold_1\tx\tCDS\t101\t106\t.\t+\t0\tgene_id "G1"; transcript_id "T1";\n'
        'HiC_scaffold_1\tx\tCDS\t113\t121\t.\t+\t0\tgene_id "G1"; transcript_id "T1";\n'
        'HiC_scaffold_2\tx\tCDS\t501\t509\t.\t-\t0\tgene_id "G2"; transcript_id "T2";\n'
        'HiC_scaffold_2\tx\tCDS\t516\t521\t.\t-\t0\tgene_id "G2"; transcript_id "T2";\n')
    report = convert.convert("DNAZOO:Gryllus_testus", genome, tmp_path / "out", gff=gtf, source="dnazoo",
                             chromosome_count=2)
    assert report["chromosome_call"] == "the stated number of longest sequences"
    assert report["proteins_from"].startswith("translated") and report["internal_stops"] == 0
    prefix = tmp_path / "out" / "DNAZOO_Gryllus_testus"
    chrom, pep = run_ncbigff2chrom(prefix, tmp_path / "built")
    assert len(chrom) == 2
    assert [l for l in pep.splitlines() if not l.startswith(">")] == ["MKFG", "MKFG"]


def test_convert_gwh_headers_and_size_break(tmp_path):
    genome = write_gz(tmp_path / "gwh.fa.gz", fasta_text([
        ("GWHAAAA00000001.1\tChromosome 1\tComplete=T\tCircular=F\tOriSeqID=Chr1\tLen=2000", seq(2000, 8)),
        ("GWHAAAA00000002.1\tChromosome X\tComplete=T\tCircular=F\tOriSeqID=ChrX\tLen=1500", seq(1500, 9)),
        ("GWHAAAA00000003.1\tUnplaced Scaffold\tOriSeqID=ctg9\tLen=100", seq(100, 10)),
        ("GWHAAAA00000004.1\tMitochondrion\tCircular=T\tOriSeqID=MT\tLen=160", seq(160, 11))]))
    report = convert.convert("GWH:GWHAAAA00000000.1", genome, tmp_path / "gwh", source="gwh")
    rows = tsv(tmp_path / "gwh" / "GWH_GWHAAAA00000000.1.scaffold_df.chr.tsv")
    assert report["chromosome_call"] == "GWH header" and [r["chr_name"] for r in rows] == ["1", "X"]
    with gzip.open(tmp_path / "gwh" / "GWH_GWHAAAA00000000.1.chr.fasta.gz", "rt") as handle:
        assert handle.readline().startswith(">GWHAAAA00000001.1 Chromosome 1\tComplete=T")   # as NCBI headers are kept

    plain_genome = tmp_path / "plain.fa"
    plain_genome.write_text(fasta_text([("s1", seq(5000, 12)), ("s2", seq(4000, 13)), ("s3", seq(500, 14)),
                                        ("s4", seq(400, 15))]))
    report = convert.convert("FIGSHARE:9.1", plain_genome, tmp_path / "plain")
    assert report["chromosome_call"] == "a break in sequence sizes" and report["chromosomes"] == 2
    assert any("sizes alone" in w for w in report["warnings"])


def test_convert_takes_bare_chromosome_names(tmp_path):
    genome = tmp_path / "bare.fa"
    records = [(str(i), seq(3000 - 100 * i, i)) for i in range(1, 7)] + [("Z", seq(2500, 20)), ("W", seq(900, 21)),
                                                                         ("h2tg000007l", seq(2000, 22))]
    genome.write_text(fasta_text(records))
    report = convert.convert("FIGSHARE:3.1", genome, tmp_path / "bare")
    rows = tsv(tmp_path / "bare" / "FIGSHARE_3.1.scaffold_df.chr.tsv")
    assert report["chromosome_call"] == "sequence names"
    assert [r["chr_name"] for r in rows] == ["1", "2", "3", "4", "5", "6", "Z", "W"]
    numbered = tmp_path / "numbered.fa"                          # numbered scaffolds are not chromosomes
    numbered.write_text(fasta_text([(str(i), seq(1000, i)) for i in range(1, 9)]))
    with pytest.raises(convert.ConversionError):
        convert.convert("FIGSHARE:4.1", numbered, tmp_path / "numbered")


def test_convert_takes_curated_super_names_and_a_weaker_size_break(tmp_path):
    curated = tmp_path / "vgp.fa"                                 # VGP and Sanger curation names chromosomes SUPER_N
    curated.write_text(fasta_text([("SUPER_1", seq(3000, 1)), ("SUPER_Z", seq(2500, 2)), ("SUPER_2", seq(2000, 3)),
                                   ("SUPER_2_unloc_1", seq(300, 4)), ("Scaffold_83", seq(2000, 5))]))
    report = convert.convert("GENOMEARK:bTest1.hap1", curated, tmp_path / "vgp")
    rows = tsv(tmp_path / "vgp" / "GENOMEARK_bTest1.hap1.scaffold_df.chr.tsv")
    assert report["chromosome_call"] == "sequence names" and [r["chr_name"] for r in rows] == ["1", "Z", "2"]

    graded = tmp_path / "graded.fa"                               # bird-like: no 3-fold drop, but little left below
    graded.write_text(fasta_text([(f"s{i}", seq(1000 * (10 - i), i)) for i in range(1, 8)]
                                 + [("s8", seq(1100, 8)), ("s9", seq(900, 9))]))
    report = convert.convert("DNAZOO:Testus_avis", graded, tmp_path / "graded")
    assert report["chromosome_call"] == "a 2.5-fold break in sequence sizes" and report["chromosomes"] == 7


def test_convert_refuses_what_it_cannot_call(tmp_path):
    genome = tmp_path / "even.fa"
    genome.write_text(fasta_text([(f"s{i}", seq(1000, i)) for i in range(5)]))
    with pytest.raises(convert.ConversionError):
        convert.convert("FIGSHARE:1.1", genome, tmp_path / "out")
    dup = tmp_path / "dup.fa"
    dup.write_text(fasta_text([("chr1", "ACGT"), ("chr1", "ACGT")]))
    with pytest.raises(convert.ConversionError):
        convert.convert("FIGSHARE:2.1", dup, tmp_path / "out")
    assert convert.file_accession("DNAZOO:Addax_nasomaculatus__ASM1959352v1") == "DNAZOO_Addax_nasomaculatus__ASM1959352v1"


def test_fetch_download_checks_length_and_md5(tmp_path):
    import hashlib
    from external_genomes.fetch import download
    source = tmp_path / "src.fa.gz"
    source.write_bytes(b">a\nACGT\n" * 100)
    good = hashlib.md5(source.read_bytes()).hexdigest()
    url = source.as_uri()
    from external_genomes.fetch import TransferError
    stats = download(url, tmp_path / "ok", good, source.stat().st_size)
    assert stats["md5"] == good and stats["bytes_total"] == source.stat().st_size
    assert not os.access(tmp_path / "ok", os.W_OK)                       # verified files are read-only
    with pytest.raises(TransferError):
        download(url, tmp_path / "bad_md5", "0" * 32)
    assert (tmp_path / f"bad_md5.md5-mismatch-{good}").exists()           # kept, not deleted
    with pytest.raises(TransferError):
        download(url, tmp_path / "short", "", source.stat().st_size + 1, pause=lambda a: None)
    assert (tmp_path / "short.partial").exists() and not (tmp_path / "short").exists()


def test_figshare_stops_when_blocked_and_skips_a_private_item():
    import urllib.error
    from external_genomes import figshare

    class Fake:
        def __init__(self, refuse):
            self.refuse = refuse

        def get_json(self, url, data=None, allow_missing=False):
            if url.endswith("/search"):
                return [{"id": i, "title": f"Chromosome-level genome assembly {i}"} for i in range(40)] \
                    if '"page": 1,' in data else []
            if self.refuse(int(url.rsplit("/", 1)[1])):
                raise urllib.error.HTTPError(url, 403, "Forbidden", {}, None)
            return None                                    # a 404: nothing to record

    assert figshare.catalog(Fake(lambda i: i == 5), queries=["q"]) == []
    with pytest.raises(RuntimeError, match="still blocks"):
        figshare.catalog(Fake(lambda i: True), queries=["q"], sleep=lambda s: None)
    # Blocked for items 10-39 on the first pass only: after one pause every item is read again.
    seen, pauses = [], []

    class Recovering(Fake):
        def get_json(self, url, data=None, allow_missing=False):
            if not url.endswith("/search"):
                seen.append(int(url.rsplit("/", 1)[1]))
            return super().get_json(url, data, allow_missing)

    figshare.catalog(Recovering(lambda i: i >= 10 and not pauses), queries=["q"], sleep=pauses.append)
    assert len(pauses) == 1 and seen[-30:] == list(range(10, 40))


def test_fetch_download_resumes_a_dropped_transfer(tmp_path):
    import hashlib
    import http.server
    import threading
    from external_genomes.fetch import download
    payload = bytes(range(256)) * 4000
    calls = []

    class Handler(http.server.BaseHTTPRequestHandler):
        def log_message(self, *args):
            pass

        def do_GET(self):
            start = int(self.headers["Range"].split("=")[1].rstrip("-")) if self.headers.get("Range") else 0
            calls.append(start)
            body = payload[start:]
            self.send_response(206 if start else 200)
            self.send_header("Content-Length", str(len(body)))
            self.end_headers()
            self.wfile.write(body[:len(body) // 2] if not start else body)   # first transfer stops halfway

    server = http.server.ThreadingHTTPServer(("127.0.0.1", 0), Handler)
    threading.Thread(target=server.serve_forever, daemon=True).start()
    try:
        url = f"http://127.0.0.1:{server.server_address[1]}/genome.fa.gz"
        md5 = hashlib.md5(payload).hexdigest()
        stats = download(url, tmp_path / "g.fa.gz", md5, len(payload), timeout=5, pause=lambda a: None)
        assert stats["md5"] == md5 and stats["attempts"] == 2
        assert calls[0] == 0 and calls[-1] == len(payload) // 2
    finally:
        server.shutdown()


def test_read_proteins_takes_gwh_transcript_tags(tmp_path):
    from external_genomes.convert import read_proteins
    faa = tmp_path / "p.faa"
    faa.write_text(">GWHPTEST000001.1\tmRNA=GWHTTEST000001.1\tGene=GWHGTEST000001.1\tOriID=g1.t1\t"
                   "OriTrascriptID=g1.t1\tOriGeneID=g1\nMKV\n")
    sequences, aliases = read_proteins(faa)
    assert sequences == {"GWHPTEST000001.1": "MKV"}
    assert aliases["g1.t1"] == aliases["GWHTTEST000001.1"] == "GWHPTEST000001.1"


def test_figshare_inventory_row_identifiers_and_verdicts():
    from external_genomes import figshare
    item = {"id": 77, "version": 2, "doi": "10.6084/m9.figshare.77.v2", "title": "Chromosome-level genome assembly",
            "description": "We assembled 12 chromosomes (BUSCO: doi:10.1093/bioinformatics/btv351).",
            "url_public_html": "https://springernature.figshare.com/articles/dataset/x/77",
            "references": ["https://doi.org/10.1038/s41597-025-00001-1"], "defined_type_name": "dataset",
            "files": [{"name": "Hap1.genome.fa.masked", "size": 500_000_000, "download_url": "https://ndownloader.figshare.com/files/1"},
                      {"name": "Hap1.gff3", "size": 30_000_000, "download_url": "https://ndownloader.figshare.com/files/2"}]}
    row = figshare.inventory_row(77, item)
    assert row["genome_assembly"] == "yes" and row["genome_file_urls"] == "https://ndownloader.figshare.com/files/1"
    assert row["doi_url"] == "https://doi.org/10.6084/m9.figshare.77.v2" and row["portal"] == "springernature.figshare.com"
    assert row["paper_doi"] == "10.1038/s41597-025-00001-1" and row["paper_doi_source"] == "reference link"
    assert row["other_dois"] == "10.1093/bioinformatics/btv351"
    assert figshare.inventory_row(78, None)["genome_assembly"] == "unknown"
    empty = figshare.inventory_row(79, {"id": 79, "title": "Genome paper", "files": [], "is_metadata_record": True})
    assert empty["genome_assembly"] == "no"


def test_fetch_row_keeps_files_and_logs_speed(tmp_path):
    import csv as _csv
    from external_genomes import catalog as cat
    from external_genomes.fetch import fetch_row
    src = tmp_path / "genome.fa.gz"
    src.write_bytes(b">a\nACGT\n" * 1000)
    row = cat.empty_row(catalog_id="FIGSHARE:1.1", source="figshare", genome_url=src.as_uri(),
                        genome_bytes=src.stat().st_size)
    store = tmp_path / "store"
    first = fetch_row(row, None, store, "test")
    assert first["genome"][0].endswith("figshare/FIGSHARE_1.1/genome.fa.gz")
    fetch_row(row, None, store, "test")                                   # already there: not fetched again
    log = list(_csv.DictReader(open(store / "downloads.tsv"), delimiter="\t"))
    assert len(log) == 1 and log[0]["outcome"] == "ok" and log[0]["client"] == "test" and log[0]["mb_per_s"]


def test_figshare_file_names_are_read_word_by_word():
    from external_genomes.figshare import classify_files
    genomes = ["Peponocephala_electra_genome.fa", "vampyroteuthis_infernalis_genome_unmasked_v2.0.fa.gz",
               "C500_H1-12chr_withContig.fa", "Final_assembly_with_contigs.fasta", "genome.fa.masked",
               "Protopterus_annectens.fasta.gz"]
    not_genomes = ["Kpe.gene.fasta", "CD_final_gene.fa", "Dyckia_rariflora_HAP1.longestIso.fna",
                   "Trinity_assembly.fasta.gz", "x_mitogenome.fasta", "AAGGDD_cds.fa"]
    proteins = ["Peponocephala_electra_proteins.fa", "species.pep.fa", "Ptk.Protein.faa.gz"]
    files = [{"name": n, "size": 10 ** 9} for n in genomes + not_genomes + proteins + ["hap1.TEanno.gff3", "Hap1.gff3"]]
    found, _, gffs, prots = classify_files(files)
    assert [f["name"] for f in found] == genomes
    assert [f["name"] for f in prots] == proteins and [f["name"] for f in gffs] == ["Hap1.gff3"]


def test_gwh_page_pubmed_links_and_paper_lookup():
    from external_genomes import gwh, papers
    page = ('<dt>Publication(s)</dt><dd><a href="https://ngdc.cncb.ac.cn/openlb/publication/OLB-PM-32133395">'
            'Yibo Hu, et al. Genomic evidence. SCIENCE ADVANCES. 2020</a></dd>')
    assert gwh.parse_page(page)["pmids"] == ["32133395"]

    class Fake:
        def get_json(self, url, data=None, allow_missing=False):
            if "europepmc" in url:
                return {"resultList": {"result": [{"doi": "10.1126/SCIADV.AAX5751", "title": "Genomic evidence."}]}}
            return {"message": {"title": ["From Crossref"]}}
    rows = [{"pmid": "32133395", "doi": "", "paper_title": ""}, {"pmid": "", "doi": "10.1/x", "paper_title": ""}]
    papers.fill(rows, Fake())
    assert rows[0]["doi"] == "10.1126/sciadv.aax5751" and rows[0]["paper_title"] == "Genomic evidence"
    assert rows[1]["paper_title"] == "From Crossref"


def test_gigadb_dataset_rows_pair_files_and_skip_contacts():
    base = "https://example.org/100614/"
    files = [("Tr_chr_assembly.fasta.gz", "Genome sequence", 206_000_000), ("Tr_con_assembly.fasta.gz", "Genome sequence", 187_000_000),
             ("Tr_chr_genome.gff.gz", "Annotation", 1_000_000), ("Tr_con_genome.gff.gz", "Annotation", 9_000_000),
             ("Tr_chr_repeat_annotation.gff.gz", "Annotation", 90_000_000), ("Tr_chr_pep.fa.gz", "Protein sequence", 4_000_000),
             ("Tr_con_pep.fa.gz", "Protein sequence", 7_000_000), ("Tr_chr_cds.fa.gz", "Coding sequence", 60_000_000),
             ("Tr_chr_proteins.fasta", "Protein sequence", 30_000_000)]
    data = {"dataset": {"dataset_id": 100614, "doi": "10.5524/100614", "publication_date": "July 01, 2019",
                        "title": "Supporting data for \"A Chromosomal-Level Genome Assembly for <i>Triatoma rubrofasciata</i>\"",
                        "description": "Assembled into 11 chromosomes.", "submitter_email": "person@example.org",
                        "additional_details": {"peer_reviewed_pubs": [{"doi": "10.1093/gigascience/giz089", "pmid": "31425588"}],
                                               "accessions": {"gigadb": ["BioProject:PRJNA516044", "BioSample :SRR1"]}}},
            "files": [{"file_name": n, "data_type": t, "file_size": z, "url": base + n,
                       "file_attributes": [{"MD5 checksum": "abc"}] if n.endswith("assembly.fasta.gz") else "none"}
                      for n, t, z in files],
            "samples": [{"scientific_name": "Triatoma rubrofasciata", "taxonomic_id": 162384}]}
    [row] = gigadb.records(data)
    assert row["catalog_id"] == "GIGADB:100614" and row["organism_name"] == "Triatoma rubrofasciata"
    assert row["level"] == "Chromosome" and row["chromosome_count"] == 11 and row["license"].startswith("CC0")
    assert row["genome_url"].endswith("Tr_chr_assembly.fasta.gz") and row["genome_md5"] == "abc"
    assert row["gff_url"].endswith("Tr_chr_genome.gff.gz")                 # goes with the chr genome, not repeats
    assert row["protein_url"].endswith("Tr_chr_proteins.fasta")            # GigaDB's protein type: never the genome
    assert row["bioproject"] == "PRJNA516044" and row["doi"] == "10.1093/gigascience/giz089" and row["pmid"] == "31425588"
    assert "person@example.org" not in json.dumps(row)
    # Two species: each row gets only the files its name ties to; a species without a genome file gets none.
    data["samples"] = [{"scientific_name": "Gigantopelta aegis", "taxonomic_id": 1},
                       {"scientific_name": "Chrysomallon squamiferum", "taxonomic_id": 2},
                       {"scientific_name": "Bathymodiolus sp.", "taxonomic_id": 3}]
    data["files"] = [{"file_name": n, "data_type": "Genome sequence", "file_size": 900_000_000, "url": base + n}
                     for n in ("Gigantopelta_aegis_genome.fa", "Chrysomallon_squamiferum_genome.fa")]
    rows = gigadb.records(data)
    assert [(r["catalog_id"], r["genome_url"].rsplit("/", 1)[1]) for r in rows] == [
        ("GIGADB:100614:Gigantopelta_aegis", "Gigantopelta_aegis_genome.fa"),
        ("GIGADB:100614:Chrysomallon_squamiferum", "Chrysomallon_squamiferum_genome.fa")]


GENOMEARK_PAGE = """---
name: Ichthyosaura alpestris
name_: Ichthyosaura_alpestris
taxon_id: 8320
genbank_pri: aIchAlp1:GCA_000000009.1
pri1seq: https://s3.amazonaws.com/genomeark/species/Ichthyosaura_alpestris/aIchAlp1/assembly_vgp_HiC_2.0/aIchAlp1.pri.asm.20240101.fasta.gz
pri1version: assembly_vgp_HiC_2.0
pri1length: '25000000000'
pri1date: 2024-01-01
hpa3seq: https://s3.amazonaws.com/genomeark/species/Ichthyosaura_alpestris/aIchAlp3/assembly_curated/aIchAlp3.hap1.cur.20261128.fasta.gz
hpa3version: assembly_curated
hpa3length: '25611388779'
hpa3date: 2026-11-28
hpb3seq: https://s3.amazonaws.com/genomeark/species/Ichthyosaura_alpestris/aIchAlp3/assembly_curated/aIchAlp3.hap2.cur.20261128.fasta.gz
hpb3version: assembly_curated
hpb3length: '25652434952'
hpb3date: 2026-11-28
hpa2seq: https://s3.amazonaws.com/genomeark/species/Ichthyosaura_alpestris/aIchAlp3/assembly_vgp_HiC_2.0/aIchAlp3.hap1.asm.20260101.fasta.gz
hpa2version: assembly_vgp_HiC_2.0
hpa2date: 2026-01-01
---
"""


def test_genomeark_page_rows_and_tolid_match(taxdump):
    rows = genomeark.records(genomeark.front_matter(GENOMEARK_PAGE))
    by = {r["source_id"]: r for r in rows}
    assert set(by) == {"aIchAlp1", "aIchAlp3"}
    curated = by["aIchAlp3"]
    assert curated["catalog_id"] == "GENOMEARK:aIchAlp3.hap1.cur.20261128" and curated["level"] == "Chromosome"
    assert int(curated["total_length"]) == 25611388779 and "aIchAlp3.hap2.cur.20261128" in curated["notes"]
    assert curated["genome_url"].startswith("https://genomeark.s3.amazonaws.com/species/")
    assert "reserves genome-wide analyses" in curated["notes"]             # no GenBank accession yet
    assert by["aIchAlp1"]["level"] == "" and by["aIchAlp1"]["insdc_mentions"] == ["GCA_000000009.1"]
    # The ToLID in an NCBI assembly name marks the same individual as a duplicate.
    listing = [{"Assembly Accession": "GCA_000000010.1", "Organism Taxonomic ID": "7001", "Assembly Level": "Chromosome",
                "Assembly Name": "aIchAlp3.hap1.1", "Assembly Stats Total Sequence Length": "25600000000"}]
    row = catalog.empty_row(catalog_id="GENOMEARK:x", source="GenomeArk", assembly_name="aIchAlp3.hap1.cur.20261128",
                            ncbi_taxid=7001, level="Chromosome", lineage_metazoa="True", total_length=25_000_000_000)
    dedup.check([row], listing, taxdump)
    assert row["dedup_class"] == "duplicate_declared" and row["matched_ncbi"] == "GCA_000000010.1"
    assert [dedup.tolid(x) for x in ("fAbrBra2.1", "bAcaCab1.hap1.1", "ASM123v1", "Aten_1.0")] == ["fAbrBra2", "bAcaCab1", "", ""]


def test_dedup_matches_wgs_masters_and_flags_unlisted_insdc_deposits(taxdump):
    listing = [{"Assembly Accession": "GCA_000000011.1", "Organism Taxonomic ID": "7001", "Assembly Level": "Chromosome",
                "WGS project accession": "JBYQQL01", "Assembly Stats Total Sequence Length": "700000000"}]
    base = dict(source="figshare", level="Chromosome", lineage_metazoa="True", total_length=500_000_000)
    named_master = catalog.empty_row(catalog_id="FIGSHARE:1.1", ncbi_taxid=7001, insdc_mentions=["JBYQQL000000000"], **base)
    held = catalog.empty_row(catalog_id="FIGSHARE:2.1", ncbi_taxid=7002,                 # NCBI lacks the species
                             insdc_mentions=["PRJNA1435544", "JBWDIK000000000", "SAMN47834112"], **base)
    dedup.check([named_master, held], listing, taxdump)
    assert named_master["dedup_class"] == "duplicate_declared"            # a master accession names the WGS project
    assert held["dedup_class"] == "new_species"
    assert held["selection"].startswith("candidate, but check first: names JBWDIK000000000,")
    assert "SAMN" not in held["selection"] and "PRJNA" not in held["selection"]


def test_unpack_takes_genome_annotation_and_proteins_from_archives(tmp_path):
    import tarfile
    import zipfile
    from external_genomes import prepare
    genome = fasta_text([("chr1", "ACGT" * 6_000_000)]).encode()          # 24 Mb: big enough to be a genome
    gff = b"##gff-version 3\n"
    proteins = fasta_text([("g1.t1", "MKV")]).encode()
    zipped = tmp_path / "files.zip"
    with zipfile.ZipFile(zipped, "w") as z:
        z.writestr("data/Sp_genome.fa", genome)
        z.writestr("data/Sp_genes.gff3", gff)
        z.writestr("data/Sp_proteins.fa", proteins)
        z.writestr("__MACOSX/data/._Sp_genome.fa", b"x")
    got = prepare.unpack(zipped, tmp_path / "unzipped")
    assert {k: v.name for k, v in got.items()} == {"genome": "Sp_genome.fa", "gff": "Sp_genes.gff3",
                                                    "protein": "Sp_proteins.fa"}
    assert got["genome"].read_bytes() == genome and zipped.exists()         # the archive stays in the store
    tarred = tmp_path / "Kin_Hic.fa.tar.gz"
    with tarfile.open(tarred, "w:gz") as t:
        member = tmp_path / "Kin_Hic.fa"
        member.write_bytes(genome)
        t.add(member, arcname="Kin_Hic.fa")
    assert prepare.unpack(tarred, tmp_path / "untarred")["genome"].read_bytes() == genome
    plain_fasta = tmp_path / "genome.fa"
    plain_fasta.write_bytes(genome)
    assert prepare.unpack(plain_fasta, tmp_path / "none") == {}
    unnamed = tmp_path / "genome_57115679"                      # figshare download name: a tar with no extension
    with tarfile.open(unnamed, "w:gz") as t:
        for name, data in [("a/SpA.fa", genome), ("a/SpA.gff3", gff), ("a/SpA.pep", proteins),
                           ("b/SpB.fa", genome[:-1000] + b"\n"), ("b/SpB.gff3", gff + b"#" * 99)]:
            member = tmp_path / Path(name).name
            member.write_bytes(data)
            t.add(member, arcname=name)
    got = prepare.unpack(unnamed, tmp_path / "unnamed")
    assert {k: v.name for k, v in got.items()} == {"genome": "SpA.fa", "gff": "SpA.gff3", "protein": "SpA.pep"}


def test_gigadb_takes_the_species_from_the_title_when_no_sample_is_listed():
    files = [{"name": "Sinocyclocheilus_anshuiensis_chr.fa"}]
    title = "Genome assembly of the tetraploid fish Sinocyclocheilus anshuiensis"
    assert gigadb._title_species(title, files) == "Sinocyclocheilus anshuiensis"
    assert gigadb._title_species("Supporting data for BVSim: A Benchmarking Variation Simulator",
                                 [{"name": "hg19_chr21.fasta"}]) == ""


def test_genomeark_keeps_one_row_when_a_renamed_species_has_two_pages():
    base = dict(catalog_id="GENOMEARK:bAmmMai1.pri.cur.20231209", notes="")
    old = catalog.empty_row(organism_name="Ammodramus maritimus",
                            genome_url="https://x/species/Ammospiza_maritima/bAmmMai1/a.fasta.gz", **base)
    new = catalog.empty_row(organism_name="Ammospiza maritima",
                            genome_url="https://x/species/Ammospiza_maritima/bAmmMai1/a.fasta.gz", **base)
    kept = genomeark.one_per_assembly([old, new])
    assert len(kept) == 1 and kept[0]["organism_name"] == "Ammospiza maritima"
    assert "Ammodramus maritimus" in kept[0]["notes"]


def test_near_chromosome_scale_is_not_a_chromosome_claim():
    from external_genomes.catalog import CHROMOSOME_CLAIM
    assert CHROMOSOME_CLAIM.search("A chromosome-scale genome assembly of the caddisfly")
    for title in ("A Near-Chromosome Scale Genome Assembly of the Gemsbok", "Near chromosome-level assembly",
                  "Near-chromosomal de novo assembly", "a nearly chromosome-level genome"):
        assert not CHROMOSOME_CLAIM.search(title), title


def test_convert_keeps_the_genome_when_the_annotation_file_is_cut_short(tmp_path):
    genome = tmp_path / "g.fa"
    genome.write_text(fasta_text([("chr1", seq(3000, 1)), ("chr2", seq(2000, 2)), ("ctg9", seq(100, 3))]))
    whole = gzip.compress(("chr1\tx\tgene\t1\t300\t.\t+\t.\tID=g1\n" * 2000).encode())
    gff = tmp_path / "cut.gff3.gz"
    gff.write_bytes(whole[: len(whole) // 2])
    report = convert.convert("DNAZOO:Testus_cut", genome, tmp_path / "out", gff=gff)
    assert report["chromosomes"] == 2 and "cannot be read to its end" in report["annotation_dropped"]
    assert not (tmp_path / "out" / "DNAZOO_Testus_cut.gff").exists()
