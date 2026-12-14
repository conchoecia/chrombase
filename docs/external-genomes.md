# Genomes deposited outside INSDC

The scrape reads NCBI's listing, which holds everything deposited in INSDC (NCBI, ENA and DDBJ). Some chromosome-scale animal genomes are published only elsewhere. `scripts/external_genomes.py` lists them, checks each against the NCBI listing so the database gets no second copy of an assembly, and converts their files into the files the build writes for an NCBI assembly.

**Nothing here is cleared for a database build.** These genomes have not been through Genbargo, and each repository has its own terms (the `license` column). The commands below produce a catalog for review and converted files for testing.

## Sources

| Source | What is read | Notes |
|---|---|---|
| Genome Warehouse (GWH), CNCB-NGDC | the animal folder index on the download server; the public assembly API for unversioned accessions; the assembly page for versioned ones and for every chromosome-level assembly | Requests are spaced and cached; the server is slow (about 4 s a page), so a full run takes hours. Trinity transcriptome folders are skipped. Submitter contact details are never read. |
| DNA Zoo | the public bucket listing and each folder's `README.json`; the Juicebox `.assembly` layout for chromosome lengths | Listed through the Wasabi endpoint; the AWS endpoint refuses object reads. `derived_from` is the INSDC draft each Hi-C assembly was built on. |
| figshare | the search API (`QUERIES` in `src/external_genomes/figshare.py`), keeping hits whose titles mention a genome, assembly or chromosome, then each item's metadata and file list | No assembly metadata: level, chromosome count and species are read from the title, description and tags, and marked as such. figshare returns at most 10,000 hits per query; the log says when a query reached that limit. figshare blocks a client for some minutes after a few hundred requests (403 for every request). Items are read one at a time (`--interval 2` is gentle). After 25 refusals in a row the run waits ten minutes and goes back to the first refused item. A rerun continues from the cache. |
| GigaDB | the public API: every dataset DOI, then each dataset's samples (NCBI taxids), files, papers and accessions | One row per species whose genome FASTA the dataset shares. In a dataset of several species, a species gets only the files its name ties to. GigaDB's own file types keep protein and CDS FASTAs out of the genome choice; the GFF and proteins are paired with the chosen genome by file name. Level comes from the title, description or file (a file named only `chr` is marked "name only"); "near-chromosome scale" is not taken as a claim. CC0. The API answers about one dataset in 4 s. |
| GenomeArk (VGP) | the species pages of the GenomeArk website (GitHub `genomeark/genomeark.github.io`, folder `_genomeark/`), which give each assembly's S3 URL, version folder, length, date and the GenBank accessions per ToLID | One row per individual: its curated release (`assembly_curated`), else its newest assembly, which gets no level. The first haplotype or primary is the genome. NCBI assembly names carry the ToLID, so the duplicate check matches them. Rows without a GenBank accession fall under the VGP data use policy: genome-wide analyses are reserved to the producers until publication. |
| Listed by hand | `data/external_genomes_listed.tsv` | BIPAA's chromosome-scale arthropod assemblies (level inferred from the sequence lengths in its genome browser; BIPAA states no licence), the Dryad *Kallima inachus* genome (CC0), and the two OIST phased coral assemblies, which have no file URL because the OIST portal was unavailable. |

Not covered yet: CNGB's CNSA has no public route to its assembly metadata in bulk; Zenodo, ScienceDB and other Dryad deposits are not searched; Bioplatforms Australia's two chromosome-scale animal assemblies need a login and are due in INSDC. Taxon portals were checked in December 2026 (InsectBase, LepBase, Echinobase, SIMRbase, reefgenomics, PlanMine, ANISEED): they mirror INSDC or offer older drafts, apart from the OIST corals listed by hand. In DNA Zoo, the six assemblies under `Preliminary/` (DNA Zoo marks them unfinished) and the older annotations under `annotations/` are skipped; two species have an annotation only there (*Mesocricetus auratus*, *Chinchilla*). Ensembl, UCSC GenArk, ENA and DDBJ are not read because they hold INSDC assemblies.

## Steps

```
S=scripts/external_genomes.py
python3 $S catalog --source gwh      --cache cache/ --out gwh.tsv
python3 $S catalog --source dnazoo   --cache cache/ --out dnazoo.tsv
python3 $S catalog --source figshare --cache cache/ --out figshare.tsv
python3 $S catalog --source gigadb    --cache cache/ --out gigadb.tsv
python3 $S catalog --source genomeark --cache cache/ --out genomeark.tsv
python3 $S catalog --source listed    --cache cache/ --out listed.tsv
python3 $S taxonomy --taxdump taxdump/ --out catalog.tsv gwh.tsv dnazoo.tsv figshare.tsv gigadb.tsv genomeark.tsv listed.tsv
python3 $S lengths  --cache cache/ --catalog catalog.tsv --out dnazoo_lengths.tsv
python3 $S dedup    --catalog catalog.tsv --taxdump taxdump/ \
    --ncbi-listing input/33208_<date>.tsv --chromosome-map output/33208_<date>_chromosome_map.tsv \
    --lengths dnazoo_lengths.tsv --out checked.tsv
python3 $S papers   --catalog checked.tsv --cache cache/ --out checked_papers.tsv
python3 $S export   --catalog checked_papers.tsv --source GWH --out gwh_database.tsv
python3 $S fetch    --catalog checked.tsv --candidates --workers 2 --cache cache/ --store store/ --client-label <machine>
python3 $S convert  --catalog checked.tsv --candidates --store store/ --out-dir converted/ --workers 3
python3 $S convert  --accession FIGSHARE:35275384.1 --genome store/figshare/FIGSHARE_35275384.1/<genome> \
    --gff store/figshare/FIGSHARE_35275384.1/<gff> --protein store/figshare/FIGSHARE_35275384.1/<protein> \
    --source figshare --chromosome-count 14 --out-dir converted/
```

`fetch` downloads into a permanent store, `STORE/<source>/<accession>/`, because some sources are slow. It checks each file's length against the server's Content-Length and the catalog. It checks the MD5 against the source's sum where there is one: figshare, DNA Zoo single-part uploads and GWH `_md5.txt`. Nothing in the store is deleted:

- A verified file is made read-only and is not downloaded again.
- A short transfer stays as `<name>.partial`, and the next run resumes it with a Range request.
- A file that fails its MD5 is kept as `<name>.md5-mismatch-<md5>`.

Every transfer is logged in `STORE/downloads.tsv`, with bytes, seconds, MB/s, attempts and resumed bytes.

Timed downloads of one real file from each source, December 2026, from three academic networks:

| Source | MB/s |
|---|---|
| figshare | 106–130 |
| DNA Zoo | 32–53 |
| NCBI FTP (for comparison) | 25–38 |
| GWH | 0.5–1.3 |

At GWH's rate, a 1 GB genome takes 15 to 30 minutes.

`papers` adds each paper's DOI and title. GWH links most papers by PubMed ID, which Europe PMC resolves to a DOI and title; any other DOI gets its title from Crossref. `export` then writes one source's checked catalog as a readable database. Each row starts with its identifiers and stable links: the GWH accession, landing page and download folder, the paper's DOI and PubMed links, and its title. Then come the files, and the duplicate check's class, `selection` and evidence.

`figshare-inventory` lists every item the figshare searches return, not only those with a genome file: its DOI and landing page, the linked paper's DOI and title, file counts by kind, and a rule-based call on whether it deposits a genome assembly (`yes`, `possible`, `no`, `unknown`) with the reason. File names are read word by word, so `Peponocephala` is not a protein file and `contigs` is not a fragment. In December 2026 each item was also read once by a language model, offline and outside this code, which named the organism and the genome file; its verdicts are stored beside the rule columns in the saved inventory. Nothing here calls a model.

`taxdump/` is NCBI's `taxdump.tar.gz` unpacked (`names.dmp`, `nodes.dmp`, `merged.dmp`). The NCBI listing and chromosome map are the scrape's own files. Every request is cached under `--cache`, so a rerun or an interrupted run repeats nothing.

## The duplicate check

`dedup` compares each catalog row with the NCBI listing at species level: subspecies and strains are compared as their species. Each row gets one class, strongest evidence first, and keeps the evidence in `match_evidence` and `matched_ncbi`. `checks_possible` names the checks the row had data for: `identifiers`, `chromosome lengths`, `total length`, or `none`. A figshare row usually has identifiers at most, so a figshare `same_species_*` or `new_species` call says only that no named identifier matched. Converting the genome gives its chromosome lengths, and rerunning `dedup` with them settles it.

| Class | Meaning |
|---|---|
| `duplicate_declared` | The record names an INSDC assembly, WGS project, BioSample or BioProject that NCBI lists for the same species. |
| `duplicate_lengths` | Its chromosome lengths match an NCBI assembly of the same species, each within 0.5%. This is used for DNA Zoo layouts and for converted genomes. |
| `probable_duplicate_length` | Same species, and total length within 0.05% of an NCBI assembly. |
| `same_species_chromosome` | NCBI has the species at chromosome level, and none of the checks that could run found this assembly there. See `checks_possible`. |
| `same_species_lower_level` | NCBI has the species, but no chromosome-level assembly of it. |
| `new_species` | NCBI lists no assembly of the species. |
| `not_metazoan`, `too_small`, `not_chromosome_level`, `no_ncbi_taxid`, `genus_only` | Set aside. `too_small` (under 10 Mb) catches complete mitochondrial genomes that GWH files as "Complete genome". |

Only a chromosome-level NCBI assembly makes a row a duplicate. When a row matches a scaffold- or contig-level NCBI assembly, by a named identifier or by total length, the match goes in `upgrades_ncbi` and the row is classed by species: it would add chromosome scale that NCBI lacks. A DNA Zoo assembly's draft (`derived_from`) goes there too when NCBI holds it below chromosome level. When NCBI files that draft under another species, `match_evidence` says so and the duplicate checks also search that species' assemblies. DNA Zoo's *Ailurus fulgens* is built on NCBI's *Ailurus styani* draft, and its *Mammuthus primigenius* on an African elephant draft.

Species are compared as NCBI's taxonomy names them, so a row is `new_species` when NCBI lists no assembly under that taxid. That can be a naming difference rather than a new animal. Read `match_evidence` before counting such a row as new.

`selection` puts NCBI first. A duplicate or an older version is replaced by the NCBI copy or the newer version. For a species NCBI already has at chromosome level, NCBI's assembly is used, and the external one is kept only as a possible second assembly. Only species that NCBI has below chromosome level, or not at all, are candidates. A row whose taxid names only a genus is set aside (`genus_only`), even when the taxid comes from the source. GWH lists some assemblies both unversioned and as `.1`; only the newest version is checked (`older_version`).

A WGS master accession such as `JBWDIK000000000` names its WGS project, so it matches the listing's `JBWDIK01`. When a candidate names an INSDC assembly or WGS project that the NCBI listing does not hold, its `selection` reads "candidate, but check first". INSDC holds some deposits until the paper appears: a Zenodo record for the pomfret *Pampus chinensis* states that its FASTA is the one submitted as `JBWDIK000000000`, which NCBI did not yet list in December 2026. A withdrawn or replaced accession looks the same.

`other_source_matches` lists rows from another external source with the same species and total length, the same assembly shared twice.

## Conversion

`convert` writes, for accession `ACC` (the `catalog_id` with `:` replaced by `_`), the files `dlChrs` and `dlPepGff` publish for an NCBI assembly:

- `ACC.scaffold_df.all.tsv` and `ACC.scaffold_df.chr.tsv`, in NCBI sequence-report columns, with the source sequence name as `genbank_accession` and one added column, `chromosome_call`;
- `ACC.chr.fasta.gz`, the kept sequences at 80 columns, written and checked by the same code as an NCBI download;
- with an annotation, `ACC.gff` and `ACC.pep`: NCBI-style gene, mRNA and CDS lines with `protein_id` on every CDS, and one protein per `protein_id`.

`scripts/NCBIgff2chrom.py` reads these unchanged.

An NCBI sequence report says which sequences are chromosomes; an external FASTA does not. The call is made in this order, and recorded for each sequence:

1. **GWH headers.** GWH writes the molecule into each header (`Chromosome 1`, `Mitochondrion`).
2. **Sequence names.** `chr1`, `Chr_X`, `LG3`, `chromosome_2`, `Superscaffold_4`, and the `SUPER_1`, `SUPER_Z` names of VGP and Sanger curation count as chromosomes, but not `random`, `unplaced`, `unloc`, `Un` or `contig` names. Failing those, bare names (`1`, `2`, … `Z`, `W`) count when there are at least five of them, unless every sequence is numbered and some are under 1 Mb (numbered scaffolds).
3. **The stated count.** When the source states a haploid number (a DNA Zoo karyotype, a figshare description), the converter takes that many of the longest sequences.
4. **A chromosome-only file.** A file of at most 100 sequences, none under 1 Mb, is taken whole. A warning says so.
5. **Sizes alone.** It takes the longest sequences above the first five-fold drop in length, or failing that a three-fold drop, if they hold at least 70% of the assembly. Failing those, a 2.5-fold drop counts if at least 95% of the assembly lies above it: bird assemblies with graded microchromosomes look like this. A warning says to check these.

Organelle sequences are found by name and are dropped by the same rule as NCBI's (`src/nuclear.py`). A warning is also given when the smallest chromosome is under twice the largest other sequence, or when the chromosomes hold under 70% of the assembly.

If the annotation names none of the kept sequences (a GFF written against other sequence names), the genome is still converted without it, and the report says why the annotation was dropped.

`convert --catalog` converts every downloaded candidate. A genome shared inside a zip or tar archive is first copied out, with the GFF and protein FASTA of the same name stem, into `unpacked/` next to the archive; chromosome and final files are preferred over contig files. A tar archive is recognised by its header, because figshare files often download without a name. Finished accessions are skipped, and each outcome is logged in `conversions.tsv` in the output folder.

Checking a downloaded file can show that a candidate is not what its source says. `data/external_genomes_conversion_notes.tsv` records these findings, one row per `catalog_id`, with the evidence:

- **`chromosome_count`**: a count found by hand, used when the catalog states none;
- **`exclude`**: why the row is left out, for example a contig assembly described as chromosome-level, or a GenomeArk page whose individual was re-identified.

`convert --catalog` skips excluded rows, and `export` writes their `selection` as "left out after checking the files". A hand-made list row whose file turns out not to be chromosome-scale is corrected in the list itself, at the level the file shows.

Proteins are matched to transcripts by name: the transcript ID, the common `-RA`/`-PA`, `.t`/`.p` and `mRNA`/`protein` swaps, or a `transcript=` tag in the protein header. If fewer than 90% match, or no protein FASTA is given, they are translated from the CDS, one chromosome in memory at a time. Protein IDs are prefixed with the accession (`ACC-<transcript>`), so they are unique across the database, as NCBI's are. Internal stop codons are written as `X` and counted.

## Not done here

- **Bringing a converted genome into a build.** The build downloads every selected accession from NCBI. An external accession needs its converted files placed in the genome folder, and a selection route that the refresh review and Genbargo can check.
- **Checking each repository's reuse terms.** Each genome's terms still need checking.
