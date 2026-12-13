# chrombase
Tools to build a database of chromosome-scale genomes.
This is developed for and intended to be used on Linux systems.

See [Database size](#database-size) for measured Chrombase storage and NCBI download estimates.

## Prerequisites

Developed and tested on Ubuntu and variants of Red Hat Linux.
Your working environment should have the following tools installed:
- `git`
- `make`
- Snakemake 9.14.0 or later for the chromosome build workflows
- `python3`
- `ete4`

Before using this software, build a local NCBI Taxonomy database with
`ete4` using [this guide](https://etetoolkit.github.io/ete/tutorial/tutorial_taxonomy.html#setting-up-local-copies-of-the-ncbi-and-gtdb-taxonomy-databases).

## Installation

Install in a checkout controlled by the account that runs the workflow. On a shared system, restrict write access to the checkout, installed dependencies and their parent directories to that account.

```bash
git clone https://github.com/conchoecia/chrombase.git
cd chrombase
make
```

The installer verifies HTTPS certificates. If your institution uses a private certificate authority, supply its trusted PEM bundle with `SSL_CERT_FILE=/path/to/ca-bundle.pem make`.

Chrombase pins the NCBI CLI release and the FASTA parser commit in `data/install-lock.json`. It checks the SHA-256 of the complete download before installing either NCBI executable or replacing the parser. Genbargo is checked out at the exact commit in `data/genbargo-revision.txt`. The GFF converter ships in this repository. To update a dependency, review the upstream changes and submit its new revision and hashes in a PR. For an NCBI release, compare each platform's SHA-256 with the digest on the upstream GitHub release. For the parser, hash the file from the reviewed full commit.

After installation, Chrombase provides Python utilities and Snakemake
workflows for assembling a curated collection of chromosome-scale genome
FASTA files from the NCBI datasets service. The container includes the
dependencies needed to run the download and processing pipelines.

## Repository layout

- `src/GenDB.py` – helper functions for downloading assemblies and
  preparing FASTA files.
- `chrombase_build_db_annotated_chr.snakefile` – workflow for annotated
  chromosome-scale genomes.
- `chrombase_build_db_unannotated_chr.snakefile` – workflow for
  unannotated chromosome-scale genomes.
- `chrombase_scrape_genomes_NCBI.snakefile` – utility rules for fetching
  data from NCBI.

## Running a workflow

Each Snakemake file can be run directly. For example, to build a
database of annotated or unannotated chromosome-scale genomes:

```bash
# annotated assemblies
snakemake -s chrombase_build_db_annotated_chr.snakefile --cores <n>

# unannotated assemblies
snakemake -s chrombase_build_db_unannotated_chr.snakefile --cores <n>
```

The workflows rely on the NCBI `datasets` and `dataformat` command-line
tools, which must be installed and discoverable in your `PATH`.

## Running a build on SLURM

`scripts/run_build_slurm.sh` is a controller job for the two build workflows.
[Bringing Chrombase up on a new cluster](docs/cluster-notes/README.md) lists what to check first.
Submit it from the database directory, the one with `config.yaml`:

```bash
export CHROMBASE=/path/to/chrombase
export NCBI_API_KEY=...   # optional, raises the NCBI request limit
sbatch $CHROMBASE/scripts/run_build_slurm.sh annotated     # or: unannotated
```

The wrapper uses these Snakemake flags for incremental database builds.

- `--rerun-triggers mtime`: editing a snakefile does not rebuild genomes that
  are already finished.
- `--drop-metadata` keeps per-output tracking files out of `.snakemake/metadata`.
- `--forcerun build_selection_record` refreshes the route receipt and its dependent aggregate manifests, including when switching back to an older selection.

A finished genome directory holds only these files:

- annotated: `.chr.fasta.gz`, `.chrFilt.pep.gz`, `.chrFilt.chrom.gz`,
  `.chrFilt.report.txt`, `.scaffold_df.all.tsv`, `.scaffold_df.chr.tsv`,
  `.yaml.part`
- unannotated: `.chr.fasta.gz`, `_annotated_with_<LG>.pep.gz`,
  `_annotated_with_<LG>.chrom.gz`, the two `.scaffold_df` tables and
  `_annotated_with_<LG>.yaml.part`, plus the filtered PAF and companion family-placement table in `mapped_reads/<acc>/`

### Download verification and temporary disk use

For each assembly, Chrombase downloads the sequence report and genomic FASTA
in one NCBI ZIP in `$TMPDIR`. It verifies the report’s MD5 before selecting
chromosomes. It compares the MD5 of the complete uncompressed member,
including excluded scaffolds, with the entry for that exact path in the
package’s `md5sum.txt`. Each selected chromosome must appear once and match
its reported length. Chrombase also hashes the filtered FASTA as it writes
the gzip, then decompresses the staged file and checks those bytes against
the second digest. The annotated workflow checks the protein and GFF members
against their own manifest entries.

A failed download or validation leaves the previous FASTA and both scaffold
tables in place. A successful download stages its outputs on the database
filesystem. The controller publishes each file by atomic rename and rolls
back earlier renames if a later one raises an error. Readers can briefly see
files from two generations during the group of renames. A hard kill in that
interval can require a rerun with `--rerun-incomplete`.

For a fresh build, budget for one NCBI ZIP in scratch and one filtered gzip
on the database filesystem per concurrent genome download. The uncompressed
genomic FASTA is streamed. During a forced refresh the old genome remains
on disk and Snakemake can also temporarily back it up under `.snakemake`.
Protein and GFF staging uses their uncompressed sizes. Raw miniprot
alignments are removed after filtering.

## Database size

### Measured Chrombase database

On 6 December 2026, the annotated and unannotated build directories used
**2.46 TB on disk**. The September 2025 study manifests referenced
**5,821 chromosome FASTAs** totaling **2.005 TB** compressed. [Schultz et al. (2026)](https://doi.org/10.1126/sciadv.adz5561)

| File set | Files | Size |
|---|---:|---:|
| Both build directories (allocated space) | 46,466 | 2.464 TB |
| All compressed chromosome FASTAs | 6,771 | 2.441 TB |
| ↳ Referenced by the study manifests | 5,821 | 2.005 TB |
| ↳ Outside those manifests | 950 | 436.15 GB |
| Compressed proteins and `.chrom` files | 13,494 | 14.72 GB |

The 6,771 chromosome FASTA files represent 6,739 distinct versioned assembly accessions across the two build directories. The two indented rows divide the FASTA collection. The directory total also includes metadata and other files.

### Estimated NCBI download size

On 6 December 2026, NCBI listed **11,450 chromosome-scale animal assemblies** under the catalog counting rule below. Of these, 11,260 were labeled *Chromosome* and 190 were labeled *Complete Genome*. The current versions of 4,866 have release dates after the study snapshot of 6 September 2025. These catalog counts precede the Chrombase checks for nuclear molecules, embargoes and unannotated human assemblies.
One whole genomic FASTA per assembly would occupy an estimated **4.72 TB gzipped**
or **15.83 TB uncompressed**. Chromosome-scale includes the NCBI *Chromosome*
and *Complete Genome* levels. The download includes unplaced scaffolds where present.

| Collection | Chromosome-scale count | Chromosome-scale gzip | Chromosome-scale uncompressed | All-level count | All-level gzip | All-level uncompressed |
|---|---:|---:|---:|---:|---:|---:|
| Animals | 11,450 | 4.72 TB | 15.83 TB | 32,344 | 11.64 TB | 39.00 TB |
| Plants | 5,496 | 2.32 TB | 7.82 TB | 10,508 | 3.84 TB | 13.03 TB |
| Fungi | 2,527 | 23.50 GB | 76.60 GB | 27,037 | 299.5 GB | 977.5 GB |
| Other eukaryotes | 465 | 12.97 GB | 43.96 GB | 3,139 | 80.16 GB | 267.3 GB |
| **All eukaryotes** | **19,938** | **7.08 TB** | **23.77 TB** | **73,028** | **15.86 TB** | **53.27 TB** |
| Bacteria | 108,910 | 133.6 GB | 465.0 GB | 3,701,478 | 4.07 TB | 13.99 TB |
| Archaea | 1,166 | 0.90 GB | 3.14 GB | 66,521 | 29.21 GB | 100.9 GB |
| **All prokaryotes** | **110,076** | **134.5 GB** | **468.1 GB** | **3,767,999** | **4.10 TB** | **14.09 TB** |
| Viruses | 267,957 | 2.27 GB | 7.30 GB | 281,832 | 3.17 GB | 10.34 GB |
| **Combined total** | **397,971** | **7.22 TB** | **24.25 TB** | **4,122,859** | **19.96 TB** | **67.38 TB** |

Plants comprise Viridiplantae, including green algae and land plants. The combined
total sums eukaryotes, prokaryotes and viral assemblies. The viral row covers entries
in the assembly catalog. Sizes use decimal GB and TB and exclude annotations, indexes,
temporary files and backups.

Counts include the latest downloadable GenBank assemblies plus RefSeq assemblies
without a downloadable GenBank counterpart. To estimate storage, we sampled 64 assemblies
with replacement for each of seven taxonomic groups, separately for chromosome/complete
and scaffold/contig assemblies,
with selection probability proportional to reported assembly length. We measured gzip and
uncompressed FASTA sizes from file metadata for 824 distinct assemblies (896 draws) and
applied the mean bytes per base within each group and level to its catalog base count.
Uncompressed sizes include headers and line breaks. [NCBI assembly catalogs](https://ftp.ncbi.nlm.nih.gov/genomes/ASSEMBLY_REPORTS/) · [NCBI genomic FASTA definitions](https://www.ncbi.nlm.nih.gov/datasets/docs/v2/data-processing/policies-annotation/genomeftp/)

## Review an assembly refresh

A build in a populated directory checks the requested versioned accessions against its published ODP manifest before starting jobs. If membership would change, the controller stops and reports how many accessions would enter and leave. A first build or a rerun with the same membership can proceed directly.

Generate the review on the login node. Supply the selection that produced your current database and the candidate from the new scrape.

```bash
python scripts/review_refresh.py plan --current "$CURRENT_SNAPSHOT" \
    --candidate "$NEW_SNAPSHOT" --out review-january
```

Open `review-january/changes.tsv`. Each row names the organism, old and proposed accession and route, and reported whole-assembly spans in bases where available. Updates, rollbacks, changes of annotation route and unambiguous switches between paired NCBI records appear as single decisions. Additions and departures with no established counterpart appear separately. Distinct individuals or haplotypes can have the same species name.

Every row starts with `apply=no`. Set it to `yes` for the changes you want. For a version change or a switch between distinct paired accessions, `both` keeps the old assembly active and adds its successor. Save the table and confirm the selection.

```bash
python scripts/review_refresh.py confirm review-january --selected --out approved-january
```

Use `--all` in place of `--selected` to approve the entire preview, honoring rows marked `both`. Set `selection_snapshot` in each build config to the absolute path of `approved-january/selection.json`, replacing the old selector. Run the usual build commands for the affected routes. A switch between routes takes effect across the database once both builds finish. The confirmation stores the exact decisions and file hashes. A change to either input between preview and confirmation requires a fresh plan. A plan approved against a different installed membership cannot replace the current one.

For older builds, use `--current-tsvs ANNOTATED.tsv UNANNOTATED.tsv` or `--candidate-tsvs ANNOTATED.tsv UNANNOTATED.tsv` for either side. Where temporary unannotated exclusions were applied, pass their corresponding `--current-ignore` or `--candidate-ignore` file. Use the last confirmed snapshot as the current input for the next refresh after a partial approval. Assemblies kept at the same version and route retain their current metadata row. Approved replacements and additions use the candidate row.

This review covers membership by assembly version and annotation route. Existing files for retired versions stay on disk for pinned analyses. Use the normal Snakemake dry run (`-n`) to inspect individual jobs, such as repairing missing products at the same accession.

## Keep named database releases

Publish the working database before applying a refresh when an analysis needs to retain its exact inputs. A named release captures the ODP manifest for each configured route or marker set, its versioned genome FASTAs, protein files and chromosome coordinate tables. The manifest inside the release points to those frozen files. When a build supplied a selection receipt, the release also preserves that receipt, its route TSV and any recorded selection snapshot and refresh decisions. Older ODP manifests can be published without a receipt.

For example, put this in `releases.yaml` in the directory from which you run Snakemake. Use the filesystem on which the archive should live for `release_store`. Keep the store and its releases together at that path, because downstream ODP manifests contain absolute paths.

```yaml
release_store: /path/to/chrombase-archive
release_name: paper-2025-09-06
manifests:
  annotated: /path/to/GenDB_annotated_chr/NCBI_odp_db.annotated.chr.yaml
  BCnSSimakov2022: /path/to/GenDB_unannotated_chr/NCBI_odp_db.unannotated.BCnSSimakov2022.yaml
```

```bash
smk="$CHROMBASE/chrombase_releases.snakefile"
snakemake -s "$smk" plan_release    --cores 1 --configfile releases.yaml
snakemake -s "$smk" publish_release --cores 1 --configfile releases.yaml
snakemake -s "$smk" verify_release  --cores 1 --configfile releases.yaml
snakemake -s "$smk" list_releases   --cores 1 --configfile releases.yaml
```

Point a downstream analysis at `/path/to/chrombase-archive/releases/paper-2025-09-06/manifests/annotated.yaml` or the corresponding marker-set YAML. A completed release has a `release.json` recording the files and their SHA-256 checksums. A second release uses a new `release_name`. Publishing the same name and inputs is repeatable. Changing the contents under an existing name fails, including with `--forceall`. Reading and verifying an old release requires only the archive.

`plan_release` reports the logical input size and the bytes whose contents need checking. The store keeps one read-only object per distinct SHA-256 and hard-links those objects to the original filenames inside each release. Working files stay independent. On filesystems supporting copy-on-write cloning, the first release can initially share physical data blocks with the working copy. On other filesystems, budget up to one additional copy of each distinct input for the first release. Subsequent releases share identical archived data even when filenames change. `verify_release` rereads the archived data to check integrity.

The publisher stages the release on the archive filesystem and makes it visible after validating its inputs. Recently modified sources and sources on another filesystem are rehashed before publication. If a job is killed, the next publication recovers its staging space and preserves completed releases. Concurrent Chrombase build and publication jobs in the same source directory are excluded using filesystem locks. Run against completed builds when importing a database produced by an older Chrombase version. Annotations or references held outside the three ODP file fields remain external analysis inputs.

### Give agents read access to a release archive

Choose one dedicated, unprivileged writer account. It owns the archive, the production build inputs, and the checkout and environment used by publication jobs. Give agent accounts read and traverse access to these inputs and their own writable preview directories. The archive owner UID controls publication, pin changes and retirement. A pin's owner field identifies the person retaining a release.

On a POSIX filesystem, an administrator can provision a **new, empty** archive with `install -d -m 2750 -o "$WRITER" -g "$READERS_GROUP" "$STORE"`. The set-group-ID bit preserves the reader group on new subdirectories. Use `umask 0027` for the writer. Place the archive under directories controlled by the writer or system administrators. The writer refuses a group- or other-writable archive root. Older archives may also have writable files or subdirectories. Inspect those permissions and any filesystem ACLs before enabling a writer.

After pinning a release, run the following under **each actual account**, using its normal mount and credentials. Set `STORE` to the canonical archive path, `PINNED` to the release name and `WRITER_UID` to the designated writer's numeric UID. The check walks the archive metadata, tests ownership and write permissions, and opens each file in the selected release. It takes a shared archive lock. Schedule it between publication jobs. Use `verify_release` separately for full checksums.

```bash
# As the reader, with a new output path under its own working directory
python "$CHROMBASE/scripts/check_archive_access.py" --role reader \
    --store "$STORE" --release "$PINNED" --writer-uid "$WRITER_UID"
python "$CHROMBASE/scripts/review_refresh.py" plan --current "$CURRENT_SNAPSHOT" \
    --candidate "$CANDIDATE_SNAPSHOT" --out "$PWD/refresh-preview"

# As the designated writer
python "$CHROMBASE/scripts/check_archive_access.py" --role writer \
    --store "$STORE" --release "$PINNED" --writer-uid "$WRITER_UID"
```

To exercise publication and deletion, run `python tests/test_archive_identities.py` in a disposable Linux environment with Python 3.10+ and PyYAML, as guest root. Make the checkout and Python installation readable and traversable by both test accounts. The test creates a temporary archive, switches to two unprivileged UIDs that share a group, and exercises the same release operations used by Snakemake.

### Keep a rolling window or delete a named release

Set `keep_last` in `releases.yaml` to choose the number of recent releases to retain. Chrombase also keeps every release pinned for a person and project, even when a different config is used for a later refresh.

```yaml
keep_last: 3
```

```bash
smk="$CHROMBASE/chrombase_releases.snakefile"
snakemake -s "$smk" plan_prune_releases --cores 1 --configfile releases.yaml
snakemake -s "$smk" prune_releases      --cores 1 --configfile releases.yaml
```

The preview lists the releases to retire and keep, and the count and logical bytes of the genome, protein and coordinate files exclusive to the retiring group. For a recurring refresh, run `snakemake -s "$smk" publish_and_prune --cores 1 --configfile releases.yaml`. It applies the rolling window only after publication succeeds. The ordinary `publish_release` target only publishes. Release age follows the recorded publication time. Releases created with an older Chrombase use the modification time of their original `release.json`. Ties favor the lexicographically larger name. Publishing identical inputs again preserves a release's age.

To remove one release independently of the window, specify its exact name. The workflow reports who still has a pin if you select a pinned release. Configurations can also list names under `protect_releases` for additional protection on runs that use that configuration.

```bash
snakemake -s "$smk" plan_delete_release --cores 1 --configfile releases.yaml --config delete_name=trial-01
snakemake -s "$smk" delete_release      --cores 1 --configfile releases.yaml --config delete_name=trial-01
```

Deleting a release removes its manifests and file paths. Every remaining release keeps its paths and contents. The archive removes a stored payload after its last release reference disappears. Filesystem compression, shared copy-on-write blocks or other hard links can reduce the space actually freed. A small retirement record reserves the old name so an analysis using its path cannot silently pick up a different dataset. Use the retention-capable workflow for all writers once pruning is enabled. Pruning reads only the archive and leaves the working database intact. If a deletion job is interrupted, rerunning it or publishing the next release finishes the recorded deletion.

### Pin a release for a paper

The archive writer can pin a published release on someone's behalf. For example, to keep the September release for Alex's scallop paper, run the following commands with a config that specifies `release_store`.

```bash
smk="$CHROMBASE/chrombase_releases.snakefile"
snakemake -s "$smk" pin_release --cores 1 --configfile releases.yaml \
    --config release_name=paper-2025-09-06 pin_owner=Alex pin_project=scallop-paper
snakemake -s "$smk" list_release_pins --cores 1 --configfile releases.yaml
```

The list shows the release, person and project for every pin in the archive. Multiple people or papers may pin the same release. Each pin keeps the original manifest and data available without making another copy. Use a version of Chrombase that supports `pin_release` for every job that prunes this archive. When a paper no longer needs a release, remove its exact pin.

```bash
snakemake -s "$smk" unpin_release --cores 1 --configfile releases.yaml \
    --config release_name=paper-2025-09-06 pin_owner=Alex pin_project=scallop-paper
```

Removing a pin leaves the release in place. Once its final pin is removed, the usual rolling window and any configured protections apply on the next prune. Pins have no expiration and are stored in `release-pins.json` in the archive, so the working build can be removed independently.

## Cleaning stale genome directories

The standalone cleanup helper compares genome directories under the checkout with one selection. A refresh never invokes it. To inspect what the helper would remove, use a dry run.

```bash
python scripts/cleanup_unused_genomes.py --dry-run --config config.yaml
```

It checks both routes by default. Use `--annotated` or `--unannotated` to inspect one. Omitting `--dry-run` deletes the listed directories. Check any pinned historical manifests and analysis inputs separately before deleting a directory.

## Genomes deposited outside INSDC

`scripts/external_genomes.py` lists chromosome-scale animal genomes from Genome Warehouse (CNCB-NGDC), DNA Zoo and figshare. It checks each against the NCBI listing the scrape uses, so an assembly already in INSDC is not added twice. It also converts their FASTA, GFF or GTF, and protein files into the files the build writes for an NCBI assembly. None of these genomes is cleared for a build yet. See [`docs/external-genomes.md`](docs/external-genomes.md).

## Recovering citations for the genomes in a database

A database built by chrombase can hold thousands of assemblies, each one the
product of someone's work. NCBI records the *submitting institution* for an
assembly but not the paper it came from, so a study using the database has no
practical way to cite the people who produced the data.

`scripts/build_citation_table.py` nominates an originating-publication candidate
for as many assemblies as the public APIs allow, and writes a reviewable table:

```bash
python scripts/build_citation_table.py \
    --genome-list genome_database/genome_list.tsv \
    --out citation_table.tsv \
    --bibtex citation_table.bib \
    --unlinked-report ncbi_missing_publication_links.tsv \
    --email you@example.org
```

It queries the NCBI Datasets and BioProject APIs and Europe PMC, scores the
candidate publications, and records how each one was found along with a
confidence level. The score measures retrieval evidence; it is not proof that a
paper produced the exact assembly build. Assemblies with no candidate keep their
submitter so they can still be credited at the group level, and
`--unlinked-report` lists candidate publication links absent from NCBI for
review.

See [`docs/citation_recovery.md`](docs/citation_recovery.md) for the resolution
routes, the scoring, and the output columns. Candidate retrieval is followed by
the exact-build validation described in
[`docs/citation_validation.md`](docs/citation_validation.md).

## Citing chrombase

If you use `chrombase` in your work, please cite the following paper:

> Schultz, D.T., Blümel, A., Destanović, D., Sarigol, F., & Simakov, O. (2026).
> Topological mixing and irreversibility in animal chromosome evolution.
> *Science Advances*, **12**(34), eadz5561.
> [https://doi.org/10.1126/sciadv.adz5561](https://doi.org/10.1126/sciadv.adz5561)

See also [`CITATION.cff`](CITATION.cff).

### Selecting a dated database build

The scrape checks NCBI sequence reports for both `Chromosome` and `Complete Genome` assemblies. It retains nuclear assembled molecules, then runs conservative Genbargo screening and excludes unannotated human assemblies. The scrape writes the accession ledger and one-per-taxon view beside the coverage, sequence-role and chromosome-membership tables. The metadata screen requests 24 hours per taxon by default. Set `nuclear_screen_minutes` in the scrape config to change the scheduler request. See [chromosome records and coordinates](docs/chromosome-inventory.md). The [September 2025 intake replay](validation/september_2025/) lists which assemblies change. The [paired marker comparison](validation/paired_routes/) measures how the annotation and projection routes differ on the same assemblies.

Run `make genbargo` on installation. After a Chrombase update changes `data/genbargo-revision.txt`, run `make update-genbargo` to advance the dependency. The workflow tracks the policy code and evidence tables. The evaluation date defaults to the scrape date. An ISO `embargo_as_of` in the scrape config explicitly overrides it. Publication-based release requires reviewed evidence for that accession under its applicable policy. To supply a maintained Genbargo manual publication TSV, set `embargo_publications` to its path in the scrape config. Snakemake tracks the file and the snapshot records its hash. To refresh publication leads between scrapes, use `genbargo pubs -t <candidate.tsv> -e <email> -o publications_cache.tsv`. Review the linked publication and exact accession before adding a release to the manual table.

Set `selection_snapshot` in the build config to the exact `for_downloading_humanfilt/selection_YYYYMMDD.json` you want to build. Use this setting in place of `directory`. Both routes verify the selected lists against the snapshot hashes. Directory-based builds still select the newest dated list in that directory and verify its snapshot when present. Each build writes a selection JSON under its output directory. For legacy lists it records the filename and hash and leaves unverifiable policy fields empty. Changing the active assembly set requires a confirmed refresh. Existing FASTAs remain available for reproducing older snapshots.

Each chromosome download job uses 2 CPUs, mostly for compression; set `download_threads` in the build config to change this. Before contacting NCBI, each job waits a random time of up to 120 seconds. Set the environment variable `CHROMBASE_MAX_SLEEP` to a smaller number of seconds when `download_slots` already limits how many downloads run at once.

Use `python scripts/diff_cohorts.py OLD.tsv NEW.tsv changes.tsv` to compare two intake ledgers. The one-per-taxon view selects a downloaded annotation first, then a RefSeq accession, then lexical accession.version. The full ledger preserves the other individuals and haplotypes.
