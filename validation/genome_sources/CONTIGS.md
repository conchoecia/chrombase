# Resolve an animal assembly ID

Start with a row of [the weekly comparison list](WEEKLY.md#read-the-comparison-links).
Keep its `catalog_id`, chosen object URL, sample, haplotype and date together.
Choose one candidate accession **including its version**. Repeat for other
plausible builds, including earlier versions. A single BioProject or paper can
describe several assemblies and unrelated references.
If the file listing lacks an accession, [follow citations back to the
article](SEARCH.md#start-with-a-deposited-file-and-find-the-paper) and check which file the paper describes.

## Decide which question the evidence answers

| Observation | Interpretation |
|---|---|
| The source names a versioned assembly in the selected file or release manifest | Record that attribution and check its current, previous or suppressed status. |
| A GFF build directive names an accession | It identifies the annotation's coordinate system. Check which FASTA the annotation uses. |
| A [file checksum](#check-a-published-file-checksum) agrees with the archive manifest | Keep the file representation and size with the evidence. Check aliases and release status before assigning an ID. |
| Every record name and length agrees | Both inventories agree. Base changes, masking and revised chromosome names still require checks. |
| All complete sequence digests agree in both directions with matching copy counts | The normalized record contents agree. Check the sample, roles and chromosome assignments before combining releases. |
| Every scaffold block occurs in the draft | The final assembly can use those draft sequences. Review omissions, split points, overlaps, orientation and new joins. Keep the scaffolded product separate. |
| Only some records, gaps or sampled windows agree | Report covered bases and both denominators. Keep the relationship open. |
| The source lacks a complete comparison, or the evidence conflicts | Retain the lead and the reason for review. An accession missing from a current listing can be historical. |

The [NCBI assembly model](https://www.ncbi.nlm.nih.gov/datasets/docs/v2/data-processing/policies-annotation/data-model/)
distinguishes sequence records, assembly units and molecule assignments.
[Version history](https://www.ncbi.nlm.nih.gov/datasets/docs/v2/data-processing/policies-annotation/genome-processing/version-status/)
matters even when every sequence is unchanged. Paired GenBank and RefSeq
accessions can have different suffixes and different sequence inventories.
Keep chromosome, unplaced and organelle records separate when explaining a
difference in totals. Preserve both haplotypes.

## Work locally

Run these commands from the repository root in a private workspace with
authorized local inputs. The comparison script performs no network requests,
does not update the weekly ledger and does not change a catalog decision.
Keep profiles, reports and comparison outputs outside version control.
Profiles contain sequence identifiers and fingerprints. Member tables
contain coordinates and may identify specimens.

```sh
tool=scripts/compare_assembly_contigs.py
python3 "$tool" profile portal.fa.gz portal.tsv.gz
python3 "$tool" profile archive.fna.gz archive.tsv.gz
python3 "$tool" compare portal.tsv.gz archive.tsv.gz --members matches.tsv
```

The commands print JSON. New profile and member files must have unused names.
Plain FASTA, gzip, bzip2 and xz are recognized by content. A dash in place
of a profile input FASTA reads standard input. Check a trusted total with
`--expected-bp` when it covers exactly the same sequences. A clean end of
file alone cannot rule out a truncated source. Check the original file
checksum whenever one is available.

The first token of a FASTA header labels the record. Ordinals start at one
and disambiguate repeated names. Every interval is zero-based with an
exclusive end. Case and whitespace are ignored for SHA-256 comparisons.
IUPAC ambiguity codes, including N, are literal. Copy counts are preserved.
The script pairs equal forward sequences first, then reverse complements.
Individual pairings of identical copies are arbitrary. The report flags
ambiguous copies and never uses a header to override a sequence difference.

By default a run of at least ten Ns separates two blocks. Adjust
`--min-gap` on **both** profiles when a release documents another convention.
N runs are an approximation of contig boundaries. Prefer the provider's
signed placement file for actual boundaries and gap sizes. A declared DNA
Zoo `hic_gap` component already contributes its length on every visit.

For records long enough to hold three disjoint samples, the profiler also
checks the beginning, middle and end. The default `--window` is 4,096 bases.
Windows with more than 10% Ns are omitted. Equal samples can miss changes
between windows. No exact block match also leaves open the possibility of
shorter matching stretches or a shifted boundary.

## Find matches across a collection

A provider can change the specimen label or use a different taxon name.
The local `scan` command looks for shared sequence content before using
any of those labels. Create a private, tab-separated list with columns
`id`, `profile` and `sha256`. Use distinct IDs for archive versions,
members and haplotypes. Paths are relative to the list unless absolute.
The digest is the SHA-256 of the complete compressed profile file.

```sh
python3 scripts/compare_assembly_contigs.py scan profiles.tsv \
  --matches leads.tsv --min-non-n 50000
```

The scan checks complete multisets of forward records, whole records
allowing reversal, and blocks allowing reversal. This preserves the copy
counts while ignoring the order of records. It separately counts exact
shared records and blocks with at least the indicated number of non-N
bases. A full multiset hit is reported even if all records are short.
The two denominators overlap because a whole record can also be a block.
Keep them separate.

Each lead names both profiles and their digests, settings, checks and
outcomes. A pair with no reported lead may still share short or changed
sequences. Verify a lead with `compare --members` before reviewing its
sample, version, assembly scope or relationship. The scan loads one full
profile at a time and retains an index of large units. Many similar
assemblies can produce a large number of pairs.

## Check a published file checksum

When the depositor lists a file MD5, start with the two text files in the
[NCBI assembly folder](https://www.ncbi.nlm.nih.gov/datasets/docs/v2/data-processing/policies-annotation/genomeftp/).
Keep the versioned assembly report and the checksum list for the same
release. Choose the representation of the **selected source file**.
These checks work without either FASTA.

| Selected file | NCBI text file | Option |
|---|---|---|
| Plain genomic FASTA | `uncompressed_checksums.txt` when available | `--form plain` |
| Gzip genomic FASTA | `md5checksums.txt` | `--form gzip` |

For a plain file, set `ACCESSION` to the full assembly version and
`SOURCE_MD5` to the depositor's file checksum. Pass the optional size in
bytes if the source lists it.

```sh
python3 "$tool" manifest "$ACCESSION" assembly_report.txt uncompressed_checksums.txt \
  "$SOURCE_MD5" --form plain --bytes "$SOURCE_BYTES"
```

The command verifies the report's version and MD5 against the manifest,
then selects the whole-genome filename with the same prefix. It skips
coding sequence files and nested directories. The plain manifest also
provides byte counts and a CRC32 for checking the report. A matching MD5
with a contradictory byte count gives `size_conflict`. The gzip manifest
has no byte count, so `size_match` is `null`.

Treat `matching_md5` as file-level evidence. A match can occur in multiple
releases. With `different_md5`, check the sequences if possible. Header
changes, wrapping and recompression can each change a file checksum.
Keep zip archives, bundles and replacement files separate from the
selected FASTA. MD5 here is a comparison with published metadata and
does not authenticate the depositor or the archive.

## Start with an index if the source publishes one

A [FASTA index](https://www.htslib.org/doc/faidx.html) gives one record name and
length per line. Some providers expose it separately in a genome browser.
For example, the [GWH browser](https://ngdc.cncb.ac.cn/gwh/browser/index/Zea_mays/GWHAAJX00000000/GWHAAJX00000002/1/200)
selects an assembly configuration by its GWH accession. In the
[example animal configuration](https://ngdc.cncb.ac.cn/gwh/jbrowse2/data/GS/GWHGSEI00000000.1/GWHGSEI00000000.1.json),
look for `assemblies[].sequence.adapter.faiLocation.uri`. Resolve that relative
path alongside the configuration. The `.fai` is a text index. A `.gzi` maps
compressed offsets and cannot substitute for it. Keep the source, date and
version with the index, and confirm the published record count and span.

Compare a local five-column FASTA index with a versioned NCBI assembly report.
Supply the provider's published totals where available. The example uses
shell variables for the selected record and its metadata.

```sh
python3 scripts/compare_assembly_contigs.py index "$FAI" "$ACCESSION" "$REPORT" \
  --expected-records "$RECORDS" --expected-bp "$BP" --members inventory.tsv
```

The default compares the entire archive. Repeat with `--scope nuclear` to
exclude organelles and units marked non-nuclear, `--scope primary` for records
in the Primary Assembly unit, or `--scope placed` for assembled chromosomes.
Each run reports how many archive records and bases it excluded. Use a new
members file for each scope. A complete subset match can still omit unplaced
or mitochondrial sequence.

Compare sequence names and versioned accessions separately. The length
comparison preserves repeated lengths and counts a copy at most once.
The members table retains both sides without guessing which equal-length
records correspond. Even a perfect length match leaves base identity untested.
Check previous versions and alternative haplotypes before choosing an ID.
If a matching length inventory points to another taxon, hold the species
assignment for independent sample and sequence evidence.

## Check all available assembly versions

A release with two extra scaffolds can share every source record with a
deposit. Another release may have exactly the same inventory as the deposit.
Comparing only the count of shared records would tie the two candidates.

Use `scan-inventories` to screen a collection of local indexes or finished
profiles against every supplied NCBI assembly report. Include previous and
current versions. Give each source file or archive member a distinct ID
and each report its versioned GCA or GCF accession. The input is a
tab-separated file with four columns in this order.

| Column | Value |
| --- | --- |
| `id` | Unique source label or exact accession from the report |
| `kind` | `index` for a five-column FASTA index, `profile` for a completed profile, or `report` for an NCBI assembly report |
| `path` | Local file, resolved relative to the input list |
| `sha256` | Lowercase SHA-256 of the file as stored, including compression |

```bash
python3 scripts/compare_assembly_contigs.py scan-inventories inventories.tsv \
  --matches version-checks.tsv > version-summary.json
```

The command works offline. It reads one input at a time, verifies its
checksum and examines the full, nuclear, primary and placed record sets of
each report. For each scope it sorts the lengths with every copy retained,
encodes each as an unsigned 64-bit little-endian integer and hashes the
result. The output keeps every matching version, lists matching scopes for
that version together and records a negative result for every source with
no equal inventory. The summary binds the input list by SHA-256 and counts
all source and report pairs. An invalid report, partial profile or changed
checksum stops the scan before the matches file is published.

Record lengths can agree across different samples, orientations or
sequences. For each candidate, check the organism, specimen, haplotype,
release history and the actual source member. Follow up with the
[sequence comparisons](#find-matches-across-a-collection) and retain
the separate checks for each version. A negative screen covers only
the supplied reports and scopes.

## Compare a local profile with NCBI gap coordinates

For the exact assembly version, use the matching `*_assembly_report.txt`
and `*_genomic_gaps.txt.gz`. Check the filenames and published file digests
before comparing them. A missing table means the positions are unknown.

```sh
python3 "$tool" gaps source.tsv.gz "$ACCESSION" assembly_report.txt \
  genomic_gaps.txt.gz --scope all --members gap_pairs.tsv
```

The command checks the versioned sequence IDs and interval lengths, converts
one-based inclusive intervals to zero-based half-open coordinates, combines
adjacent gaps and applies the profile's minimum run length. It compares
record spans and gap positions in the forward direction. File order and
sequence names can change. Repeated layouts consume one copy per match.
The member file shows unmatched and ambiguous records. A secondary count
removes terminal gap runs from the source only. Another check compares
the ordered block lengths within each record, ignoring the gap sizes.

Retain the scope, excluded records, gap counts and denominators. A gap-free
record contributes only its length. Two equal layouts can have different
bases. Run `compare` on both profiles or check published record digests to
test the sequence claim. Keep results in the private
[comparison ledger](RELATIONSHIPS.md).

## Check the exact size of a plain FASTA

For a deposit that lists the exact byte count of a single uncompressed
FASTA, test a specific formatting hypothesis against a versioned report.

```sh
python3 scripts/compare_assembly_contigs.py size "$ACCESSION" "$REPORT" "$BYTES" \
  --scope all --header name --width 60
```

Each record starts with `>`, one UTF-8 identifier and a line ending. The
calculation counts every sequence byte and restarts line wrapping for each
record. It assumes a final newline, no descriptions and no blank lines.
Use `--width 0` for unwrapped sequences and `--crlf` for two-byte line endings.
The header choices are the reported sequence name, the versioned sequence
accession, or the assigned molecule for placed chromosomes. The index command
above explains the four scopes.

Do not use compressed sizes, rounded storage units or the size of an archive
containing multiple files. An exact fit can support a release when a separate
study, specimen or assembly statistic agrees. Many different sequences
can have the same lengths and file size. Record every plausible version,
scope and layout tested. A mismatch rules out only the stated formatting
hypothesis. A chromosome-only fit leaves unplaced records untested.

## Verify complete components from saved profiles

When the full block multisets agree but the record paths differ, test whether
every scaffold in one file occurs intact in the other. Put the proposed
chromosome product first and the input scaffolds second.

```sh
python3 "$tool" layout chromosomes.tsv.gz scaffolds.tsv.gz --members placements.tsv
```

The check uses previously verified profiles with the same gap threshold.
It compares uppercase block hashes in both orientations. Each component must
occur exactly once. The offsets must preserve its block order and internal
gap lengths. Both ends must fit, and every base in the product must be
accounted for by a component or an intervening N run. A record containing
one component also needs a whole-record digest match.

The optional TSV gives record numbers, names, zero-based half-open coordinates
in the product, strand and preceding gap size after accounting for the
component ends. Adjacent runs of Ns have no visible boundary. Their lengths
can show that an end fits, but cannot establish where each N originated.

A repeated block, an ambiguous strand, an all-N record, a changed internal
gap or an incomplete placement stops the check before it writes the table.
Record that result as inconclusive. For successful tests, keep both releases
and report the component counts, additional gap bases and input version.
A complete placement describes a compatible layout. It cannot establish the
sample, submission history or biological correctness of a join.

## Verify a supplied path for every product record

A draft record can be cut into several pieces. If the source supplies the
paths, check them directly against a profile of the finished product.

```sh
python3 "$tool" paths product.tsv.gz final.assembly.gz draft.fa.gz --members paths.tsv
```

Use `-` for the draft to read standard input. The command works locally.
It holds the product profile, path definitions and placed draft material
in memory. The output contains counts, ordinals and digests. The draft
inventory digest covers each identifier, a zero byte and the binary
SHA-256 of its uppercase sequence in input order. The product inventory
digest covers each length and forward SHA-256 in profile order. The
layout digest covers the decompressed file. Verify file versions,
published checksums and access terms separately.

Use the explicit-gap form of a signed `.assembly` file. Each header gives
`>label`, a consecutive one-based index and a length. Adjacent definitions
such as `piece:::fragment_1` and `piece:::fragment_2` partition draft record
`piece` in header order. Their widths must sum to its length, including
any omitted pieces. Use exact draft identifiers. A path is one line of
signed indices. Negative indices reverse-complement the indicated
interval. A `hic_gap` or `hic_gap_1` definition inserts its specified
number of Ns. Only these synthetic gap indices can be reused. No gap
is assumed between adjacent intervals.

The command hashes each ordered path and compares its full length and
forward digest with a product record. Each copy can be consumed once.
When several product records are identical, the chosen ordinal is one
possible assignment. A complete result accounts for every product record.
It can coexist with unplaced draft material. Check `unplaced_component_bp`
and `draft_records_outside_layout`. Keep draft and product releases
separate. If a layout had to be inferred, label the inference and retain
the original evidence even when every resulting record agrees.

For DNA Zoo releases, follow the [data usage statement](https://www.dnazoo.org/usage)
and cite the [scaffolding method](https://doi.org/10.1126/science.aal3327)
and the study supplying the draft.

## Trace a different scaffold layout

```sh
python3 "$tool" trace draft.fa.gz chromosomes.fa.gz --members placements.tsv
```

The draft is held in memory. Whole draft records have priority. For a
remaining block, the script checks both strands for exact substrings in
longer draft records. The default minimum fragment length is 1,000 bases.
The default search budget is 100 billion candidate bases across both strands.
Use `--min-segment` or `--search-bp` to adjust those limits. The TSV separates
multiple placements, skipped searches and absent fragments. A question mark
denotes a sequence equal to its reverse complement.

Check `unresolved_bp`, `repeated_source_bp` and `unused_source_bp` before
concluding that two files use the same material. The first measures untraced
block bases. The second detects overlapping placements on the same draft
record. The third counts draft bases outside all assigned intervals.
`gap_bp` measures the target's excluded N runs. Confirm joins independently
when a source provides a layout. Unused sequence can represent alternative
haplotypes, unplaced scaffolds, contaminants or assembly changes.

## Check the archive with sequence metadata

A local versioned [NCBI assembly report](https://www.ncbi.nlm.nih.gov/datasets/docs/v2/data-processing/policies-annotation/genomeftp/)
can be used with a local [ENA Portal API](https://ena-docs.readthedocs.io/en/latest/retrieval/programmatic-access/advanced-search.html)
`sequence` export. Request `assembly_accession`, `sequence_accession`,
`base_count` and `sequence_md5` in TSV format. For a RefSeq comparison,
query the paired GenBank project. An ENA search by assembly stem can return
an incomplete or newer set. The join requires a versioned sequence accession
and length from the requested NCBI report. RefSeq rows need an explicit
equality relationship to the GenBank sequence to use its checksum.

```sh
python3 "$tool" archive portal.tsv.gz "$ACCESSION" assembly_report.txt \
  --ena ena.tsv --members archive-check.tsv
```

Omit `--ena` to compare only the inventories. A missing checksum contributes
no sequence evidence. The command compares available forward uppercase MD5
values against single copies of local sequences. These legacy checksums are
for interoperability. They do not authenticate a file. Confirm the assembly
report's source and completeness independently. In particular, matching
every *available* checksum does not imply a full match when unplaced records
are absent from the export.

## Check published Refgenie digests

When a local FASTA is available, [Refgenie](https://refgenie.org/) can supply
an independent reference inventory. Look up the complete assembly version
in the [v4 catalog](https://api.refgenie.org/v4/genomes?q=GCA_963993115.1).
Save the matching catalog entry with its retrieval date. Confirm the returned
`assembly_accession` and copy its `digest` field. A search can return several
assemblies or differently named collections.

The [v4 sequences metadata](https://api.refgenie.org/v4/genomes/CQQkP95Us8rsWZPDcQWblLIz8tO9xYxg/sequences)
for that example is a JSON inventory of names, lengths and checksums. Save
the response locally as `metadata.json`. Use the corresponding versioned
NCBI assembly report for the same accession.

```sh
python3 "$tool" refgenie portal.fa.gz GCA_963993115.1 assembly_report.txt \
  CQQkP95Us8rsWZPDcQWblLIz8tO9xYxg metadata.json --members records.tsv
```

The command checks the collection identifier and totals supplied in the
metadata. It trusts the saved registry response and does not independently
reconstruct the collection identifier. Only exact sequence accession versions
with matching lengths are eligible. Aliases and unversioned names are ignored.
Each local record is compared forward, in uppercase, using the
[sha512t24u sequence digest](https://docs.refgenie.org/refget/digests-explained/).
When present, the registry MD5 must agree too. An MD5 alone cannot fill a
missing sha512t24u. Each copy is consumed once. Assignments between identical
copies are arbitrary.

Check the number of matched records against **both** the local and archive
totals. Inspect `missing_digest` and `unmatched` rows separately. A full match
is scoped to the requested GenBank or RefSeq report. Inspect its paired
report for additional molecules. A shared nuclear complement can accompany
a different mitochondrial inventory.

## Localize a difference

```sh
python3 "$tool" diff portal.fa.gz archive.fna.gz --left-record 2 --right-record 4
```

Choose the ordinals from the profiles after verifying the proposed pairing.
Use `--reverse` to compare against the right reverse complement. Coordinates
on the right then refer to that oriented sequence. The output includes the
common prefix and nonoverlapping suffix. Equal-length records also get the
count of unequal positions and the first mismatch intervals. Choose
`--limit` to change the default of 30 intervals. This is a coordinate check.
An insertion can shift all subsequent bases. Use a local aligner for
rearrangements or indels, retain the alignment parameters and merge
overlapping intervals before reporting coverage.

Finally, record the exact files, source terms, versioned reference, evidence
scope, any unresolved assignments and the next check. Keep source corrections
separate from a decision to add, merge or retire an assembly.
