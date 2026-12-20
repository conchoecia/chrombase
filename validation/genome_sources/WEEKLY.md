# Weekly animal assembly survey

Use this to find releases worth adding to Chrombase and to revisit unresolved
assemblies when the evidence changes. A run reads public metadata and local
TSVs. It never fetches sequences, opens an account, clicks through a challenge,
stages files from tape, edits a database or commits its output.

## Start a review

Run from the checkout with Python 3.9 or later on a Unix host. Set
`SURVEY_STATE` to a private directory outside the checkout on a filesystem
with advisory locks and atomic rename. Set `NCBI_TAXDUMP` to the current
extracted NCBI taxonomy directory with `nodes.dmp`, `names.dmp` and, when
available, `merged.dmp`. Refresh the taxonomy with the normal Chrombase inputs.

```sh
python3 scripts/refresh_genome_sources.py \
  --state "$SURVEY_STATE" --taxdump "$NCBI_TAXDUMP" --live
python3 scripts/refresh_genome_sources.py --state "$SURVEY_STATE" --status
```

The first command is the entry point for an existing weekly runner. It is
safe to call more frequently. Each live reader becomes due seven UTC dates
after its last successful check. A failed reader is due on the next call.
Overlapping runs stop at the state lock. Nothing installs a schedule. Use
`--force` for an immediate repeat or `--feed jgi --feed echinobase` to limit a
live check. With `--feed`, `--force` applies only to those named readers.
NCBI is included when due unless a local reference is supplied.

The initial run seeds the inventory from the [portal records](portal_records.tsv),
[file table](assembly_files.tsv), [OceanOmics](oceanomics.tsv) and
[CoralDB](coraldb.tsv). It also tracks the [deposit leads](deposit_leads.tsv).
A cold start has more work than a routine update. Reuse existing external
catalogs where available. The request interval is at least two seconds,
including between pages. See `pending.tsv` for remaining directory details.

For a **network-free replay** use a local NCBI listing and omit `--live`.
The example includes optional catalogs and chromosome lengths produced by
the [external genome tools](../../docs/external-genomes.md).

```sh
python3 scripts/refresh_genome_sources.py \
  --state "$SURVEY_STATE" --taxdump "$NCBI_TAXDUMP" \
  --ncbi-listing "$NCBI_LISTING" --chromosome-map "$CHROMOSOME_MAP" \
  --catalog gwh="$GWH_CATALOG" --catalog dnazoo="$DNA_ZOO_CATALOG" \
  --catalog figshare="$FIGSHARE_CATALOG" --lengths "$DNA_ZOO_LENGTHS"
```

Use a complete animal reference with one row per versioned accession and
the column names in [REPORT_FIELDS](feeds.py). Assembly accession, organism
taxonomic ID and assembly level are required. Provide assembly status and
the paired accession whenever possible. If the status column is absent,
supply only current releases. Supply the chromosome map and lengths on each
invocation where those comparisons are wanted. A change of local inputs
triggers a recheck without repeating up-to-date network requests.

Use a stable label for each `--catalog name=PATH`. Supply the same label for a
replacement export. Rows need `catalog_id`, `source`, `organism_name` and
`level` in the [Chrombase catalog schema](../../src/external_genomes/catalog.py).
Use a different ID for every version, assembly and haplotype. Keep the
original label and ID on corrections. Omitted catalogs and unchanged imports
retain their records. The program rechecks taxonomy and duplicate evidence,
including for imported catalogs that were already screened.

## Read the results

Open `current/summary.md` under the state directory. The tables are UTF-8
with a header row. Treat URLs and titles from external services as untrusted
text. Store local annotations separately from the immutable snapshots.

| Question | Files under `current/` |
|---|---|
| What was checked, when and how? | `sites.tsv` lists every registered site, method, last attempt, last success, next due date, failures and terms. `manual.tsv` identifies checks needing attention. |
| Which archive versions might the reference have missed? | `ena_assemblies.tsv` and `ena_updates.tsv` compare versioned releases. `ena_components.tsv` checks organelle scope. `ena_wgs.tsv`, `ena_searches.tsv` and `ena_wgs_links.tsv` record the component sets, targeted checks and candidate versions. |
| What is different? | `changes.tsv` tracks new, changed, absent, returning or reclassified records. `ncbi_changes.tsv` covers reference releases and status changes. `index_changes.tsv` and `link_changes.tsv` show index and page changes. |
| Where can we find new sources? | `leads.tsv`, `lead_changes.tsv`, `new_hosts.tsv`, `deposits.tsv` and `file_leads.tsv`. Review each before adding it to the register. |
| Which records are ready to evaluate? | `candidates.tsv` lists automatically flagged records. `distinct.tsv` lists chromosome-scale releases marked distinct by a reviewer. Both use the Chrombase catalog columns. Check the sample, assembly, access conditions, provenance, release history and potential mirrors before intake. |
| What needs more evidence? | `screen.tsv` contains the full duplicate check. `unresolved.tsv` lists the open identity questions with reasons, comparison accessions, next checks and links. `pending.tsv` tracks incomplete metadata work. |
| Where are the source page and the relevant NCBI records? | `review_links.tsv` pairs open and ungraded source records with their archive links, names, levels and status. |
| What happened to previously grouped cases? | `watch.tsv` preserves the review groups. `watch_changes.tsv` lists changes after the initial baseline. `decisions.tsv` holds the local review decisions. |
| What were the inputs? | `inventory.tsv` and `ncbi.tsv` retain the metadata. `manifest.json` has input and output SHA-256 hashes, the preceding snapshot, reader receipts and counts. `state.json` holds the indexes and search history. |

### Check the evidence behind each match

Start with `match_index.tsv`. It lists each source–target pair once and
gives each check the same number as its result. Filter on
`positive_archive_screen=yes` for the duplicate-screen pairs. Review
leads, reported drafts and stale comparisons can also have entries in
this index. The `proposal` and `holds` columns give the current review
decision. The index preserves contrary results for the same target.

Use `source_cites_version=yes` to see exactly which versions the source
mentions, including historical citations. Use `archive_index_target=yes`
for an explicit link to one current archive group from a provider index.
Both reciprocal GenBank and RefSeq accessions may be cited. An index
entry can refer to a lower-level assembly outside the chromosome screen.
The `ncbi_example` for these rows is a cited accession. Elsewhere it is
a species example. Other assemblies can share a BioSample, including
alternate haplotypes. Keep their checks separate. A citation alone
does not establish file identity.

Open `match_checks.tsv` for details. Each row identifies the catalog record, target
and test performed, both observed values, the criterion and the outcome.
A match can have several rows. These cover shared identifiers, declarations,
draft inputs, matching chromosome lengths, similar total spans and files
shared across sources. A citation can name an absent or historical version.
Follow the exact accession suffix through `ncbi.tsv` or `archive_keys.tsv`.
A BioProject hit can point to several samples. Keep each hit separately.
The `exact_span` check flags an identical length under a different species
assignment. Verify that assignment before interpreting the length.
Rows with `target_kind=suggestion` explain review links such as label
matches, current partners, later versions and same-species examples.
Their `review_only` result leaves the identity question open.

Check `shared_files.tsv` when the selected URL or file checksum appears
under conflicting taxa, samples, specimens or haplotypes. Inspect the
indicated fields and the linked catalog IDs. A pooled archive can contain
several species, each with its own member and annotation. The screen
moves affected candidates to the unresolved queue and reopens their
previous evidence when another selection changes. The duplicate rules
themselves are unchanged.

Use the [comparison ledger](RELATIONSHIPS.md) to add full-record checks,
component and gap comparisons, published checksums, or reviews of the
selected file. `relationship_groups.tsv` summarizes the original watchlist.
`relationship_work.tsv` keeps every catalog ID, including sources without
a known archive version. Neither table authorizes a download or an import.

### Read the comparison links

Filter `review_links.tsv` by `site_id` (for example, `echinobase` or `simr`)
or `organism_name`. The source page and the taxon search are separate from
each accession link. The source level can be blank when the archive level
is known. Never transfer a level to a portal release based on its label.

The `basis` column explains each lead. `screen` marks a comparison from
the duplicate check, including a cited draft or a conflicting taxon.
`current_partner` requires a reciprocal link between a historical release
and its current GenBank or RefSeq partner. `later_version` identifies
a newer current version of the same accession stem. `build_label` and
`filename_label` flag a current same-species build name with a digit,
matched case-insensitively as a whole label or a bounded string in a filename.
`label_separator` flags the same build label after removing spaces, hyphens
or underscores between a letter and a digit, as in `Root_2.1` and `Root2.1`.
Version digits and decimal points stay intact.
`species_example` only gives an example from the same species. `no_target`
keeps an open row visible when no comparison was found. `outside_listing`
means a cited accession was absent from the supplied reference. Check the
archive history before concluding it was suppressed.

Count distinct `catalog_id` values in this table. Multiple links can refer to
one source record. These hints have no effect on the queues or decisions.

For assembly IDs that remain ambiguous, [compare local sequence records and
trace scaffold blocks](CONTIGS.md). Record a cited release, a matching
inventory and a sequence comparison as separate kinds of evidence. A mixed
deposit can contain several species. Check each selected filename and
annotation before using a deposit-wide accession.

### How to count

An external catalog ID is a **source record**. Two records may be different
haplotypes, different releases or two copies of the same file. Keep groups,
source records, NCBI accessions and species counts separate. The NCBI summary
reports both current accessions and groups made by collapsing reciprocal
GenBank and RefSeq pairs. It includes humans. The intake screen excludes
humans. [Assembly status and version history](https://ncbi.nlm.nih.gov/datasets/docs/v2/data-processing/policies-annotation/genome-processing/version-status/)
explain why previous and suppressed records are retained outside current coverage.

The screen calls [Chrombase's duplicate check](../../src/external_genomes/dedup.py)
on current records. Its original `dedup_class`, `selection` and evidence
remain visible. Read `queue` and `reason` for the weekly review. A shared
project, BioSample, cited accession, species or similar total can justify a
comparison without proving that two builds are the same. A reference index
that directly identifies one current release has its own `archive_link`
queue. Cross-taxon matches, old versions and citations to lower-level drafts
need review. Reported megabases and compressed bytes never become exact
sequence lengths.

A chromosome-scale or complete animal release can become a candidate if
NCBI has only lower-level assemblies for that species or none in the
reference. Review deferred records, ungraded data, unresolved names,
excluded taxa and lower levels in `screen.tsv`. A candidate is a lead for
[Chrombase intake](../../docs/external-genomes.md). No file has passed
sequence validation merely because its metadata was listed.


## Checking the ENA archive

Use `--live --feed ena` with the state and taxonomy arguments above to select
the [European Nucleotide Archive](https://ena-docs.readthedocs.io/en/latest/retrieval/programmatic-access/advanced-search.html).
The default live run includes this reader. Each table records the check,
outcome and result. A row in these six tables never creates an additional
external genome in the counts.

1. Read the public assembly and WGS set indexes for
   `tax_tree(33208) AND NOT tax_tree(9605)`. Each response must fit within
   24 MB and return fewer than 60,000 records. `ena_assemblies.tsv` checks
   exact GenBank versions, current-version pointers and other versions of
   each accession in the supplied listing. Inspect the status, taxon, span
   and scope. An absent version may reflect listing filters or timing.
2. Repeat the assembly search by update date. Start seven days before
   the newest WGS update, or at the newest observed assembly update if
   earlier. Require an overlapping assembly version and fewer than 4,000
   records. `ena_updates.tsv` identifies additions and shows the prior
   and incoming metadata, changed fields and both row hashes. Keep newer
   records. Review same-day conflicts and entries without a positive span.
3. For each WGS key missing from the ENA assemblies, request exact keys in
   batches of up to 74 plus a known control. Try keys still missing once more
   in order of recent updates. Each response must include a known assembly
   version for the control and fewer than 600 rows. The reader allows 24
   follow-up requests in total. `ena_searches.tsv` records the query, control
   and returned versions for every tested key. A failed validation keeps the
   previous index. A successful search can still miss a recent release.
4. Start with `ena_wgs.tsv` to see each master and the candidate versions.
   For the evidence behind each candidate, find the same versioned WGS key
   in `ena_wgs_links.tsv`. Each row names the ENA or NCBI index and compares
   the assembly stem, taxon, sample, project and span. Missing values remain
   unknown. Several versions may share the same contigs. Use the exact
   assembly report and [sequence checks](CONTIGS.md) to establish identity.
5. Inspect `ena_components.tsv` before interpreting small complete genomes
   or chromosome-level releases. [ENA accepts organelles at these levels](https://ena-docs.readthedocs.io/en/latest/submit/fileprep/assembly.html).
   For full releases up to 1 Mb with a positive span, read the exact assembly
   XML and the [component metadata fields](https://www.ebi.ac.uk/ena/portal/api/returnFields?result=sequence).
   Size selects the checks. It never determines the classification.

The `mitochondrial_only` flag requires an exact assembly version and taxon,
a complete list of versioned components, and agreement between their summed
span, the assembly XML and the catalog. The number of components must equal
the reported scaffold count. Both indexes must identify every component as
mitochondrial and neither assembly record can report a WGS set. A different
component taxon or missing parent pointer still needs separate review in
`link_check`. A name alone earns only `mitochondrial_label_only`.

The two component requests are batched by assembly (up to 50 versions) and
by component (up to 60 accession stems). The reader checks the returned
component versions. It accepts at most 2,000 assemblies and 3,000 distinct
component stems per run. The table provides single-record URLs to repeat
each check. The sequence metadata endpoint returns fields such as length
and provider MD5. It does not transfer sequence data. A missing type or
unexamined assembly remains outside the verified mitochondrial count.
These annotations leave the supplied NCBI listing unchanged.

## What the readers check

The initial configuration has 54 live checks for the 227 registered routes.
These cover one NCBI reference, five catalog searches, two object or folder
listings with detail readers, one Figshare search, two discovery services,
seven sets of deposit manifests, four public indexes and 32 link checks.
The other routes remain visible for manual review, including 18 examples
outside animal scope and two retired routes. Inspect the method before
interpreting a successful check.

| Method in `sites.tsv` | Scope |
|---|---|
| `reference` | [NCBI Datasets](https://www.ncbi.nlm.nih.gov/datasets/docs/v2/reference-docs/data-reports/genome-assembly/) for taxon 33208. Pagination must account for every accession. |
| `catalog` | InsectBase organism metadata, LepBase assembly search, the CoralDB host genome tree, OceanOmics curated assembly listings and small statistics reports, and the JGI Metazoa search. |
| `directory` | DNA Zoo object keys, sizes and ETags, and GWH animal folder names and timestamps. Inspect changed or new folders first. Existing imports can supply the initial details. A numeric display page on the GWH host must show the exact requested accession. |
| `window` | The existing [Figshare searches](../../src/external_genomes/figshare.py) with [modified_since](https://docs.figshare.com/old_docs/api/articles/). Retain additional candidate files within each deposit, including alternate haplotypes. |
| `discovery` | [DataCite dataset titles](https://api.datacite.org/dois) and [Europe PMC article titles](https://europepmc.org/RestfulWebService). A paper and a deposit are separate leads. |
| `files` | File metadata for tracked public DOIs in [Zenodo](https://developers.zenodo.org/), CaltechDATA, [Dryad](https://datadryad.org/api/v2/docs/), Borealis, CUHK, Edmond and Harvard Dataverse. No content URLs are requested. |
| `index` and `links` | [ENA assemblies and WGS sets](#checking-the-ena-archive), GigaDB dataset DOIs, top-level folders in the Threatened Species and koala project buckets, and the public link sets of selected specialist pages. These indicate what to inspect next. A changed page alone cannot identify a new assembly. |
| `manual` | Follow the site-specific `find`, `retrieve` and `terms` instructions. The register retains retired sites and examples outside the animal survey. |

The first search covers the previous week with a one-day overlap. Later
searches go back to the last successful check with the same overlap, even
after a missed week. DataCite uses an [updated-date range](https://support.datacite.org/docs/how-can-i-query-the-rest-api-to-retrieve-results-for-a-specific-date-range)
and [cursor pagination](https://support.datacite.org/docs/how-should-i-set-up-my-query-via-the-rest-api-to-retrieve-large-numbers-of-records-10000).
A search window does not establish that older records have disappeared. A
full catalog can mark rows absent, retaining their evidence for later review.

Use `--detail-limit N` to adjust the work budget per directory and file
reader. The default is 50. New or changed entries get priority. The remaining
budget rotates through older checks so a broken entry can be retried without
blocking other entries. A pending record is not a confirmed absence.
`deposits.tsv` reports the file count and last successful check for each
tracked DOI. `file_leads.tsv` uses
the same filename and minimum-size filters as the Figshare reader, so
small or unusually named assemblies can be missed. Recheck any missing file,
access restriction or disagreement in size or checksum. For a [Zenodo concept DOI](https://support.zenodo.org/help/en-gb/1-upload-deposit/97-what-is-doi-versioning),
only a numeric metadata version on the same public API can be checked.
The record must confirm both identifiers. When the concept and version
point to the same release and agree on the full file manifest, the file list
uses the version DOI and keeps both in `tracked_dois`. Different releases
stay separate even when they share a filename or checksum. A restricted or archived
file needs a separate access check. The [JGI search](https://files.jgi.doe.gov/apidoc/)
combines analysis and project views by IMG ID. Its keyword results do not
cover all historical JGI projects. Records marked `PURGED` need restoration.

### Follow a lead

1. Start with `lead_changes.tsv` and `new_hosts.tsv`. Look at `animal_taxa`
   and `without_ncbi_chromosome` to prioritize exact binomial name hints.
   Unrecognized names stay visible. Check the taxon, original publication
   and specimen manually. No lead is automatically promoted.
2. Check the deposit's file list for genomic DNA, assembly level, release,
   haplotypes and checksums. Confirm reuse terms, embargoes and permission
   before downloading. Keep the deposit DOI and paper DOI separate.
3. Add reviewed metadata to a local catalog and import it with `--catalog`.
   Register genuinely new public routes using the [search guide](SEARCH.md).
   The live readers never crawl arbitrary links from a search result.
4. For a manually reviewed site, pass `--site-checks FILE` with columns
   `site_id`, `checked_on` (YYYY-MM-DD), `result` and `review_url`. Use
   `changed`, `unchanged`, `gated` or `unavailable`. A manual entry becomes
   due again after seven days. For gated portals use the reviewed
   [SIMRbase](README.md#simrbase-project-pages-and-filenames) and
   [Echinobase](README.md#echinobase-assembly-directories) links as starting points.

## Resolve a group

If the release offers a separate `.fai`, [compare its record inventory](CONTIGS.md#start-with-an-index-if-the-source-publishes-one)
with the versioned NCBI report before requesting sequence data.
[Check all available versions](CONTIGS.md#check-all-available-assembly-versions)
when you have multiple reports. Two releases can match the same number of
records while only one has the same inventory. Keep a matching input draft
or a chromosome-only subset distinct from the complete source build.

Use `--watchlist FILE` once to track a previously grouped review list.
Give each group a stable `group` value and a semicolon-separated `catalog_ids`
cell. Include `species`, `species_id`, `hold`, `check_next`, `landing_url` and
`same_species_example`. Use empty cells for unknown fields. A group can
have several catalog records, including mirrors. The grouped watch list can
be narrower than the new record-level review queue, which also includes
uncertain identifier and length matches and issues at lower assembly levels.
Do not add the two counts together. A missing member is
explicit. For GWH and Figshare, `newer_catalog_ids` links to the newest
observed version of the same provider accession or article. The original
group keeps its membership. Check each new file separately, especially for
articles with multiple species or haplotypes. An open group and its newer
versions stay out of automatic candidate exports. Compare the release,
sample and haplotype before closing an identity question.

To record a decision, copy the header of `decisions.tsv` into a separate
private file. Copy `catalog_id` and `review_key` from the screen. Enter
`covered`, `distinct` or `exclude` in `decision`, with a public `evidence_url`.
For `covered` supply a current, same-species NCBI `accession`. Pass the
complete table with `--decisions FILE`. The snapshot retains it for later
runs. Evidence changes invalidate a decision and reopen review. A group
is reviewed only when every member has a current decision. Review decisions
never automatically authorize a download.

## Failures and recovery

Each run writes a new dated directory, then replaces `current` atomically.
Keep the previous directories for audit. Do not edit the files in a snapshot.
A later run checks their digests before reading them. Only reviewed public
methods and metadata belong in version control. Keep run state, external
titles, host suggestions and operator decisions private.

* Exit 0 means the check finished or nothing was due. Inspect pending items
  and scope in `sites.tsv` even after success.
* Exit 2 means at least one reader failed. Its last good metadata remains.
  Rerun the same command to retry due readers. Do not assume an unavailable
  site has no genomes.
* Exit 1 means the run stopped before publication, for example when the
  reference is incomplete, a lock is held or an input is malformed. Check
  the error and rerun. Invalid command-line syntax also exits without publishing.

This is a discovery process with finite coverage. A successful run does
not certify that all genomes on the internet have been found. Iterate using
the [search log](searches.tsv), including the manual and gated routes.
