# Which archive version corresponds to this assembly?

A source release keeps its own catalog ID even when every record matches
an archive release. Store the exact file or archive member, haplotype,
version and source terms with its evidence. A missing archive match leaves
a separate source entry whose relationship is still open.

## Weekly review

1. Run the [weekly survey](WEEKLY.md) with the usual catalogs. Start with
   `match_index.tsv` for one row per source and target. Read each numbered
   check alongside the result with the same number. Use `match_checks.tsv`
   for the underlying metadata values and `relationships.tsv` for the
   reviewed evidence, counts and reasons to reopen a comparison. Inspect
   `shared_files.tsv` for file conflicts and `review_links.tsv` for leads
   such as a same-species example.
2. Identify the particular object and the role of each candidate. A
   citation may refer to a draft, a superseded assembly or another sample.
   Verify identifiers against the project, specimen, methods and article
   supplements. Record a name change only with taxonomic or study evidence.
   Preserve the original names, including discrepancies.
3. Compare inventories and, where permitted, use the
   [local comparison tools](CONTIGS.md). Include every unplaced, organellar
   and alternate sequence in the initial inventory. Count repeated records
   with their multiplicities. Record extra or omitted records separately
   when restricting the comparison to a subset.
4. Save a private comparison TSV outside the checkout. Supply it to the
   normal refresh with `--comparisons "$COMPARISONS"`. The option replaces
   the whole evidence table. Omitting it retains the prior checks, and a
   header-only file clears them. The next refresh checks both sides again
   even if only the archive changed. The weekly reader requests metadata
   only. It never transfers a genome or reruns a sequence comparison.
5. Check `relationship_changes.tsv` and `relationships.tsv` before relying
   on any proposed accession. The evidence table is independent of manual
   decisions. A comparison cannot approve an import, change the accession
   in the catalog, or assign a release to another haplotype.

## Private comparison TSV

Use the first columns of `relationships.tsv`, through `evidence_sha256`.
The first run writes the header even with no comparisons. Each combination
of catalog ID, accession and role occurs once. Combine complementary tests
in the supporting record. Keep separate rows for alternative versions.

| Fields | What to enter |
|---|---|
| `catalog_id`, `review_key` | Copy both from the same row of `screen.tsv` used for the comparison. |
| `accession`, `archive_key` | Use the full GCA or GCF version and its key in `archive_keys.tsv`. A source-only review leaves both blank. |
| `role` | Use `release` for a reviewed proposal for this exact object. Other roles are `alternative`, `draft`, `related`, `replacement` and `source`. |
| `finding` | Use the strongest supported result in the table below. |
| `source_count`, `source_bp`, `archive_count`, `archive_bp`, `matched_count`, `matched_bp` | Enter all six positive integers for measured results. Use the same unit on both sides. Leave these fields blank for other results. |
| `check_performed`, `result`, `outstanding` | State the actual tests and scope, observed result and remaining uncertainty. All three are required. Include accession versions, settings and denominators in the supporting record. |
| `hold` | Optional review flags such as `taxon_conflict`, `sample_conflict` or `alternate_haplotype`. |
| `evidence_url`, `evidence_sha256` | Public source link without credentials and a lowercase SHA-256 of the corresponding private evidence record. Retain the evidence itself and verify its digest locally. The survey validates the format and tracks changes to that digest. |

`archive_key` covers the version's listing fields, its named partner and
current version when present. For a version outside the listing, compute
the key with `relationships.archive_key(accession, listing)` using the
same `feeds.listing` used for screening. The entry remains flagged
`outside_listing`. If it later appears, the old evidence becomes stale.

| Finding | Interpretation and units |
|---|---|
| `same_records` | All whole records agree forward, including copy counts. Log the hash method and whether the digests were computed locally or published. |
| `oriented_records` | All whole records agree after allowing reverse complements. Record the reversed count. |
| `nuclear_only` | All source records match the verified nuclear subset. Give the full archive denominator and document every excluded record. |
| `same_blocks` | All gap-split blocks agree. Give counts and spans of blocks, excluding the gaps. Record whether paths, placement, orientation or gaps differ. |
| `partial`, `partial_blocks` | Only a subset agrees. Use whole records or gap-split blocks respectively. Include unmatched copies. |
| `file_digest` | A published file checksum agrees for the specified representation. Compare the uncompressed or compressed bytes consistently. |
| `inventory`, `structure` | The evidence concerns labels, lengths or layouts. List each actual test and result. |
| `declaration`, `metadata` | A source names a release, or a metadata review supports a proposal. State the exact evidence and any contradictions. |
| `no_hit` | The named comparison found no match. Edited relatives may remain possible. |
| `unresolved` | Source-only review. Record what was tried and what could identify a target. |

Block-only, partial, structural and negative results cannot carry the
`release` role. A reviewer may propose a release on documentary or inventory
evidence. Only `same_records` on a release appears in `complete_records`.
If a second version has identical content, retain that version as a
separate comparison and explain which ID is preferred and why.

## Reading the handoff

* A row in `match_index.tsv` can describe a positive screen, a lead,
  a control or an earlier comparison. Use `positive_archive_screen=yes`
  to reproduce just the pairs in the duplicate screen. A positive screen
  can coexist with a failed sequence check. Only the active proposals
  appear in `proposal`. Always read the holds and the comparison states.
  The numbers link methods with outcomes within one row of one snapshot.
  Compare releases across snapshots using the catalog ID, versioned target
  and evidence hashes. Source-only findings stay in `relationships.tsv`.

- `relationships.tsv` retains every submitted check with its state,
  reason and archive status. Source changes, archive changes, absent
  objects and incomplete refreshes can reopen checks. A stale check
  keeps its old evidence but contributes no current proposal.
- `relationship_work.tsv` lists the surviving proposals, draft inputs,
  alternatives, related releases, replacements and next action per source.
  `follow_screen` means no separate comparison has been supplied.
- `relationship_groups.tsv` preserves the watchlist denominator. A proposal
  requires all members to support the same version. `held` keeps the
  proposal visible alongside the review flags. Missing, stale, disputed
  or untested members block a group-level proposal.
- `relationship_changes.tsv` shows changes in the comparison state, evidence
  or next action since the preceding snapshot with a comparison ledger.
  Check the new source and archive records before renewing any stale keys.

Keep the TSVs, hashes and member-level evidence in private storage.
Only public methods, metadata and synthetic examples belong in the repository.
