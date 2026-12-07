# September 6, 2025 animal cohort replay

The archived Chrombase intake contained 36,733 rows for 23,741 accession.versions. NCBI reported 7,523 as `Chromosome` and 83 as `Complete Genome`. Re-running the selector from the last commit before September 6 reproduces all 14,336 historical representative choices, including each accession, scale and annotation route. The 6,663 chromosome-level candidates passed to Genbargo comprised 1,190 annotated and 5,473 unannotated assemblies. The archived decisions held 288 embargoed and 12 ambiguous candidates. The human filter removed another 542. The resulting 1,089 annotated and 4,732 projected accessions reproduce all 5,821 Table S1 accessions across 4,454 taxids. [Historical selector and ignore list](https://github.com/conchoecia/chrombase/tree/34e70fb1306d39395e67430508b98c7b035ca2f6) · [Published supplementary workbooks](https://pmc-oa-opendata.s3.amazonaws.com/PMC13508932.1/sciadv.adz5561_tables_s1_to_s15_and_s17.zip)

## Selection evidence

The replay uses the September intake, package-availability flags, explicit ignore list, and archived Genbargo decisions. It checks every eligible accession for a retained nuclear assembled molecule. The sequence evidence comes from accession-matched archived `.scaffold_df.all.tsv` files when they establish nuclear presence, and NCBI Datasets sequence reports for the exact accession.version otherwise. Where NCBI omitted an accession from a batch, the retry requested all versions of that accession and accepted only the requested version. A current retrieval can reflect corrections to NCBI metadata since September 2025.

Historical embargo decisions remain binding for candidates present in the archived policy tables. Newly eligible candidates receive conservative Genbargo decisions dated September 6, 2025 using the archived assembly metadata and the pinned reviewed-publication table. Its one reviewed publication is dated June 2026 and could not lift a hold in September 2025. These are retrospective decisions. The replay used no live literature lookup. The specific policy revision and input checksums are in [inputs.json](inputs.json).

## Revised cohort

The replay selected **5,919 accession.versions from 4,474 taxids**. It retained 5,820 published accessions, added 99 and replaced the published unannotated chimpanzee assembly `GCA_000002175.2` with its annotated counterpart `GCF_000002175.1`. This adds 98 accessions and 20 taxids overall. The revised routes contain 1,137 downloaded annotations and 4,782 projected annotations.

| Outcome among eligible assembly levels | Accessions |
| --- | ---: |
| Selected for download | 5,919 |
| Represented by an annotated accession in an explicit GCA/GCF pair | 817 |
| Unannotated human excluded | 542 |
| Held by Genbargo (285 embargoed, 12 ambiguous) | 297 |
| Organelle only | 16 |
| Explicit assembly ignore list | 10 |
| Exact-version sequence report unavailable | 5 |
| **Total** | **7,606** |

Of the 83 `Complete Genome` accessions, 16 had only organellar sequences and seven had a selected annotated counterpart. The remaining 60 passed the dated embargo screen. These include the navel orangeworm `GCF_032362555.1`, 58 other nonhuman accessions and one annotated human assembly. The 59 nonhuman accessions represent 58 units when the two annotated members of an explicit *C. elegans* GenBank–RefSeq pair are counted together. The all-assembly cohort retains both annotated members.

The other 39 additions carry the literal `Chromosome` label. Thirty-six packages contained both GFF and protein sequences despite lacking a release date. Three had a release date and a GFF, but lacked protein sequences. The former enter the downloaded annotation route and the latter enter projection. All 39 passed the dated embargo screen.

Archived sequence reports established nuclear presence in 6,561 accessions. Exact-version NCBI reports provided the remaining 1,024 positive and 16 organelle-only classifications. Five historical chromosome-level accessions had no exact-version sequence report available in the NCBI lookup. All five were outside the published cohort and three had archived embargo holds. The ledger preserves those holds in `historical_embargo_status` even though the replay excluded these accessions during nuclear screening.

## Files

- [intake.tsv.gz](intake.tsv.gz) lists every accession.version with its taxid, BioSample, explicit paired accession, linked assemblies and haplotype relationships. It records the package and date evidence, the nuclear, representative, embargo and human-filter decisions, and both final and published membership. Each row represents one accession. The JSON array in `linked_assemblies` preserves all accession/type pairs when NCBI flattened them into multiple rows.
- [candidate_decisions.tsv.gz](candidate_decisions.tsv.gz) contains the 7,606 eligible assembly-level candidates, including each excluded accession and the decision that removed it. [screen.tsv.gz](screen.tsv.gz) gives the underlying nuclear decision and its source.
- [changes.tsv](changes.tsv) records accessions newly admitted, removed or replaced since the published cohort. Each row gives a reason and identifies the new representative when a pairing changes.
- [one_per_taxon.tsv.gz](one_per_taxon.tsv.gz) selects one member of the revised cohort per organism taxid. It prefers a downloaded annotation, then a RefSeq accession, then lexical accession.version. The all-assembly ledger retains the other individuals and haplotypes.

## Reproduce

Use the archived TSVs named in [inputs.json](inputs.json), the included screen and a [Genbargo checkout](https://github.com/conchoecia/genbargo/tree/4c616af1e36478cb096e6f3bcf6d2051617155df) at the recorded revision. The script verifies the source table hashes, the accession digest from the published workbook, and the Genbargo policy files before evaluating candidates. From the Chrombase repository root, set `ARCHIVE` to a directory containing the six archived TSVs and `GENBARGO` to the policy checkout.

```sh
V=validation/september_2025
python "$V/replay.py" "$ARCHIVE/33208_20250906_annotmarked.tsv" \
  "$V/screen.tsv.gz" "$GENBARGO/filter_assemblies.py" replay-output \
  --archived-catalog "$ARCHIVE/selected_genomes_33208_20250906.tsv" \
  --archived-policy "$ARCHIVE/annotated_chr_all_20250906.tsv" \
                    "$ARCHIVE/unannotated_chr_all_20250906.tsv" \
  --archived-selection "$ARCHIVE/annotated_chr_notembargoed_20250906.tsv" \
                       "$ARCHIVE/unannotated_chr_notembargoed_humanfilt_20250906.tsv"
```
