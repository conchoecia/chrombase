# Finding genome assemblies outside the main archives

Start with a **taxon, a project or a paper**. The goal is to identify a
specific nuclear assembly and its release, including the specimen and
haplotype where known. The [site log](SITES.md) covers mostly nonhuman
animals. A small [other eukaryotes](SITES.md#other-eukaryotes) section
illustrates additional search routes.

To repeat the survey and track changed releases, follow the
[weekly refresh and review workflow](WEEKLY.md).

- [Choose a starting point](#choose-a-starting-point)
- [Find repositories beyond this list](#find-repositories-beyond-this-list)
- [Check a deposit without downloading sequence](#check-a-deposit-without-downloading-sequence)
- [Work through a public object store](#work-through-a-public-object-store)
- [Resolve versions and duplicates](#resolve-versions-and-duplicates)
- [Count overlap and gaps](#count-overlap-and-gaps)
- [Prepare an authorized download](#prepare-an-authorized-download)
- [Update the log](#update-the-log)

## Choose a starting point

| Starting clue | First check | Follow-up |
|---|---|---|
| A species or synonym | [NCBI assembly metadata](https://www.ncbi.nlm.nih.gov/datasets/docs/v2/how-tos/genomes/get-genome-metadata/), [ENA](https://www.ebi.ac.uk/ena/browser/home), [GoaT](https://goat.genomehubs.org/) | Save taxon ID, strain, published spelling, accession **with version**, assembly name, sample and project. Check earlier versions too. |
| A consortium or specimen code | [Earth BioGenome Project networks](https://www.earthbiogenome.org/affiliated-project-networks), [Sanger assembly catalog](https://gap.cog.sanger.ac.uk/Tree_of_Life/), [ERGA](https://portal.erga-biodiversity.eu/data_portal) | Follow national partners, subprojects and the specimen ID. A target list may predate any assembly. |
| A regional archive | [GWH Animals](https://download.cncb.ac.cn/gwh/Animals/), [CNSA](SITES.md#site-cnsa), [K-BDS](SITES.md#site-kbds), [INDA](SITES.md#site-inda) | Look for the released assembly ID and its file manifest. Check whether the archive also supplied a record to INSDC. |
| A paper or DOI | [Europe PMC](https://europepmc.org/), [DataCite](https://support.datacite.org/docs/api-queries), [Crossref](https://www.crossref.org/documentation/retrieve-metadata/rest-api/) | Read the availability statement, supplement index, methods and cited dataset records. Check both the journal and institutional repositories. |
| A project with no assembly accession | [GenomeArk](SITES.md#site-genomeark), [DNA Zoo](SITES.md#site-dnazoo), [OceanOmics](SITES.md#site-oceanomics), [Threatened Species Initiative](SITES.md#site-tsi) | Inspect the species and specimen directories, manifests, dates, file roles and terms. Check the draft from which the project started. |
| A specialist database or a browser | [Marine invertebrates](SITES.md#marine-invertebrates), [other invertebrates](SITES.md#insects-and-other-invertebrates), [vertebrates](SITES.md#vertebrate-resources), [browser sources](SITES.md#browsers-and-mirrors) | Match the browser build to a named release. A viewer may lag behind a newer download. |

**Accessible starting points.** The [Echinobase release list](README.md#echinobase-assembly-directories)
links each public version directory. The [SIMRbase list](README.md#simrbase-project-pages-and-filenames)
gives text labels and filenames even when a project control is inaccessible.
For JGI, use the [six project identifiers and file labels](README.md#joint-genome-institute).
The [tab-separated log](sources.tsv) has plain URLs and one entry per row.
From the repository root, these searches work offline with Python 3.9 or later.

```sh
survey=validation/genome_sources
python3 "$survey/source_guide.py" find Echinobase
python3 "$survey/source_guide.py" find SIMRbase
python3 "$survey/source_guide.py" find salmon
```

The log records the evidence available at review time. A government catalog,
a laboratory portal and a browser can point to the same deposit. Even a
`files` entry can be restricted, staged offline or packaged with other data.
The [search log](searches.tsv) preserves selected queries and outcomes,
including checks that found no suitable file. These examples illustrate how
to repeat and extend the search. Coverage remains incomplete.

## Find repositories beyond this list

1. **Start narrow.** Search the accepted name, original binomial, synonyms,
   common name and specific assembly label separately. Repeat with the
   specimen code, strain, breed, geographic population, project ID and WGS
   prefix. Search a distinctive filename both with and without compression
   and masking suffixes.
2. **Search for the delivery mechanism.** Combine a name with
   `"chromosome-scale"`, `"chromosome-level"`, `"pseudochromosomes"`,
   `"genome assembly"`, `"haplotype"`, `"data availability"` or
   `"genome browser"`. Try `site:edu`, `site:ac.jp` or the institution named
   in the paper. Look for release pages, public directory indexes,
   supplemental tables and README files. A file extension by itself is weak
   evidence.
3. **Change languages.** Combine the Latin name with local terms.
   Examples used in this search include `基因组下载` and `组装`,
   `ゲノム` and `ダウンロード`, `유전체` and `다운로드`,
   `genomas de referencia`, and `montagem` and `genomas nucleares`.
   On the [NIES list](https://www.nies.go.jp/genome/en/genome_list.html),
   the Japanese label `FASTA形式ゲノムデータ` identifies genome data.
4. **Follow citations and directories.** Look for new database papers in
   the [Nucleic Acids Research Database Issue](https://academic.oup.com/nar/issue/54/D1).
   Check [Database Commons](https://ngdc.cncb.ac.cn/databasecommons/),
   [re3data](https://www.re3data.org/api/doc/), [FAIRsharing](https://fairsharing.org/)
   and [Dataverse installations](https://dataverse.org/installations).
   Record a domain together with its publication. Two resources called
   MolluscDB have [different](https://pmc.ncbi.nlm.nih.gov/articles/PMC8059625/)
   [publications](https://pmc.ncbi.nlm.nih.gov/articles/PMC11701707/) and sites.
5. **Look past the first result.** Start at the primary article, follow the
   data DOI, then inspect related versions and child records. Reverse the
   process from the repository's related publication field. Search for more
   datasets under the same DOI prefix, local archive, umbrella project or
   consortium. Prefixes can span institutions or content types.

### Discover hosts from saved metadata

These examples request one small page of public metadata each. Keep the
responses outside the repository. Read current API limits first. Use public
search interfaces if an endpoint requires authentication. Space successive
requests to a host by at least a couple of seconds during a manual review,
respect longer limits and stop on verification prompts.

```sh
survey=validation/genome_sources
work=$(mktemp -d)
curl --fail --silent --show-error --get https://api.datacite.org/dois \
  --data-urlencode 'resource-type-id=dataset' --data-urlencode 'page[size]=100' \
  --data-urlencode 'fields[dois]=doi,url,titles,publisher,clientId' \
  --data-urlencode 'query=titles.title:("genome assembly" OR "genome assemblies" OR "chromosome-level genome")' \
  --output "$work/datacite.json"
curl --fail --silent --show-error --get https://www.ebi.ac.uk/europepmc/webservices/rest/search \
  --data-urlencode 'format=json' --data-urlencode 'resultType=core' --data-urlencode 'pageSize=80' \
  --data-urlencode 'query=TITLE_ABS:("genome browser" OR "genome database") AND (invertebrate OR insect OR animal OR biodiversity OR marine) AND OPEN_ACCESS:Y' \
  --output "$work/papers.json"
python3 "$survey/source_guide.py" discover "$work/datacite.json" "$work/papers.json"
```

The tool prints **unreviewed hostnames and URL mention counts**. It reads
local files only. It drops DOI resolver hosts and hosts already used in the
site table, removes a leading `www.` and keeps institutional subdomains
distinct. Counts include repeated links. It does not resolve redirects,
assess ownership, establish novelty or filter for scientific relevance.
Review results privately. Never paste the output into the public log.
A familiar host can also gain a new project, bucket prefix or release.

| Saved JSON | Inspect | Where to go next |
|---|---|---|
| [DataCite datasets](https://support.datacite.org/docs/api-queries) | `data[].attributes.url` and URL-type related identifiers | Page with `links.next`. Search descriptions independently of titles. Drop the field filter for relationships, version history and rights. |
| [Europe PMC](https://europepmc.org/RestfulWebService) | URLs in `resultList.result[].abstractText` | Follow the next cursor and inspect available full text. Many database links appear only in the body or supplement. |
| [OpenAlex](https://help.openalex.org/api/authentication/) | `results[].locations[].landing_page_url` | Check multiple locations per work. Follow current access and rate guidance. |
| [Crossref](https://www.crossref.org/documentation/retrieve-metadata/rest-api/) | `message.items[].URL` and primary resource URLs | A DOI resolver may be the only URL. Check relations and resolve the DOI separately. |

The sample [API and web queries](searches.tsv) include the full metadata
request where practical. A web-search row gives the query and the reviewed
destination. `site_ids` joins to `site_id` in [sources.tsv](sources.tsv).
The first ID names the starting point. Space-separated additional IDs show
associated routes to check.

**Worked example.** An [Australian catalog entry](https://researchdata.edu.au/new-chromosome-scale-hydrophis-elapidae/2824338)
led to an [Adelaide deposit](https://doi.org/10.25909/23557194.v1).
The [article metadata](https://api.figshare.com/v2/articles/23557194)
lists a shared archive. Keep it as a single container until there is
evidence for its members. In the other direction, a search for genome
databases led to [ShEnrich](https://pmc.ncbi.nlm.nih.gov/articles/PMC13721321/).
The methods identify RefSeq inputs. Follow those accessions before treating
the site as a source of additional shrimp assemblies.

## Check a deposit without downloading sequence

Look for a **versioned file list**. Save the landing page, record ID, version,
date, title, taxon, reported level and its evidence. Record each file's role,
name, stable link or ID, byte count, checksum and access flag. Save the terms
or policy page even if rights remain unclear. Never copy signed links, cookies
or request headers into a record.

### Public metadata and download controls

| Repository | How to list files | What the check established |
|---|---|---|
| [Figshare](https://docs.figshare.com/) and institutional portals | Inspect `/v2/articles/{id}/versions`, then `/v2/articles/{id}/versions/{version}`. Read `files[]`, including `id`, `name`, `size`, `downloadUrl` and both MD5 fields. | [Version 1 of article 29928035](https://api.figshare.com/v2/articles/29928035/versions/1) lists `Epse.Chr.fasta` and an annotation. [Article 14151677](https://api.figshare.com/v2/articles/14151677) lists a spreadsheet. A promising title alone is insufficient. |
| [Dryad](https://datadryad.org/api/v2/docs/) | Start at the [encoded dataset DOI](https://datadryad.org/api/v2/datasets/10.5061%2Fdryad.wdbrv15t8). Follow `_links.stash:version.href`, then `_links.stash:files.href` and each `_links.next.href`, resolving relative links at Dryad. | File metadata was public. The second page contains `Otau3.fasta.gz`. Dryad [announced sign-in for downloads](https://blog.datadryad.org/2026/12/11/bots-force-dryad-to-require-log-in-to-download-open-data/) on 11 December 2026. Check the current notice before requesting data. |
| [Zenodo](https://developers.zenodo.org/) | Resolve the version DOI, inspect the record's Files section or `/api/records/{id}`. Check `files[].key`, `size`, `checksum` and `links`. | [A versioned record](https://zenodo.org/records/4708442) illustrates the landing page. Record the digest algorithm. If an API call fails, check the public page and mark the API unresolved. |
| [Dataverse installations](https://guides.dataverse.org/en/latest/api/native-api.html) | Use the host's `/api/datasets/:persistentId/?persistentId=doi:…`. Check the version and `data.latestVersion.files[]`, including `restricted` and `dataFile`. | Compare the [Harvard record](https://dataverse.harvard.edu/api/datasets/:persistentId/?persistentId=doi:10.7910/DVN/TTKBFU) and [Milan record](https://dataverse.unimi.it/api/datasets/:persistentId/?persistentId=doi:10.13130/RD_UNIMI/IDALZG). Graphs, alignments and variants require different handling from a linear assembly. |
| [JGI](https://files.jgi.doe.gov/search/?api_version=2&q=Metazoa&x=50) | Search by organism, project and IMG taxon ID. Inspect the analysis file list and compare with project matches. | The [six draft genomes](README.md#joint-genome-institute) had anonymous file metadata. Check the [download service](https://files-download.jgi.doe.gov/apidoc/) separately. `PURGED` indicates a restoration step. |
| [USGS ScienceBase](https://www.sciencebase.gov/catalog/item/5ef6a50082ced62aaae8f2fa) | Follow child items and inspect `?format=json` for file names, descriptions and external distribution links. | A [child record](https://www.sciencebase.gov/catalog/item/5f3abc4c82ce8df5b6c4079a?format=json) can be more specific than the study landing page. |
| [Bioplatforms Australia](https://data.bioplatforms.com/) | Read the [CKAN package](https://data.bioplatforms.com/api/3/action/package_show?id=bpa-tsi-genome-assembly-779542-v1) and inspect `result.resources[]` alongside the specimen, assembly method, permissions and release date. | This penguin record distinguishes primary and secondary assemblies from QC archives. Check transfer permissions separately. |

When a site renders its public list in a browser, try its text view, release
directory, public catalog or documented search service. In Chrome, the Network
panel can clarify which public metadata response backs a search. Keep only
the published record identifiers. Stop at any login, human verification,
paywall or restricted resource. Omit sensitive information from notes and
avoid saving browser sessions or network traces.

### Separate assemblies from lookalikes

- Look for genomic DNA, nuclear assembly, pseudomolecules, scaffolds or contigs.
  Confirm the project, version, specimen and haplotype in the description. A
  `.fa` file can contain proteins, mRNA, individual genes or organelles.
- Keep primary, alternate, haplotype 1, haplotype 2, sex-specific and population
  assemblies separate. Track masked copies, subsets and reheaders as potential
  derivatives. Keep an archive as one container until its members are known.
- For a [JBrowse installation](https://jbrowse.org/jb2/docs/config_guides/file_types/)
  distinguish a reference sequence adapter from feature tracks. For a
  [UCSC assembly hub](https://genome.ucsc.edu/goldenPath/help/assemblyHubHelp.html)
  read the hub descriptor, genome list and `twoBitPath`. An index, a track
  and a twoBit reference are each different from a released assembly FASTA.
  Check the [cricket portal](https://gbimaculatusgenome.bio.edu.pl/) for an
  example where the build version matters.
- Record sizes in separate columns for bases, rounded megabases and bytes.
  A file listed as plain text with fewer bytes than reported bases merits
  investigation. Compare the [ladybird file](https://api.figshare.com/v2/articles/28058054/versions/1)
  with [the paper](https://doi.org/10.1038/s41597-025-04882-4).
  Leave the assembly length blank until the conflict is resolved.

## Work through a public object store

Start at the provider's published registry page or data guide. Use only a
documented public endpoint and scope. For [S3 ListObjectsV2](https://docs.aws.amazon.com/AmazonS3/latest/API/API_ListObjectsV2.html)
read `CommonPrefixes` with a slash delimiter to navigate one level at a time.
For example, inspect the [brown thornbill prefix](https://threatenedspecies.s3.amazonaws.com/?list-type=2&prefix=Acanthiza_pusilla%2F&max-keys=200&delimiter=%2F).
Check `Contents`, exact key, case and size. If `IsTruncated` is true, pass
the returned `NextContinuationToken` as `continuation-token` with the same
prefix. Exclude empty objects. A denied listing leaves access unresolved.
An [S3 ETag can differ from an MD5](https://docs.aws.amazon.com/AmazonS3/latest/userguide/checking-object-integrity-upload.html).

### OceanOmics example

The [registry](https://registry.opendata.aws/oceanomics/) lists CC BY 4.0.
Check the [provider guide](https://github.com/Minderoo-OceanOmics-Centre-UWA/OceanOmics-OpenData/blob/master/aws-public-data.md)
and bucket data use and sharing policy. Look under `species/`, then the
species, sample and `assembly_curated/`. The [inventory](oceanomics.tsv)
links the exact listing and statistics for each release when available.

- 161 FASTA object names included one empty object
  (`fLutFuv1.hap2.cur.20230525.fasta.gz`). Seven pairs shared a stem with
  plain and gzip suffixes. Both URLs and sizes are kept on the same row.
  File identity has not been established.
- The result is **153 dated haplotype entries**, covering 76 specimens and
  75 species. Keep `file_stamp` as part of the name. It need not be a
  release date. A curated directory alone does not establish chromosome level.
- 150 entries had a matching `.gfastats.txt` report. The reader checks that
  total scaffold length equals total contig length plus scaffold gaps.
  It keeps scaffold count and scaffold N50. A report for a different date
  or haplotype cannot fill an empty cell.

To reproduce, run from the repository root. The optional project comparison
uses the public [Ocean Genomes BioProject](https://www.ncbi.nlm.nih.gov/bioproject/PRJNA1046164).
If its report spans multiple pages, follow `next_page_token` with the same
query and `page_token` and supply all pages in order after `--project-report`.

```sh
survey=validation/genome_sources
work=$(mktemp -d)
curl --fail --silent --show-error \
  'https://api.ncbi.nlm.nih.gov/datasets/v2/genome/bioproject/PRJNA1046164/dataset_report?page_size=1000' \
  --output "$work/project.json"
python3 "$survey/oceanomics.py" --collect "$work/ocean" \
  --project-report "$work/project.json" > "$work/oceanomics.tsv"
```

`--collect` requires a new snapshot directory. It requests only public
listings and size-limited text statistics, waiting at least two seconds
between requests. Repeating the command without `--collect` reads the
snapshot offline. Without `--project-report` it emits the inventory alone.

Compare **within the exact species name**. In this snapshot, 15 entries
share an assembly name with a project record and 108 share an exact base
count. The two sets overlap. For 13 entries the same accession supports both
observations. Two `sGalGal3` haplotypes match names but disagree on length.
`archive_details` gives the archive levels and lengths. These comparisons
are leads to check against the project, separate from source declarations
and from the Chrombase duplicate check.

## Resolve versions and duplicates

### Check named accessions in the public archive

[Archive links](archive_links.tsv) joins versioned references in
[portal records](portal_records.tsv) and [assembly files](assembly_files.tsv)
to [NCBI assembly reports](https://www.ncbi.nlm.nih.gov/datasets/docs/v2/how-tos/genomes/get-genome-metadata/).
Use `catalog_id` and `accession` together. A record can cite several assemblies.
The NextGen sheep and goat records provide [examples of different BioSample identifiers](README.md#other-specialist-portals)
in a source README and an assembly report.
All report URLs request [all assembly versions](https://www.ncbi.nlm.nih.gov/datasets/docs/v2/openapi3/openapi3.docs.yaml).
Review [version status](https://www.ncbi.nlm.nih.gov/datasets/docs/v2/data-processing/policies-annotation/genome-processing/version-status/)
before using previous or suppressed entries. The archive columns include
the release date, BioProject, BioSample, paired accession and, when supplied,
`archive_chromosomes` from `assembly_stats.total_number_of_chromosomes`.
Check the sequence report for organelles, unplaced scaffolds, alternate loci
and chromosome naming before treating that count as a nuclear karyotype.

| Basis | Links | Interpretation |
|---|---:|---|
| `cited` | 2,869 | A versioned assembly ID appears in the source row's `insdc_mentions`. Verify whether it describes this release, a parent draft or a comparison. |
| `same label` | 4 | A curated lead matches the organism and assembly name literally. Check the specimen, version and contents. |
| `candidate` | 12 | The organism, file label or release history suggests an archive record. Resolve aliases before using its attributes. |

The 2,885 links refer to 2,814 distinct versioned accessions. The public
reports returned 2,646 current, 147 previous and 20 suppressed accessions.
The remaining reference, `GCA_000184785.3` for *Apis florea* (InsectBase
`IBG_00081`), was absent. Check the [all-version species report](https://api.ncbi.nlm.nih.gov/datasets/v2/genome/taxon/Apis%20florea/dataset_report?filters.assembly_version=all_assemblies&page_size=200)
and [ENA](https://www.ebi.ac.uk/ena/browser/api/summary/GCA_000184785.3).
Keep `GCA` and `GCF` distinct. For example, `GCA_000184785.2` and
`GCF_000184785.3` cannot silently replace the cited accession.

Compare the labels as well as the accessions. The columns `name_check`,
`taxid_check` and `length_check` are literal comparisons. Blank means at least
one value was missing. Of 2,884 links with reports, 156 have different
organism labels. Among the 2,814 with both taxon IDs, 59 IDs differ. These
can reflect taxonomic revisions, ranks or a conflicting assignment. Inspect
them at species rank. All 652 LepBase entries match the exact archive length,
including two with different taxon IDs. For example, compare the portal
label *Zygaena loti* with the [assembly report for GCA_964264925.1](https://www.ncbi.nlm.nih.gov/datasets/genome/GCA_964264925.1/).
Keep both labels until the identification is resolved.

To repeat the join, generate one list of metadata queries from the current
tables and save each response in a new directory. Stop on a failed request.
The script reads local data only. Recheck every missing report separately.

```sh
survey=validation/genome_sources
work=$(mktemp -d)
(
  set -e
  mkdir "$work/reports"
  python3 "$survey/archive_links.py" --urls > "$work/queries.txt"
  i=0
  while IFS= read -r url; do
    i=$((i + 1))
    curl --fail --silent --show-error --output "$work/reports/$i.json" "$url"
    sleep 2
  done < "$work/queries.txt"
  python3 "$survey/archive_links.py" "$work"/reports/*.json > "$work/archive_links.tsv"
)
```

### Follow up when an accession is missing

The [taxon reports](taxon_reports.tsv) give public alternatives to investigate.
The query set comes from the three inventories of [portal records](portal_records.tsv),
[assembly files](assembly_files.tsv) and [CoralDB files](coraldb.tsv). Exclude
rows with any returned archive link, including curated leads. Take distinct
two-word scientific names from the remaining rows. Treat the four unresolved
labels outside this pattern separately. OceanOmics has its own project check.

The 257 queries cover 345 rows. Of those queries, 203 returned a current
assembly under the exact name, four returned reports without a current exact
name and 50 returned an empty JSON object. The script keeps empty responses
visible. `all_versions_returned` counts all reports, including previous
versions and records under other names. `current_same_name_accessions` lists
only current, identically labelled records. It can include both members of
a GenBank and RefSeq pair. `other_current_names` can include subspecies
and names that require independent taxonomic review.

**An empty result needs a second search.** For example, the spelling
*Tripedalia maipoensis* in the [CUHK deposit](https://doi.org/10.48668/QSFWRO)
returned no reports. The [CUHK_Tmai_v1 assembly report](https://www.ncbi.nlm.nih.gov/datasets/genome/GCA_056149205.1/)
uses *Tripedalia sp. m YS-2022*. Search the taxon ID, sample, project,
assembly label and older names before inferring a gap. The archive entry
alone does not establish which of the deposit's releases it corresponds to.

To repeat the queries, use a fresh directory. Inspect failed or paginated
responses manually. The offline reader rejects partial pages. The requests
are independent of any local Chrombase listing.

```sh
survey=validation/genome_sources
work=$(mktemp -d)
(
  set -e
  mkdir "$work/taxa"
  python3 "$survey/taxon_reports.py" --urls > "$work/species.tsv"
  while IFS="$(printf '\t')" read -r filename url; do
    curl --fail --silent --show-error --output "$work/taxa/$filename" "$url"
    sleep 2
  done < "$work/species.tsv"
  python3 "$survey/taxon_reports.py" "$work/taxa" > "$work/taxon_reports.tsv"
)
```

### Start with a deposited file and find the paper

A public file listing can lack an assembly accession even when a paper
identifies the build. Keep the exact dataset DOI, version, file ID, name,
size and any published checksum before looking for the paper.

1. Look up the dataset DOI in [OpenAlex](https://help.openalex.org/api/get-single-entities/).
   Try the DOI of the specific version and the dataset's base DOI separately
   if the repository publishes both. Save both identifiers and their
   relationship. A citation of the base DOI can refer to an older file.
2. For each matching OpenAlex work, take the work ID beginning with `W`.
   Use the [works filter](https://help.openalex.org/api/filtering/)
   `filter=cites:W…` to find articles that refer to it. Check
   `referenced_works` for the actual dataset ID. Follow the service's current
   access and rate limits. If the dataset is missing, search for the
   scientific name, strain, isolate and build name in article titles.
3. Look up the article DOI in [Crossref](https://www.crossref.org/documentation/retrieve-metadata/rest-api/).
   Inspect its references, any correction and the publisher's data records.
   For an unedited article the linked PDF may contain the only data statement.
   Check accession suffixes against the printed text. A PDF reader can append
   a superscript citation number to a version number.
4. Record the role of each accession. Check the BioSample, WGS series,
   assembly report and chromosome assignments together. Articles often list
   a guide assembly, raw reads and alternate haplotypes alongside the product.
   If the paper cites another deposit, compare both file lists. A shared
   species, study or project alone leaves the selected object unresolved.
5. Keep the study-supported version separate from evidence about the
   [file's actual sequences](CONTIGS.md). Record any differences in annotation,
   organelles or unplaced contigs. Preserve unresolved versions and cite
   the primary source in the [weekly review](WEEKLY.md#resolve-a-group).

### Compare with a local NCBI listing

Run the [four-table comparison](README.md#discovery-and-local-comparison)
using the current taxonomy and a dated NCBI listing. Keep local results
separate from these public tables. Use [Chrombase's duplicate rules](../../docs/external-genomes.md#the-duplicate-check).

1. Resolve to species. Check spelling changes, strain names, names shared by
   several taxa, and records resolved only to genus. Keep the source label.
2. For the same species check declared identifiers first. An umbrella
   BioProject can include several specimens. Keep inferred archive links
   out of `insdc_mentions` and inspect a declared match before reuse.
3. Compare chromosome lengths where available (within 0.5% each), then
   total bases (within 0.05%). A similar total is only probable evidence.
   Never substitute file bytes, scaffold N50 or rounded Mb for total bases.
4. A match below chromosome level can represent a draft that was later
   scaffolded. Review `upgrades_ncbi` and `derived_from`. Retain evidence for
   alternative haplotypes, second assemblies and superseded releases.
5. Before reporting a gap, confirm the claimed chromosome scale and assembly
   identity. Check sample, sex, ploidy, contig and chromosome counts, linked
   deposits, version history and the publication. A missing identifier or
   incomplete file list leaves the comparison open.

## Count overlap and gaps

Choose a taxon, a date and an assembly level before counting. Report the
number of sources with eligible records separately from the number of
sites searched. A search route, a file, an assembly and a species each
answer a different question.

1. **Count current NCBI assemblies.** Keep one row per versioned accession
   with [current status](https://www.ncbi.nlm.nih.gov/datasets/docs/v2/data-processing/policies-annotation/genome-processing/version-status/).
   Keep previous and suppressed versions in a separate lookup for older
   portal links. For a chromosome-scale comparison, include Chromosome
   and Complete Genome. State any taxon or size exclusions on each side.
2. **Combine explicit archive pairs.** Use the paired accession in the
   [NCBI assembly report](https://www.ncbi.nlm.nih.gov/datasets/docs/v2/reference-docs/data-reports/genome-assembly/).
   When both selected records point to one another, count that GenBank
   and RefSeq pair once. Count a lone in-scope member once. Review
   nonreciprocal links and conflicting taxon labels. Matching digits in
   accessions are insufficient. Pairing identifies an archive relationship
   and does not guarantee identical sequences.
3. **Group repeated releases.** Filter the external records by their own
   level evidence. Keep ungraded leads separate. Merge listings with a
   shared versioned assembly identifier, a verified file checksum or
   documented evidence of the same release and haplotype. Keep member
   IDs and the reason for each merge. Keep different releases, specimens
   and haplotypes separate. A project or matching total length alone is
   insufficient to merge records.
4. **Assign one outcome per external group.** Separate matches to current
   accessions from broader identifier matches, chromosome-length matches
   and probable total-length matches. For candidates distinguish a species
   with no current NCBI assembly from one with only a scaffold or contig
   assembly. Keep unresolved builds of represented species and conflicting
   labels in a review queue.

Check that matches, candidates and unresolved groups sum to the grouped
external inventory. Several external groups can point to one NCBI assembly.
Subtracting matched external groups from the NCBI total would then
undercount the assemblies seen only at NCBI.

To measure **species coverage**, resolve labels to species taxon IDs,
review accession conflicts and set aside unresolved labels. Form separate
sets of eligible NCBI and external IDs. Report their intersection and each
set difference. Repeat the comparison at all stated levels separately.
An external chromosome-scale assembly can fill a gap even if NCBI holds
its draft. Never add the two comparisons together.

## Check rights for the selected deposit

When the source leaves the licence blank, look up the **dataset DOI**,
including its version suffix. Keep it separate from the paper DOI.
For a DOI registered with DataCite, set `SOURCE_DOI` to the identifier
without the resolver URL and request only the relevant fields.

```sh
curl -fsSG 'https://api.datacite.org/dois' \
  --data-urlencode "query=doi:(\"$SOURCE_DOI\")" \
  --data-urlencode 'fields[dois]=doi,url,version,state,rightsList'
```

Compare the returned DOI to the selected one, ignoring case. Keep every
[DataCite rights statement](https://datacite-metadata-schema.readthedocs.io/en/4.6/properties/rights/),
its identifier, link and lookup date beside the provider's own terms.
Record empty fields as unknown. If a statement refers to custom terms,
inspect that dataset version and any restrictions on the selected file.
A public metadata record or an open access label alone gives no assurance
that a particular file is downloadable or licensed for redistribution.

For figshare, check `GET /v2/articles/{id}/versions/{version}` in the
[public API](https://docs.figshare.com/). Match the selected file ID,
name and size, and keep the article's embargo and confidentiality fields.
Distinguish a depositor's `supplied_md5` from the provider's
`computed_md5`. When only the supplied value exists, preserve that
qualification in any [checksum comparison](CONTIGS.md#check-a-published-file-checksum).

## Prepare an authorized download

The survey stops at metadata. For a later transfer, first check the **record's
own terms**, attribution, embargo, access decision, permitted reuse and any
community or sample restrictions. Record the decision and review date.
A public filename, a paper licence or a site's software licence alone cannot
clear the assembly for redistribution.

1. Pin the release and retain the landing URL, stable file ID, exact name,
   byte count and published checksum with algorithm. For a staged or
   controlled transfer use the provider's documented access process.
2. For an approved public transfer, follow the record's download link for
   that exact file. For Figshare use its `downloadUrl`. For Dataverse select
   the original file by `dataFile.id`. For Zenodo use the version's file link.
   For object stores use the exact published key. Refresh temporary links
   at the source and keep them out of logs.
3. Save into a fresh directory. Compare sizes and the repository digest
   against the original bytes **before** decompression. Use `sha256sum`
   or `md5sum` according to the manifest. Keep a new SHA-256 if none was
   supplied and label it as locally computed. Quarantine mismatches.
4. Check the contents before naming the assembly. Confirm sequence roles,
   lengths, level, release, annotation coordinate system and exclusions.
   Repeat the duplicate comparison with stronger evidence. Keep raw data,
   credentials and run outputs outside the public survey.

## Update the log

- Review the source owner, scientific relevance and destination before
  publishing any link. Omit unrelated, unsuitable, private and personal
  material entirely. If a service retired, cite a suitable institutional
  notice or publication. Keep a missing release distinct from an access error.
- Edit [sources.tsv](sources.tsv) first. Give each route a stable `site_id`,
  one public entry URL, a topic, scope, role, evidence category, review date,
  finding, search instructions, retrieval steps and terms. Include a direct
  `evidence_url` and the policy URL where known. State which check failed or
  remains untested. Use the [legend](SITES.md#how-to-read-an-entry).
- Add repeatable examples to [searches.tsv](searches.tsv). Store the method,
  query or prefix, public entry URL, space-separated site IDs, outcome and
  next check. Use the first site's name in `source`. Include checks that
  turned up only reads, annotations, references, graphs or a closed service.
- Update inventory rows only with traceable evidence. Keep uncertain fields
  empty. Refresh counts and examples here and in the [inventory guide](README.md).
  Keep raw responses local. Recheck changing terms, moved hosts and expiring
  services before the next survey or transfer. Respect provider rate limits,
  wait at least two seconds between page requests and stop on a challenge.

From the repository root, regenerate the readable log and run offline tests.

```sh
python3 validation/genome_sources/source_guide.py render
python3 validation/genome_sources/source_guide.py render --check
python3 -m pytest -q tests/test_genome_source_survey.py
```
