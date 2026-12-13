# Animal genome sources for review

Public metadata, December 2026. Start with [assembly files](assembly_files.tsv) for
individual genomes and [deposit leads](deposit_leads.tsv) to extend the search.
The counts below refer to listings. A species can have multiple assemblies,
populations, haplotypes, release versions or copies in different archives.

| Table | Rows | What one row represents |
|---|---:|---|
| [assembly_files.tsv](assembly_files.tsv) | 68 | One genome file or single-species archive with a repository checksum |
| [portal_records.tsv](portal_records.tsv) | 3,062 | An assembly, browser entry or historical species lead from 14 portals |
| [coraldb.tsv](coraldb.tsv) | 88 | One host genome file from the CoralDB index |
| [deposit_leads.tsv](deposit_leads.tsv) | 44 | A species mentioned in a deposit requiring file or access checks |
| [sources.tsv](sources.tsv) | 85 | A starting URL for a repository, program, portal or discovery service |

**No genome sequences were downloaded.** File names, sizes and checksums come
from public metadata. A link can require sign-in or access approval. Verify the
release, licence, embargo and [Chrombase intake rules](../../docs/external-genomes.md)
before selecting anything for a build. Each deposit retains its own terms.

## Where to look first

- **Zenodo** has separately named chromosome-scale haplotypes for the
  [Arctic tadpole shrimp](https://doi.org/10.5281/zenodo.19852443),
  [northern dragonhead sap beetle](https://doi.org/10.5281/zenodo.23765747),
  [map puffer](https://doi.org/10.5281/zenodo.24884583) and
  [Scolopsis ghanam](https://doi.org/10.5281/zenodo.24966241).
  Preserve both haplotypes. The beetle deposit also includes bacterial genomes.
  Only the host files appear here.
- **Dryad** has [six population assemblies of livebearing fishes](https://doi.org/10.5061/dryad.bg79cnpnh)
  and [primary and alternate spotted turtle assemblies](https://doi.org/10.5061/dryad.p5hqbzm3f).
  Check the scaffolding method and the level of each alternate assembly.
- **CUHK Research Data Repository** exposes genome and annotation files through
  [Dataverse search](https://researchdata.cuhk.edu.hk/api/search?q=genome&type=dataset&per_page=100).
  Examples include [two clam species](https://doi.org/10.48668/K02KJ7),
  [box jellyfish](https://doi.org/10.48668/QSFWRO) and
  [millipede sex and haplotype assemblies](https://doi.org/10.48668/LWA9UV).
  Version and taxon checks matter. Compare the jellyfish name with
  [CUHK_Tmai_v1](https://www.ncbi.nlm.nih.gov/datasets/genome/GCA_056149205.1/).
  The two versions in the deposit need separate review.
- **CaltechDATA** describes [Dalotia v3](https://doi.org/10.22002/62xxb-mak64)
  as chromosome-resolved. Compare its sequence names and lengths with
  [Caltech_Dcor_3.1](https://www.ncbi.nlm.nih.gov/datasets/genome/GCA_025399875.3/)
  before claiming a different assembly.
- **Edmond** and **Borealis** also use Dataverse. See the
  [Iberian ribbed newt](https://doi.org/10.17617/3.90C1ND),
  [wormlion](https://doi.org/10.17617/3.OIWJ5Z) and
  [female Poecilia picta](https://doi.org/10.5683/SP3/G2QPWI).
  File names alone do not establish chromosome scale.
- **ScienceDB** has leads for spiders, beetles, fish and crabs. Use the DOIs
  in the leads table to distinguish actual host assemblies from reads,
  annotations and related species mentioned in abstracts.
- **Aotearoa Genomic Data Repository (AGDR)** lists assemblies including
  [hihi](https://doi.org/10.57748/zd00-d451) and the
  [hourglass dolphin](https://doi.org/10.57748/f3j0-pp92).
  Follow the [access process](https://www.genomics-aotearoa.org.nz/data)
  and any kaitiaki conditions. The [CSIRO great desert skink record](https://doi.org/10.25919/jqsd-9888)
  has an Indigenous data governance statement. Keep both sources under manual review.

### Deposits found by searching descriptions

- [Dryad's marine ragworm dataset](https://doi.org/10.5061/dryad.w9ghx3g4z)
  pairs a full *Hediste diversicolor* assembly with a GTF and a masked
  submission copy with a GFF. Count the two files as one build. Check the
  submission status using the identifiers in the deposit. The SAMN identifier
  is a BioSample.
- [Oryzias celebensis](https://doi.org/10.5061/dryad.280gb5mwf) has a
  linkage map with 18 groups. The [akame](https://doi.org/10.5061/dryad.m37pvmdb6)
  and [two annual killifishes](https://doi.org/10.5061/dryad.6djh9w19n)
  used other species to order scaffolds. Flag these for reference bias in
  comparative studies. The [dung beetle dataset](https://doi.org/10.5061/dryad.wdbrv15t8)
  lists three assemblies and their annotations. Check both file-list pages.
- [Two Drosophila assemblies](https://doi.org/10.5281/zenodo.10635471)
  have separate archives for all regions and the chromosome subset. Only
  the all-region archives appear in the table. The archive contents were
  not inspected. The [Aphis spiraecola deposit](https://doi.org/10.5281/zenodo.25029716)
  supplies a genome and a gene annotation under the label `y1`.
- The [Aphidinae collection](https://doi.org/10.5281/zenodo.5908005)
  identifies eight chromosome-scale assemblies in its sampling spreadsheet.
  Compare the versions with BIPAA. The [Adelaide sea snake deposit](https://doi.org/10.25909/23557194.v1)
  also groups species in one archive. The [paper](https://doi.org/10.1186/s12915-023-01772-2)
  reports three chromosome-scale assemblies. Check the WGS links and the
  contents of the shared archive before selecting a species.

### Two examples of duplicate evidence

The [CUHK spoonbill file](https://doi.org/10.48668/CNJO8X) and
[Figshare file](https://api.figshare.com/v2/articles/25532389) both list
`Platalea_minor_genomic.fna.gz` with MD5 `e9918c7ee555081d022f2931e367e067`.
Count the file once. The [Chinese pomfret deposit](https://doi.org/10.5281/zenodo.24847224)
explicitly identifies its FASTA as the same one deposited at NCBI. Check the
cited BioProject and WGS accession even if a local listing has no hit.

## Joint Genome Institute

The [JGI Data Portal](https://data.jgi.doe.gov/) provides a public
[file metadata search](https://files.jgi.doe.gov/search/?api_version=2&q=Metazoa&x=50).
The term `Metazoa` returned 14 groups. Six animal genomes each appeared under
an analysis and a project. The two other hits were unrelated to animal nuclear
assemblies. Combine the two views by IMG taxon identifier. The analysis view
lists the genomic `.fna` and `.gff`. Exclude `.genes.fna` and `.intergenic.fna`.

| Animal | IMG taxon ID | Genome filename |
|---|---:|---|
| Amphimedon queenslandica | 2507525020 | 2507525020.fna |
| Ciona intestinalis | 2507525001 | 2507525001.fna |
| Daphnia pulex Log50 | 2507525021 | 2507525021.fna |
| Helobdella robusta | 2507525026 | 2507525026.fna |
| Lottia gigantea | 2507525032 | 2507525032.fna |
| Xenopus tropicalis | 2507525015 | 2507525015.fna |

All six records say **Draft Assembly** and mark usage unrestricted.
The file status `PURGED` means the file is on tape and needs restoration.
Use the [API tutorial](https://sites.google.com/lbl.gov/data-portal-help/home/tips_tutorials/api-tutorial)
and [data policy](https://jgi.doe.gov/data-policy-support/data-policy).
No sign-in, file restoration or download was attempted. The metadata URL in
each row requests the IMG taxon directly through the [search API](https://files.jgi.doe.gov/apidoc/).

**Recommendation** — Keep JGI as a manual source for older assemblies.
This keyword search does not enumerate every JGI animal project. For instance,
the legacy [Nematostella project](https://genome.jgi.doe.gov/portal/Nemsis_FD/Nemsis_FD.info.html)
does not appear in those six. The [Parhyale page](https://genome.jgi.doe.gov/portal/parha/parha.info.html)
reports EST libraries. A project or host name can also turn up reads or
microbial assemblies. None of those alone establishes a chromosome-level genome.

## Nine specialist portals

- **OIST, 50 records.** The [indexed gallery](https://marinegenomics.oist.jp/gallery)
  and [coral paper](https://doi.org/10.1093/dnares/dsaf017) identify
  *Acropora digitifera* 3.2 Ref and Alt and *Acropora tenuis* 2.2 Ref and Alt.
  Each haplotype has 14 chromosomes. These are two phased pairs. The live site
  returned HTTP 503. Verify current file locations and terms with OIST.
- **InsectBase, 2,221 records.** Use the [organism API](http://v2.insect-genome.com/api/organisms/)
  and the [chromosome filter](http://v2.insect-genome.com/api/organisms/?genomeLevel=Chromosome).
  The filter lists 947 chromosome entries. Four more are labelled Complete Genome.
  Sequence counts can include unplaced scaffolds. File buttons require separate
  verification. [InsectBase 2.0](https://doi.org/10.1093/nar/gkab1090) links
  [CC BY-NC 4.0](https://creativecommons.org/licenses/by-nc/4.0/).
  Trace records to original deposits, especially [Aldrichina](https://doi.org/10.5524/100673),
  [Triatoma](https://doi.org/10.5524/100614) and [Kallima](https://doi.org/10.5061/dryad.8w9ghx3gt).
  The last two have size discrepancies.
- **LepBase, 652 records.** The [GenomeHubs index](https://www.lepbase.org/sources)
  cites INSDC. Query the [API](https://www.lepbase.org/help/api) for
  `tax_tree(Lepidoptera)`, result `assembly`, taxonomy `ncbi`. Use the returned
  accessions. Historical non-INSDC releases need a separate manifest.
- **reefgenomics, 32 records.** The [HTTP sitemap](http://reefgenomics.org/sitemap.html)
  links to project pages. There are 21 genome links and three fragment sets.
  Three Aiptasia strains had browser entries only. Five anemone projects
  share a page requiring authentication. Check terms project by project.
- **[Echinobase, 13 records](#echinobase-assembly-directories).** The [public Genomics directory](https://download.echinobase.org/echinobase/Genomics/)
  lists genome and annotation files directly. The main site required
  verification. Use [assembly notes](https://wiki.echinobase.org/echinowiki/index.php/Genome_Assemblies)
  and keep naming variants of the same sequences together.
- **ANISEED, 14 historical species leads.** The site was under maintenance.
  See the [2017](https://pmc.ncbi.nlm.nih.gov/articles/PMC5753386/) and
  [2019](https://doi.org/10.1093/nar/gkz955) descriptions. Confirm current builds
  and data permissions before use.
- **[SIMRbase, eight records](#simrbase-project-pages-and-filenames).** The [current site](https://simrbase.stowers.org/)
  requested verification. Indexed [Stowers pages](https://genomes.stowers.org/)
  give filenames for lampreys, sea anemones and killifish. Confirm the live
  links, [site terms](https://www.stowers.org/disclosures?tab=terms-of-use)
  and any project embargo.
- **PlanMine, seven records.** [Version 4](https://planmine-v4.mpinat.mpg.de/planmine/aspect.do?name=Genomes)
  links four haplotypes to NCBI and lists a legacy FASTA.
  [Version 3](https://planmine.mpinat.mpg.de/planmine/aspect.do?name=Genomes)
  adds two older releases. Check [gene predictions](https://planmine-v4.mpinat.mpg.de/planmine/aspect.do?name=Gene%20Predictions)
  separately.
- **Stowers bats, 50 browser records.** The older URL returned 404. The
  [indexed browser list](https://genomes.stowers.org/bats/data) and
  [Extended Data Table 2](https://doi.org/10.1038/s41559-024-02485-7)
  support tracing assembly sources. Treat nucleotide links as gene-model
  products unless a whole genome is confirmed.

### Echinobase assembly directories

Each link opens a version directory containing the genome and annotation files.
The archive includes Pmin1.0 and Spur4.2 in addition to the versions shown on
the [main download list](https://www.echinobase.org/echinobase/static-echinobase/ftpDatafiles.jsp).
Check the [release conditions](https://wiki.echinobase.org/echinowiki/index.php/Genome_Assemblies)
before reuse. A site-wide redistribution licence could not be confirmed.

- [Acanthaster planci, Aplan1.0](https://download.echinobase.org/echinobase/Genomics/Aplan1.0/)
- [Amphiura filiformis, Afil1.0](https://download.echinobase.org/echinobase/Genomics/Afil1.0/)
- [Anneissia japonica, Ajap1.0](https://download.echinobase.org/echinobase/Genomics/Ajap1.0/)
- [Asterias rubens, Arub1.3](https://download.echinobase.org/echinobase/Genomics/Arub1.3/)
- [Lytechinus pictus, Lpic2.1](https://download.echinobase.org/echinobase/Genomics/Lpic2.1/)
- [Lytechinus pictus, Lpic3.0](https://download.echinobase.org/echinobase/Genomics/Lpic3.0/)
- [Lytechinus variegatus, Lvar3.0](https://download.echinobase.org/echinobase/Genomics/Lvar3.0/)
- [Patiria miniata, Pmin1.0](https://download.echinobase.org/echinobase/Genomics/Pmin1.0/)
- [Patiria miniata, Pmin3.0](https://download.echinobase.org/echinobase/Genomics/Pmin3.0/)
- [Ptychodera flava, Pfla2.0](https://download.echinobase.org/echinobase/Genomics/Pfla2.0/)
- [Strongylocentrotus purpuratus, Spur3.1](https://download.echinobase.org/echinobase/Genomics/Spur3.1/)
- [Strongylocentrotus purpuratus, Spur4.2](https://download.echinobase.org/echinobase/Genomics/Spur4.2/)
- [Strongylocentrotus purpuratus, Spur5.0](https://download.echinobase.org/echinobase/Genomics/Spur5.0/)

### SIMRbase project pages and filenames

These links lead to indexed Stowers project descriptions. The filenames
identify what to look for if a page has moved or requires verification.
Ask for a versioned file list if the download controls are inaccessible.
Confirm dataset permissions separately from the website terms. In particular,
check the sea lamprey project's embargo before reuse.

- [Entosphenus tridentatus, ETRf_v1](https://genomes.stowers.org/pacificlamprey) lists `ETRf_v1.fasta`
- [Entosphenus tridentatus, ETRm_v1](https://genomes.stowers.org/pacificlamprey) lists `ETRm_v1.fasta`
- [Lampetra richardsoni, LPT](https://genomes.stowers.org/westernbrooklamprey) lists `LPT_purged.fasta`
- [Nematostella vectensis, Nvec200](https://genomes.stowers.org/starletseaanemone) lists `Nvec200.fasta`
- [Nothobranchius furzeri, Nfu_20150522](https://genomes.stowers.org/analysis/36) lists `Nfu_20150522.softmasked_genome.fa`
- [Petromyzon marinus, kPetMar1.pri](https://genomes.stowers.org/sealamprey) lists `GCF_010993605.1_kPetMar1.pri_genomic.fna`
- [Petromyzon marinus, gPmar100](https://genomes.stowers.org/analysis/46) lists `gPmar100.fa`
- [Scolanthus callimorphus, Scal100](https://genomes.stowers.org/wormanemone) lists `Scal100.fasta`

## CoralDB

The [CoralDB downloads page](https://www.coraldb.net/page/download/genomeDownload)
uses a public [JSON file index](https://www.coraldb.net/downloadData/getGenomeDownloadTree).
The host branch lists 88 genome files for 79 species labels. Nine species have
two versions and 87 files have a GFF3 in the same folder. The label
*Coelastrea aspera* uses the filename prefix `Goniastrea_aspera`. Check this
alias and verify the original assembly, level and reuse terms before use.
Check for overlapping species in other collections, including GigaDB's
[Pocillopora acuta](https://doi.org/10.5524/102269) and
[Porites compressa](https://doi.org/10.5524/102271). Species names alone
cannot establish file identity. The [database paper](https://doi.org/10.1093/nar/gkag1210)
covers other data types and organisms too.

Save just the JSON file index locally. Set `INDEX` to its path and run from
the repository root to regenerate the table offline.

```sh
python3 validation/genome_sources/coraldb.py "$INDEX" > coraldb-review.tsv
diff -u validation/genome_sources/coraldb.tsv coraldb-review.tsv
```

The converter retains separate version folders, excludes the symbiont branch
and skips the pooled `All_species_UCE` marker set. It builds links using the
download page's path parameter. File sizes are bytes. The index provides no
assembly levels or checksums. The [separate coral gene model collection](https://doi.org/10.5281/zenodo.20721096)
describes annotations for ASG genomes. Archive names alone cannot establish
independent assemblies.

## Other specialist portals

- [Planosphere](https://planosphere.stowers.org/analysis/35) identifies
  `smed_chr_ref_v1` as a chromosome-scale S2 assembly. The retired
  [SmedGD collection](https://planosphere.stowers.org/smedgd) names three
  older releases. These indexed descriptions complement the SIMRbase links.
  Live file access and permissions still need checking.
- [EchinoDB](https://echinodb.uncc.edu/) announced closure for 16 December
  2026. Its [EchinoidDB section](https://echinodb.uncc.edu/SUrchinApp/)
  uses a [green sea urchin assembly](https://pmc.ncbi.nlm.nih.gov/articles/PMC9590158/).
  Check Echinobase's [Lvar3.0 directory](https://download.echinobase.org/echinobase/Genomics/Lvar3.0/)
  for a versioned alternative. The two sites are distinct.
- [NHGRI HydraAEP](https://research.nhgri.nih.gov/HydraAEP/) describes a
  chromosome-scale *Hydra vulgaris* AEP assembly and an *H. oligactis* draft.
  Verify project versions and data terms. No individual file was checked.
- [KAIKObase](https://kaikobase.dna.naro.go.jp/KAIKObase_download.html)
  lists silkworm genomes and GFF3s for two strains. Use the corrected
  Nichi01 file and check release-specific terms.
- [Squalomix](https://squalomix.github.io/selected-species/) provides six
  versioned INSDC links for three shark species. Follow the accessions for
  assembly metadata. [CephRes](https://www.cephalopodresearch.org/ceph_gdatab/)
  is a genome browser lead. Whole-genome file access remains unverified.

## Discovery and local comparison

The [DataCite API](https://api.datacite.org/dois) can locate records across
repositories. Use `resource-type-id=dataset`, cursor pagination and the following
starting query in `query`.

```text
titles.title:(genome AND (assembly OR assemblies OR chromosome* OR telomere OR T2T OR haplotype OR assembled OR HiC))
```

Search descriptions independently of the title to find releases in studies of
other topics. For example, use `descriptions.description:("chromosome-level" OR "chromosome-scale" OR "pseudochromosomes")`.
Try repository prefixes such as `10.57748` for AGDR. Check the title, subjects and description
against the NCBI taxonomy. A taxon mentioned in the abstract may be a comparison
species. Collapse concept DOIs and versions, then inspect each file list.
For Dataverse deployments, follow `/api/datasets/:persistentId/?persistentId=doi:…`
and inspect `data.latestVersion.files`. For Dryad, follow the dataset's version
link and page through its file list. For Zenodo, check the version-specific
record. The tables cover selected deposits. Other records may exist.

Three tables can go through the existing Chrombase commands. Set `TAXDUMP`
and `NCBI_LISTING` to the local taxonomy directory and assembly TSV.
Run from the repository root. This reads metadata only.

```sh
survey=validation/genome_sources
out=$(mktemp -d)
python3 scripts/external_genomes.py taxonomy --taxdump "$TAXDUMP" \
    --out "$out/taxonomy.tsv" "$survey/assembly_files.tsv" "$survey/portal_records.tsv" "$survey/coraldb.tsv"
python3 scripts/external_genomes.py dedup --taxdump "$TAXDUMP" \
    --ncbi-listing "$NCBI_LISTING" --catalog "$out/taxonomy.tsv" --out "$out/checked.tsv"
```

Join the output to the original tables by `catalog_id` for survey-specific
columns. Keep the output local. The standard checker compares identifiers
and, when supplied, lengths. It keeps lower-level matches separate from
chromosome-scale duplicates. The 0.05% total-length test needs a base count.
`reported_mb` is a rounded claim and `genome_bytes` describes a file. Neither
is used as `total_length`. Check version aliases, linked projects and provenance
manually before counting a candidate. A missing match alone does not prove novelty.

**Field guide.** Empty cells indicate missing or unverified information.
`level` records the source claim, with ambiguous drafts left blank.
`chromosome_count` may count reported pseudomolecules.
`source_doi` identifies a deposit and `doi` a paper. A project can cover reads
alone. `release_date` uses the deposit's date and precision. Annotation links can
be GFF or GTF. Multiple alternatives in a portal cell use ` | `.
In `portal_records.tsv`, `access` distinguishes live listings, mirrors, browser
records and indexed evidence. Never pass these tables directly to a download job.
