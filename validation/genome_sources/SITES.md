# Genome assembly site log

227 reviewed entries. The latest review was 2026-12-20.
A project, its data host and a mirror can all appear here. Counts describe routes and evidence.
No genome sequence downloads were tested. A public listing does not establish permission to reuse data.

[Search guide](SEARCH.md) · [Site table](sources.tsv) · [87 repeatable checks](searches.tsv) · [Assembly inventories](README.md)

For direct, labeled links see the [Echinobase folders](README.md#echinobase-assembly-directories) and [SIMRbase projects](README.md#simrbase-project-pages-and-filenames).

## Browse by topic

- [Sequence archives](#sequence-archives) (12)
- [General repositories](#general-repositories) (16)
- [Institutional repositories](#institutional-repositories) (35)
- [Project collections](#project-collections) (39)
- [Marine invertebrates](#marine-invertebrates) (23)
- [Insects and other invertebrates](#insects-and-other-invertebrates) (25)
- [Vertebrate resources](#vertebrate-resources) (20)
- [Browsers and mirrors](#browsers-and-mirrors) (13)
- [Discovery services](#discovery-services) (26)
- [Other eukaryotes](#other-eukaryotes) (18)

## How to read an entry

The first line gives the subject, the site's role and the strongest evidence in this check.
The two steps explain how to find a record and how to follow it to a release.

| Role | What to expect |
|---|---|
| host | Files or deposits at the provider |
| gateway | Project or portal directing readers to a release |
| mirror | Repackaged, synchronized or browser copy |
| discovery | Registry, paper, project index or metadata service |
| unclear | Current route to sequence data unconfirmed |

| Evidence | Entries | What was established |
|---|---:|---|
| files | 60 | A genomic file, labeled download control or archive is listed. Contents and access are untested. |
| record | 29 | A named assembly, accession, release or deposit is described. |
| index | 75 | A catalog or directory offers a route to search. |
| guide | 33 | Documentation, a publication or indexed description supplies the route. |
| related | 23 | The example yielded related material such as gene models, reports or vouchers. |
| retired | 2 | A historical route has closed, moved or returned a missing page. |
| unresolved | 5 | The check did not establish a usable route. Revisit the stated gap. |

## Sequence archives

<a name="site-cngb"></a>

### [CNGBdb Genomics Data Portal / Datamart](https://db.cngb.org/genomics/)

Animal projects and assemblies · gateway · [index evidence for CNGBdb Genomics Data Portal / Datamart](https://db.cngb.org/genomics/datasets/GDS0000019) · 2026-12-13

The Genomics Data Portal groups releases by dataset. The earlier db.cngb.org route redirected to db.genomics.cn.

1. Search the project code, taxon and assembly name. Check the project manifest for assembly files with CNA identifiers.
2. Follow public project links to CNSA. Distinguish a data collection from the individual genome submissions it covers.

Check project conditions. Some file controls require registration. Use only the public listing here.

<a name="site-cnsa"></a>

### [CNSA](https://db.cngb.org/cnsa/)

China National GeneBank submissions · host · [files evidence for CNSA](https://db.cngb.org/cnsa/download/) · 2026-12-13

CNSA exposes public project directories. CNP0000101 includes the shark assembly record CNA0000025.

1. Follow the CNP project and CNS sample to a CNA assembly. Look for public filenames and checksums in the project directories on ftp.cngb.org.
2. Use the released genomic FASTA named by the assembly manifest. Retain the specific data directory, filename and checksum.

The web directory redirected and the target timed out. Inspect public listings only. Some portal transfers require registration.

<a name="site-ddbj"></a>

### [DDBJ public sequence archive](https://ddbj.nig.ac.jp/public/ddbj_database/)

INSDC sequences and WGS projects · mirror · [index evidence for DDBJ public sequence archive](https://ddbj.nig.ac.jp/public/ddbj_database/wgs/) · 2026-12-13

The WGS directory indexes sequence projects. A WGS prefix alone does not specify a chromosome layout.

1. Search DDBJ by project or WGS prefix and check the assembly accession in the partner archives.
2. Browse the WGS release directory for sequence records. Prefer an assembly package when chromosome order and gap information matter.

Check release and sequence record terms. Cross-reference the version before counting. [Supporting information for DDBJ public sequence archive](https://www.insdc.org/policy/)

<a name="site-ena"></a>

### [European Nucleotide Archive](https://www.ebi.ac.uk/ena/browser/home)

INSDC assemblies and studies · mirror · [record evidence for European Nucleotide Archive](https://ena-docs.readthedocs.io/en/latest/retrieval/programmatic-access/advanced-search.html) · 2026-12-20

The archive exposes versioned assemblies and whole-genome shotgun (WGS) component sets. An update-date search can return versions missing from a broad search.

1. Search both assembly and wgs_set for tax_tree(33208) AND NOT tax_tree(9605). Check the release date window and exact WGS keys with a known control.
2. Open the exact assembly version in ENA Browser. Check the assembly report before following its sequence links. A component set may occur in several releases.

Use public releases under the archive terms. Keep INSDC aliases together. [Supporting information for European Nucleotide Archive](https://www.ebi.ac.uk/about/terms-of-use)

<a name="site-gwh"></a>

### [GWH](https://ngdc.cncb.ac.cn/gwh/)

Animals and other groups · host · [files evidence for GWH](https://download.cncb.ac.cn/gwh/Animals/) · 2026-12-20

The animal directory lists versioned GWH releases including GWHBHRM00000000 for Acanthogobius hasta.

1. Browse assemblies by species or list the Animals directory. Match the GWH identifier to the assembly detail page.
2. In the matching release folder look for the genome.fasta.gz file. Check linked annotation and chromosome descriptions separately. For name and length checks, follow the GWH browser configuration to its separate .fai index. Retain the accession version and check the full release span.

Check the GWH policy and specific release. A GWH accession can also reference an INSDC deposit. [Supporting information for GWH](https://ngdc.cncb.ac.cn/policies)

<a name="site-inda"></a>

### [IBDC / INDA](https://ibdc.dbt.gov.in/inda/home)

Indian public nucleotide data · gateway · [guide evidence for IBDC / INDA](https://ibdc.dbt.gov.in/inda/home) · 2026-12-13

The public INDA service accepts assemblies and describes paired INDA and ENA identifiers. The older dbtindia host did not resolve.

1. Search the public IBDC service or the article for the INDA accession and its ENA equivalent.
2. Open the linked ENA assembly to obtain public release files. Keep the two identifiers on one record.

Use the public INDA route. Controlled-access data require a separate process.

<a name="site-kona"></a>

### [KoNA / KOBIC](https://www.kobic.re.kr/kona/)

Legacy Korean nucleotide submissions · gateway · [retired evidence for KoNA / KOBIC](https://www.kobic.re.kr/kona/) · 2026-12-13

The KoNA transition notice reports migration to Korea BioData Station and retirement of the old search.

1. Keep the original accession and look it up in K-BDS. Try the study or organism if the old code fails.
2. Use the current archive record and preserve any replacement identifier.

Follow the successor record's access conditions.

<a name="site-kbds"></a>

### [Korea BioData Station](https://kbds.re.kr/)

Korean genomic collections · host · [guide evidence for Korea BioData Station](https://kbds.re.kr/support/guide) · 2026-12-13

The guide describes Korea Nucleotide Archive records and assembly data under K-BDS.

1. Open Resources or Collections. Search the KNA collection for the species and the old KoNA accession.
2. Inspect the public record and file types. Follow only released assembly links and check whether each file is an assembly or reads.

Check K-BDS release and use conditions at the record.

<a name="site-nabic"></a>

### [NABIC](https://nabic.rda.go.kr)

Korean agricultural resources · unclear · [unresolved evidence for NABIC](https://nabic.rda.go.kr/frt/index.do) · 2026-12-13

The portal opened, but the public genome file catalog could not be confirmed.

1. Try the crop or livestock name in Korean and Latin. Look for a genome resource page and accession.
2. Cross-check any cited assembly with K-BDS and INSDC before looking for a downloadable release.

Verify access and reuse conditions with the provider.

<a name="site-ncbi"></a>

### [NCBI Datasets and Assembly](https://www.ncbi.nlm.nih.gov/datasets/genome/)

Animals and other eukaryotes · host · [files evidence for NCBI Datasets and Assembly](https://ftp.ncbi.nlm.nih.gov/genomes/ASSEMBLY_REPORTS/) · 2026-12-13

Assembly reports list GenBank and RefSeq releases and their histories.

1. Search the species or taxon ID. Export the assembly report with accession version, status, level, total length, BioSample and paired accession.
2. Select the exact assembly in Datasets. Choose genome sequence and its assembly report. Select annotation separately if needed.

Check the record and cite the accession with its version. Preserve submitted and reference accessions as a pair. [Supporting information for NCBI Datasets and Assembly](https://www.ncbi.nlm.nih.gov/home/about/policies/)

<a name="site-genbase"></a>

### [NGDC GenBase](https://ngdc.cncb.ac.cn/genbase/)

Annotated nucleotide submissions · gateway · [guide evidence for NGDC GenBase](https://ngdc.cncb.ac.cn/gsub/instructions) · 2026-12-13

The NGDC submission pages distinguish annotated records in GenBase from assembly records in GWH.

1. Search the scientific name and accession. Check sequence type, length and links to the originating project.
2. Follow assembly links into GWH or the cited archive. Do not assemble a genome from a list of unrelated sequence records.

Read the data release terms at the destination.

<a name="site-omix"></a>

### [NGDC OMIX](https://ngdc.cncb.ac.cn/omix)

Chinese multi-omics deposits · host · [index evidence for NGDC OMIX](https://ngdc.cncb.ac.cn/omix/releaseList) · 2026-12-13

The public release list accepts accession searches. An OMIX record may cover supporting data alone.

1. Search the release list by species, article or OMIX number. Inspect the file descriptions.
2. Use the public file list to identify the genome or follow the cited GWH release. Respect any application process.

Check the release and access category on each record.

## General repositories

<a name="site-cyverse"></a>

### [CyVerse Data Commons](https://dc.cyverse.org)

Community datasets and public data stores · gateway · [index evidence for CyVerse Data Commons](https://dc.cyverse.org) · 2026-12-13

The Data Commons lists collections by publishing organization.

1. Search the catalog for organism and genome assembly. Check for a DOI or a path into the Data Store.
2. Open the collection and inspect its public files or external repository. Verify that a genome assembly is present before retrieval.

A public citation can lead to a workspace requiring an account. Check collection terms.

<a name="site-dryad"></a>

### [Dryad](https://datadryad.org)

Study datasets and shared archives · host · [files evidence for Dryad](https://doi.org/10.5061/dryad.wdbrv15t8) · 2026-12-13

The dung beetle deposit has files on two pages. Otau3.fasta.gz appears on the second page.

1. Search by species or DOI. From the dataset follow stash:version, then list files through every next link.
2. Choose the whole-genome entry and its matching annotation. Follow its download link if permitted. Retain the SHA-256 value when supplied.

Dryad announced a login requirement for downloads from 11 December 2026. Public file metadata remained available. Check the current notice and license. [Supporting information for Dryad](https://blog.datadryad.org/2026/12/11/bots-force-dryad-to-require-log-in-to-download-open-data/)

<a name="site-biostudies"></a>

### [EMBL-EBI BioStudies](https://www.ebi.ac.uk/biostudies/)

Supplemental files and study links · gateway · [related evidence for EMBL-EBI BioStudies](https://www.ebi.ac.uk/biostudies/api/v1/studies/S-EPMC12064734) · 2026-12-13

The Garra rufa genome paper lists a PDF and spreadsheet in BioStudies. This study illustrates the need to check linked accessions.

1. Search article DOI, accession, species or assembly label. Open the study and check Files and Links.
2. Use a public supplement only when the description identifies assembly sequence. Follow ENA or repository links for external files.

Check article and study-specific conditions as well as the host terms. [Supporting information for EMBL-EBI BioStudies](https://www.ebi.ac.uk/about/terms-of-use)

<a name="site-figshare"></a>

### [figshare](https://figshare.com/)

Institutional and journal data · host · [files evidence for figshare](https://doi.org/10.6084/m9.figshare.28788059.v1) · 2026-12-13

A chromosome-level Salvelinus malma deposit exposes individual files and version metadata.

1. Use the article search API, include institutional domains, follow collections to articles and pin the version.
2. Inspect article files, sizes and MD5 fields. Follow the selected genome file's download URL. Check link-only entries at their actual host.

Check article license, version, public access and any embargo. An article ID alone may resolve to a later revision. [Supporting information for figshare](https://docs.figshare.com/v2/)

<a name="site-gigadb"></a>

### [GigaDB](https://gigadb.org)

Data papers and supporting files · host · [files evidence for GigaDB](https://doi.org/10.5524/102271) · 2026-12-13

The Porites compressa record lists a genomic assembly archive. GigaDB also carries reads and analysis code.

1. Search the DOI suffix or species. Inspect the dataset record and its file descriptions and links.
2. Choose the assembly FASTA for the correct organism. Keep the DOI and file manifest together. Check for later accessions in the paper.

GigaDB describes CC0 as the default, with exceptions. Check the dataset and third-party files. [Supporting information for GigaDB](https://gigadb.org/term)

<a name="site-harvard"></a>

### [Harvard Dataverse](https://dataverse.harvard.edu)

Dataverse datasets · host · [files evidence for Harvard Dataverse](https://dataverse.harvard.edu/api/datasets/:persistentId/?persistentId=doi:10.7910/DVN/TTKBFU) · 2026-12-13

The Anolis sagrei manifest lists AnoSag1.0, AnoSag2.0 and AnoSag2.1 alongside mitochondrial and protein files.

1. Search Harvard Dataverse for the species, or use the Dataverse dataset endpoint with DOI 10.7910/DVN/TTKBFU.
2. Open the selected version. Use the original file for a released nuclear FASTA and preserve its datafile ID and checksum.

The example lists CC0. Inspect per-file restrictions and any access requests on other deposits. [Supporting information for Harvard Dataverse](https://guides.dataverse.org/en/latest/api/native-api.html)

<a name="site-karger"></a>

### [Karger Figshare](https://karger.figshare.com/)

Journal supplements · host · [related evidence for Karger Figshare](https://api.figshare.com/v2/articles/5122696) · 2026-12-13

The karyotype study supplement in article 5122696 comprises a figure and tables in PDF format.

1. Check supplementary items by article and version ID. Look for linked datasets in the paper.
2. Trace any referenced assemblies through the original project. Tables can support karyotype information without containing sequence data.

Read the item license and original data conditions.

<a name="site-mendeley"></a>

### [Mendeley Data](https://data.mendeley.com)

Versioned research datasets · host · [files evidence for Mendeley Data](https://doi.org/10.17632/7tydm36c54.2) · 2026-12-13

The rat T2T resource describes SHRSP_T2T_submit.fa.gz and separate annotations.

1. Find the DOI at the data site and select its version. Inspect the description and Files section.
2. Use the public dataset's file controls only when the genomic sequence is identified. Verify current API requirements before scripting.

Check the version's license and access status. [Supporting information for Mendeley Data](https://dev.mendeley.com/code/datasets_quick_start_guides.html)

<a name="site-geo"></a>

### [NCBI Gene Expression Omnibus](https://www.ncbi.nlm.nih.gov/geo/)

Supplementary assembly files from functional genomics and Hi-C studies · host · [files evidence for NCBI Gene Expression Omnibus](https://ftp.ncbi.nlm.nih.gov/geo/series/GSE268nnn/GSE268050/suppl/) · 2026-12-20

GSE268050 lists two mammoth FASTAs constructed with different reference assemblies. The sample record names the inputs.

1. Search GEO for a species, sample or paper and follow its GSE series. Inspect the series supplementary directory even when a GSM sample has no files.
2. Use the public series listing. Identify the genomic FASTA separately from reads, contact maps and comparator files. Keep GSE and GSM identifiers separate from assembly accessions.

Check the series record, depositor terms, linked paper and NCBI policies. [Supporting information for NCBI Gene Expression Omnibus](https://www.ncbi.nlm.nih.gov/home/about/policies/)

<a name="site-osf"></a>

### [OSF](https://osf.io)

Research projects and file providers · host · [related evidence for OSF](https://api.osf.io/v2/nodes/4kgyv/files/osfstorage/) · 2026-12-13

The jaguar example lists genomic GFF files. The Dendrobates project has an assembly and annotation folder.

1. Search by project title or OSF ID. Inspect public components, storage providers and nested folders.
2. Follow an actual genomic file in Files if present. Trace external storage links back to their repository. Avoid treating GFF or a folder as an assembly.

Check project license, registration status and storage permissions. [Supporting information for OSF](https://developer.osf.io/)

<a name="site-pangaea"></a>

### [PANGAEA](https://www.pangaea.de/)

Earth and environmental research data · unclear · [unresolved evidence for PANGAEA](https://www.pangaea.de/) · 2026-12-13

The environmental data portal was checked. Targeted searches did not establish a qualifying animal nuclear assembly.

1. Search dataset titles and related material for the species, project and assembly DOI.
2. Inspect record types and follow citations to sequence archives. Exclude sampling and environmental measurements alone.

Check the license on the specific dataset.

<a name="site-royalsoc"></a>

### [Royal Society Figshare](https://rs.figshare.com/)

Journal supplements · host · [related evidence for Royal Society Figshare](https://api.figshare.com/v2/articles/14151677) · 2026-12-13

The item headed Genome assembly data in article 14151677 is a single spreadsheet.

1. Use the dataset DOI to inspect the list of files. Follow the related publication.
2. Check the study's data availability statement for a different repository or genome accession. Leave the spreadsheet as support.

The example lists CC BY 4.0. Check the upstream sequence license separately.

<a name="site-sciencedb"></a>

### [Science Data Bank](https://www.scidb.cn/en)

Chinese and international research datasets · host · [index evidence for Science Data Bank](https://www.scidb.cn/en) · 2026-12-13

The catalog exposes a dataset search. The deposit leads table lists animal DOI candidates.

1. Search by species, DOI and Chinese assembly terms. Look at the file tree for genome sequence rather than article figures alone.
2. Select an openly released file if the archive permits. Record the version and request access through the stated process if necessary.

Inspect the record's license, access category and dates. Do not infer permission from the DOI. [Supporting information for Science Data Bank](https://www.scidb.cn/about/terms)

<a name="site-springer"></a>

### [Springer Nature Figshare](https://springernature.figshare.com/)

Journal data deposits · host · [files evidence for Springer Nature Figshare](https://api.figshare.com/v2/articles/29928035) · 2026-12-13

A tea tussock moth deposit lists Epse.Chr.fasta, coding sequences, proteins and a GFF. A separate ladybird release uses a .fsa extension.

1. Search by article DOI, species or dataset title. Inspect the complete public Figshare file list and version.
2. Use the specific genomic file and its digest. Supplemental tables and coding FASTAs can share the same study title.

The two examples specify CC0. Check the dataset version separately from the paper.

<a name="site-synapse"></a>

### [Synapse](https://www.synapse.org)

Project workspaces · unclear · [unresolved evidence for Synapse](https://www.synapse.org) · 2026-12-13

The public landing page loaded. No qualifying animal assembly file was established in this pass.

1. Search for a project or syn identifier cited in a paper. Check what the project makes public.
2. Use the entity's public file or linked external deposit only with confirmed permission. Leave gated records for manual review.

Review entity-specific access requirements and agreements before proceeding.

<a name="site-zenodo"></a>

### [Zenodo](https://zenodo.org)

DOI deposits and versioned archives · host · [files evidence for Zenodo](https://doi.org/10.5281/zenodo.19852443) · 2026-12-13

The Lepidurus arcticus record lists separate genome and GFF files for both haplotypes.

1. Search by binomial and assembly label in titles and descriptions. Resolve the version DOI and inspect its records API files list.
2. Follow each selected file link in the version record. Match the haplotype and verify the listed size and digest.

Check the version's license, file availability and embargo. Cite the version used. [Supporting information for Zenodo](https://developers.zenodo.org/)

## Institutional repositories

<a name="site-fourtu"></a>

### [4TU.ResearchData](https://data.4tu.nl/)

Dutch institutional data · host · [record evidence for 4TU.ResearchData](https://doi.org/10.4121/21900588) · 2026-12-13

The Nasonovia ribisnigri record describes supplementary data. The sequence content remains unresolved.

1. Use DOI 10.4121/21900588, then inspect the repository's own file list and version history.
2. Follow the file role or the paper's primary data accession. Do not assume a numeric DOI suffix is a Figshare article ID.

Check the specific release license and access status.

<a name="site-adelaide"></a>

### [Adelaide Figshare](https://adelaide.figshare.com/)

Australian university datasets · host · [files evidence for Adelaide Figshare](https://doi.org/10.25909/23557194.v1) · 2026-12-13

A Hydrophis deposit lists the shared hydrophis-data.tar.gz archive. The paper covers multiple sea snake species.

1. Search the local collection and the article API for 23557194. Compare the version DOI with the paper.
2. Check the archive inventory before attributing a file to one species. Record one container checksum for the archive.

The example declares CC BY 4.0. Confirm the current article version and upstream data conditions.

<a name="site-agdata"></a>

### [Ag Data Commons](https://agdatacommons.nal.usda.gov/)

US agricultural research · host · [related evidence for Ag Data Commons](https://api.figshare.com/v2/articles/29848037) · 2026-12-13

The olive fly example lists assembly scripts. Older USDA data DOIs may resolve to different sites.

1. Search Latin names and the original USDA dataset title. Resolve the DOI and check the linked article or archive.
2. Identify sequence files among scripts, maps, repeat libraries and annotation. Follow the associated assembly accession when the files contain code alone.

Check each USDA record, rights statement and external source.

<a name="site-asep"></a>

### [ASEP Czech Academy of Sciences](https://asep.lib.cas.cz/)

Academy research data · host · [files evidence for ASEP Czech Academy of Sciences](https://asep.lib.cas.cz/arl-cav/en/detail-cav_un_epca-0640983/) · 2026-12-13

The Embiratermes neotenicus deposit explicitly lists eneotenicus-genome_v1.fa and a GTF, coding sequences and proteins.

1. Search for 10.57680/asep.0640983 or the species. Read the English file descriptions alongside the original Czech entry.
2. Look for the draft genome FASTA in the deposit. The description reports contigs, so leave chromosome level unassigned.

The DOI metadata specifies CC BY 4.0. Verify the current record's conditions. [Supporting information for ASEP Czech Academy of Sciences](https://doi.org/10.57680/asep.0640983)

<a name="site-aurora"></a>

### [Auburn AUrora](https://aurora.auburn.edu/)

Auburn University data · host · [files evidence for Auburn AUrora](https://doi.org/10.35099/aurora-59) · 2026-12-13

The Eastern fence lizard record lists distinct HiRise and PBJELLY genome files. The site also presented a browser challenge.

1. Locate the indexed item by DOI or handle 11200/49988. Compare its build descriptions.
2. When the public page is accessible, choose the correct Sceloporus release under Files. Do not collapse earlier scaffolds into the chromosome build.

Check item rights. Respect verification prompts and leave unresolved access for manual review.

<a name="site-bco"></a>

### [BCO-DMO](https://www.bco-dmo.org/)

Marine and oceanographic data · host · [record evidence for BCO-DMO](https://www.bco-dmo.org/dataset/945292) · 2026-12-13

Dataset 945292 describes both a Kelletia kelletii genome and a transcriptome.

1. Search the taxon or dataset number. Read the methods and the versioned DOI.
2. Use Access Data and inspect the file manifest for a nuclear assembly or an archive accession. The title alone does not identify the payload.

The example DOI records CC BY 4.0. Check any external deposit separately. [Supporting information for BCO-DMO](https://doi.org/10.26008/1912/bco-dmo.945292.1)

<a name="site-borealis"></a>

### [Borealis](https://borealisdata.ca/)

Canadian research data · host · [files evidence for Borealis](https://doi.org/10.5683/SP3/G2QPWI) · 2026-12-13

A female Poecilia picta genome is present in the version's file manifest.

1. Use Dataverse search and inspect the record's original files and version metadata.
2. Choose Poecilia_picta_female_genome.fasta and the matching annotation if required. Retain the file ID.

Confirm the dataset terms, any custom license and restrictions for each file.

<a name="site-caltech"></a>

### [CaltechDATA](https://data.caltech.edu/)

Caltech research data · host · [files evidence for CaltechDATA](https://doi.org/10.22002/62xxb-mak64) · 2026-12-13

A Dalotia coriaria release lists a combined assembly FASTA.

1. Follow the DOI to the version page. Use its Files section to compare v3 against later public builds.
2. Select the combined genome and verify its sequence identifiers and lengths against the published release.

Use the license on the selected record and cite its version.

<a name="site-apollo"></a>

### [Cambridge Apollo](https://www.repository.cam.ac.uk/)

Cambridge research data · host · [files evidence for Cambridge Apollo](https://doi.org/10.17863/CAM.117242) · 2026-12-13

The deposit description names fDipLim2.1.fa.gz and separate reference and ancestral sequences. Live file access was not verified.

1. Resolve the repository DOI and search the description and associated publication for the assembly label.
2. Look for the specific reference version. Exclude a reconstructed ancestral FASTA from the count of independent specimens.

The example specifies CC BY-NC 4.0. Review project and file conditions.

<a name="site-csiro"></a>

### [CSIRO Data Access Portal](https://data.csiro.au/)

Australian research deposits · host · [record evidence for CSIRO Data Access Portal](https://doi.org/10.25919/jqsd-9888) · 2026-12-13

The Tjakura genome and annotation DOI lists a specific Indigenous Data Governance Statement.

1. Search the portal by species or DOI. Read the full description and access field before looking for files.
2. Keep this example as metadata only. Access requires documented approval and engagement with Traditional Owners and institutions.

Respect the governance statement as well as the CC BY-NC-SA 4.0 label on this record.

<a name="site-cuhk"></a>

### [CUHK](https://researchdata.cuhk.edu.hk/)

Chinese University of Hong Kong data · host · [files evidence for CUHK](https://doi.org/10.48668/K02KJ7) · 2026-12-13

One Dataverse deposit contains two clam species with distinct genome and annotation names.

1. Search the Dataverse API for genome. Inspect all versions and group files by species and haplotype.
2. Choose the genomic FNA, match the GFF and preserve the repository MD5 or SHA checksum. Compare with other repositories.

Check the dataset and file conditions. The same file can have several DOI records.

<a name="site-datalumos"></a>

### [DataLumos](https://www.datalumos.org/)

Preserved public research data · mirror · [record evidence for DataLumos](https://doi.org/10.3886/E250257) · 2026-12-13

A Diaphorina citri record references an earlier USDA data DOI. A preservation copy can generate a second DOI.

1. Search species and assembly label. Follow the original citation and compare dates and file lists.
2. Prefer the documented release. Use a preserved copy when needed and record its provenance separately.

Check archive restrictions and upstream terms. Do not count mirrored content twice.

<a name="site-norway"></a>

### [DataverseNO](https://dataverse.no/)

Norwegian institutions · gateway · [related evidence for DataverseNO](https://doi.org/10.18710/GXMSUH) · 2026-12-13

The crucian carp record points to PRJNA1119394 for the full genome and describes associated annotation files.

1. Look up 10.18710/GXMSUH and check the description and replication files.
2. Follow the BioProject to the actual assembly accession. Verify which annotation version matches the deposit.

Check Dataverse terms for the annotations and archive terms for the genome.

<a name="site-csic"></a>

### [Digital CSIC](https://digital.csic.es/)

Spanish National Research Council · host · [related evidence for Digital CSIC](https://doi.org/10.20350/digitalcsic/16671) · 2026-12-13

The two-hemichordate assembly example contains a TIFF and README. Its title describes the figure.

1. Search by title and DOI. Check the actual bitstreams before following repository hits.
2. Follow the associated paper to the primary genome release. Exclude figure deposits and abstracts from assembly counts.

Use the item rights field and check genome terms separately at the primary source.

<a name="site-drum"></a>

### [Digital Repository at the University of Maryland](https://drum.lib.umd.edu/)

University datasets · host · [related evidence for Digital Repository at the University of Maryland](https://doi.org/10.13016/gfqi-iktk) · 2026-12-13

The stalk-eyed fly item describes annotation for a genome assembly.

1. Search for Teleopsis dalmanni and read the title and item files. Follow related dataset citations.
2. Confirm an actual genomic sequence before selecting a file. Pair any annotation with the cited release.

Check the item rights and original genome record independently.

<a name="site-eawag"></a>

### [Eawag](https://opendata.eawag.ch/)

Swiss aquatic research data · host · [record evidence for Eawag](https://doi.org/10.25678/00034t) · 2026-12-13

The whitefish reference record describes a chromosome-level Coregonus assembly.

1. Search the DOI or whitefish-reference-genome slug and inspect the resource list and paper.
2. Check for a named genome release, distinguishing linkage maps from sequence. Follow a cited repository accession when present.

The DOI metadata specifies CC0. Verify the resources themselves.

<a name="site-edmond"></a>

### [Edmond](https://edmond.mpg.de/)

Max Planck Society data · host · [files evidence for Edmond](https://doi.org/10.17617/3.90C1ND) · 2026-12-13

The Iberian ribbed newt manifest includes a primary FASTA for Pleurodeles waltl.

1. Search by species or assembly code. Use the Dataverse dataset record and its versioned manifest.
2. Select the primary or alternate build explicitly. Look for a matching annotation release and checksum.

Inspect the record-specific license and additional file restrictions.

<a name="site-flinders"></a>

### [Flinders University open data](https://open.flinders.edu.au/)

Australian repository and historical snapshots · host · [related evidence for Flinders University open data](https://api.figshare.com/v2/articles/22299664) · 2026-12-13

One item contains assembly_summary_20220601.txt.gz, a dated mirror of an NCBI summary.

1. Open the DOI record or Figshare article 22299664. Check the file name and archived date.
2. Use this historical snapshot to trace changed or suppressed accessions. Use the current archive for live releases.

The example is marked CC0. Preserve the original snapshot date and credit NCBI.

<a name="site-gsafig"></a>

### [Genetics Society of America Figshare](https://gsajournals.figshare.com/)

Journal supplements · host · [files evidence for Genetics Society of America Figshare](https://api.figshare.com/v2/articles/24639582) · 2026-12-13

One deposit pairs Final_Genome_TO_NCBI.fa with a GFF for the pinfish study.

1. Search the article DOI and series name, then review the Figshare item and related paper.
2. Confirm the organism and released accession. Compare the submitted FASTA against the public archive before counting it separately.

The example specifies CC BY 4.0. Verify the deposit version and associated article.

<a name="site-glasgow"></a>

### [Glasgow Enlighten](https://researchdata.gla.ac.uk/)

University of Glasgow data · host · [files evidence for Glasgow Enlighten](https://doi.org/10.5525/gla.researchdata.1005) · 2026-12-13

The common lizard record lists Data_1005.zip. Individual archive members remain unverified.

1. Search the DOI or item 1005. Read the accompanying documentation and article.
2. Identify the Zootoca vivipara reference within the package before planning retrieval. Verify archive contents and provenance separately.

This example specifies CC BY 4.0. Confirm rights on any third-party content.

<a name="site-illinois"></a>

### [Illinois Data Bank](https://databank.illinois.edu/)

University of Illinois datasets · host · [record evidence for Illinois Data Bank](https://doi.org/10.13012/B2IDB-7296574_V1) · 2026-12-13

The dataset description reports alternate Antarctic fish assemblies plus annotations and predicted proteins.

1. Search IDB-7296574 or the version DOI. Review which species and assembly each file describes.
2. Use the alternate genomic sequence if available, keeping gene sets and inferred proteins separate. File access remains unverified.

The example has CC BY 4.0 metadata. Check the version and per-file notes.

<a name="site-ista"></a>

### [ISTA Research Explorer](https://research-explorer.ista.ac.at/)

Austrian research data · host · [files evidence for ISTA Research Explorer](https://doi.org/10.15479/at:ista:14705) · 2026-12-13

An Artemia franciscana release lists data_artemia_franciscana_genome.zip. The archive was not inspected.

1. Search the DOI or item 14705. Compare its README with the paper's sequence accessions.
2. Inspect the file descriptions for the genome and placement information before accepting any archive as a reference.

The example specifies CC BY 4.0. Check data provenance within a shared archive.

<a name="site-middlesex"></a>

### [Middlesex University Figshare](https://mdx.figshare.com/)

Institutional deposits · host · [files evidence for Middlesex University Figshare](https://api.figshare.com/v2/articles/28001105) · 2026-12-13

The Anurida maritima deposit lists three draft assemblies for Goldhanger, Lundy and Wells-next-the-Sea.

1. Use DOI 10.22023/mdx.28001105.v1 and compare the public article version and file IDs.
2. Retain the three population names and checksums independently. No chromosome-level claim was established.

This record is CC BY 4.0. Check any subsequent version.

<a name="site-monash"></a>

### [Monash Bridges](https://bridges.monash.edu/)

Australian university data · host · [related evidence for Monash Bridges](https://doi.org/10.26180/16695607) · 2026-12-13

The helmeted honeyeater example includes a map, annotation and mitochondrial FASTA. Nuclear sequence was not confirmed.

1. Search the article DOI and inspect Figshare file metadata for 16695607.
2. Trace the nuclear assembly through the paper. Avoid counting mitogenomes and linkage maps as nuclear releases.

Check the version license and each referenced data source.

<a name="site-oxford"></a>

### [Oxford University Research Archive](https://ora.ox.ac.uk/)

Oxford research data · host · [files evidence for Oxford University Research Archive](https://doi.org/10.5287/bodleiandury.3) · 2026-12-13

An older Lepidoptera dataset lists Lepido-assemblies.tar.gz for multiple species.

1. Search by DOI or the common and scientific names. Check the Files section for a group archive.
2. Map the archive's species labels to assembly identifiers before using any sequence. Check for newer releases elsewhere.

Read the item licence, access status and citation. A multi-species package needs a member inventory.

<a name="site-rdg"></a>

### [Recherche Data Gouv](https://entrepot.recherche.data.gouv.fr/)

French research data · host · [files evidence for Recherche Data Gouv](https://entrepot.recherche.data.gouv.fr/api/datasets/:persistentId/?persistentId=doi:10.57745/RAZ8JS) · 2026-12-13

An invertebrate assembly is listed as Minc_v4_shac_genome.fasta in the Dataverse manifest.

1. Search the binomial and the French terms assemblage or génome. Resolve the version by persistent ID.
2. Use the selected version's genomic FASTA and original file metadata. Keep repeat and transcript files separate.

The example lists Etalab 2.0. Read the license on the specific upload.

<a name="site-scilife"></a>

### [SciLifeLab Data Repository](https://figshare.scilifelab.se/)

Swedish life science data · host · [related evidence for SciLifeLab Data Repository](https://doi.org/10.17044/scilifelab.25908748) · 2026-12-13

A Parnassius mnemosyne supplement lists a repeat-library FASTA. Its name alone could suggest a full genome.

1. Search the repository by DOI. Read the file roles in Figshare article 25908748.
2. Check for actual genomic sequence. Retrieve the reference from the primary release if only supplementary files appear.

Use the terms of the deposit and its linked genome source.

<a name="site-smithsonian"></a>

### [Smithsonian Figshare](https://smithsonian.figshare.com/)

Museum research data · host · [files evidence for Smithsonian Figshare](https://api.figshare.com/v2/articles/13239710) · 2026-12-13

The raccoon and kinkajou dataset lists FASTA and AGP pairs for reference-guided pseudomolecules.

1. Use Figshare article 13239710. Check the species prefix and assembly method.
2. Pair each nuclear FASTA with its own AGP. Retain the reference-guided method in the catalog.

The example declares CC BY 4.0. Check the article revision and original contig sources.

<a name="site-debrecen"></a>

### [University of Debrecen Data Repository](https://adattar.unideb.hu/)

Hungarian university datasets · host · [files evidence for University of Debrecen Data Repository](https://adattar.unideb.hu/api/datasets/:persistentId/?persistentId=doi:10.48428/adattar/SPGZPN) · 2026-12-13

A Sicista trizona deposit lists v1 and v2 draft assemblies alongside a separate mitochondrial FASTA.

1. Open the Dataverse record for 10.48428/adattar/SPGZPN. Compare the version and statistical summaries.
2. Select the intended nuclear draft. Keep the mitochondrial file separate and record the original checksum.

The example specifies CC0. Check the restricted flag and terms for the chosen file.

<a name="site-melbourne"></a>

### [University of Melbourne Figshare](https://melbourne.figshare.com/)

Australian university data · host · [files evidence for University of Melbourne Figshare](https://api.figshare.com/v2/articles/19351607) · 2026-12-13

The thylacine deposit includes contigs, a hybrid assembly and an accession-labelled file.

1. Search for the thylacine repository or query Figshare article 19351607. Compare all version labels.
2. Choose the intended assembly, checking .fsa.gz as well as .fasta.gz. Keep the annotation on the same release.

The reviewed version lists CC BY 4.0. Verify upstream terms for the accession-labelled copy.

<a name="site-milan"></a>

### [University of Milan Dataverse](https://dataverse.unimi.it/)

Research data and replication files · host · [related evidence for University of Milan Dataverse](https://dataverse.unimi.it/api/datasets/:persistentId/?persistentId=doi:10.13130/RD_UNIMI/IDALZG) · 2026-12-13

The barn swallow deposit includes two variation graphs, a VCF and a HAL alignment.

1. Search for DOI 10.13130/RD_UNIMI/IDALZG. Use the Dataverse metadata endpoint to examine all file types.
2. Trace the linear reference to the publication or archive. A pangenome graph can encode many paths without a single submitted reference FASTA.

The inspected version has a CC0 label. Recheck the source of any underlying assembly.

<a name="site-queensland"></a>

### [UQ eSpace](https://espace.library.uq.edu.au/)

University of Queensland data · host · [files evidence for UQ eSpace](https://doi.org/10.48610/ce96855) · 2026-12-13

The Drosophila serrata description names a Hi-C sequence FASTA and describes its relation to earlier contigs.

1. Search for the DOI or genome scaffolding and annotation. Identify the Hi-C build in the description.
2. Confirm file access and match the assembly to the annotations lifted over to it.

The example refers to UQ usage conditions. Check those before using the deposited files.

<a name="site-osti"></a>

### [US DOE Data Explorer](https://www.osti.gov/dataexplorer/)

Energy research datasets · gateway · [related evidence for US DOE Data Explorer](https://www.osti.gov/dataexplorer/biblio/dataset/17431216) · 2026-12-13

Title searches led to OSTI record 17431216. Its description identifies supplementary information for draft genome assemblies.

1. Search by project or DOI. Use the bibliographic record first because some persistent links point directly to a file.
2. Find the linked sequence archive or JGI project. Confirm the organism and file role before use.

Read the dataset's own rights, source and access conditions.

<a name="site-sciencebase"></a>

### [USGS ScienceBase](https://www.sciencebase.gov/catalog/)

US geological and biodiversity research · host · [files evidence for USGS ScienceBase](https://www.sciencebase.gov/catalog/item/5f3abc4c82ce8df5b6c4079a) · 2026-12-13

The Hawaiian hoary bat parent record links a dedicated assembly child item listing HHB genome files 2009-2015.zip.

1. Find the project DOI. Open the assembly child record, distinct from sample and SNP data. Its metadata is also available with format=json.
2. Inspect the ZIP manifest and accompanying XML before assigning a specific genome file. Retain the child item ID.

Check item-specific rights, use constraints and attribution. Protect sensitive species information. [Supporting information for USGS ScienceBase](https://www.sciencebase.gov/catalog/item/5ef6a50082ced62aaae8f2fa)

<a name="site-wesleyan"></a>

### [Wesleyan Figshare](https://figshare.wesleyan.edu/)

University research data · host · [files evidence for Wesleyan Figshare](https://api.figshare.com/v2/articles/34606974) · 2026-12-13

A Rhinichthys atratulus dataset lists two haplotype FASTAs, a repeat consensus and a haplotype-specific GFF.

1. Resolve 10.25438/wes02.34606974 or use Figshare article 34606974.
2. Keep Data3 and Data4 as different haplotypes. Pair the GFF only with its stated haplotype. Exclude the repeat FASTA.

The example specifies CC BY 4.0. Verify the article version.

## Project collections

<a name="site-africabp"></a>

### [African BioGenome Project](https://africanbiogenome.org)

African biodiversity · gateway · [index evidence for African BioGenome Project](https://africanbiogenome.org/about-african-biogenome/associate-project-partners/) · 2026-12-13

The project maintains an associate project directory and publishes species announcements.

1. Follow the participating initiative to species reports. Search the scientific names with the consortium and a repository term.
2. Use the paper or project to find a released accession or dataset. A project announcement alone does not establish availability.

Check local data governance, release policy and contributor conditions before reuse.

<a name="site-africandsi"></a>

### [African DSI DataBank](https://hub.africandsidatabank.africa/genomes)

African biodiversity · discovery · [index evidence for African DSI DataBank](https://hub.africandsidatabank.africa/genomes) · 2026-12-13

The federated catalog describes records submitted by participating nodes and records mirrored from INSDC. The genome index includes transcriptomes.

1. Browse Genomes or the species page. Check provenance, data type and the originating institution. The index advertises CSV, Darwin Core and DCAT metadata.
2. Use the source node's record to resolve a release and allowed access. Match mirrored records to archive accessions. The metadata export alone does not establish assembly availability.

Consult the governance page, provider's access requirements and applicable community terms. [Supporting information for African DSI DataBank](https://hub.africandsidatabank.africa/governance)

<a name="site-ag100"></a>

### [Ag100Pest](https://agdatacommons.nal.usda.gov/articles/dataset/USDA_Agricultural_Research_Service_s_Ag100Pest_Initiative/25085630)

US agricultural insects · gateway · [record evidence for Ag100Pest](https://api.figshare.com/v2/articles/25085630) · 2026-12-13

The Ag100Pest article points to PRJNA555319. The link entry has no embedded genome bytes.

1. Use the umbrella project or follow a target species through Ag Data Commons or i5k.
2. Find a released assembly accession in the child project before retrieving genome sequence. Track project membership separately.

Verify any prepublication conditions with the project and cite the actual assembly.

<a name="site-agdr"></a>

### [AGDR](https://data.agdr.org.nz/)

Aotearoa New Zealand non-human genomics · host · [record evidence for AGDR](https://doi.org/10.57748/zd00-d451) · 2026-12-13

The hihi record covers female and male assemblies. A legacy NeSI link for the little bush moa redirects here. Public metadata and permission to use the data are separate.

1. Search the common, Māori and scientific names, then follow the DOI or AGDR project ID.
2. Read the access process and apply to the appropriate custodians before any retrieval. Keep the sex and assembly labels separate.

Respect kaitiaki decisions and the permitted uses for each project. Public metadata does not confer access. [Supporting information for AGDR](https://docs.agdr.org.nz/user_guides/navigating_the_data_repository/)

<a name="site-asg"></a>

### [Aquatic Symbiosis Genomics](https://www.aquaticsymbiosisgenomics.org)

Aquatic symbioses · gateway · [index evidence for Aquatic Symbiosis Genomics](https://www.sanger.ac.uk/collaboration/aquatic-symbiosis-genomics-project/) · 2026-12-13

The project lists collaborations for corals and sponges. Separate deposits may contain gene models only.

1. Select a collaboration, then search its species and sample codes in ENA, Genome Notes and the Sanger assembly catalog.
2. Identify the host genome accession separately from the symbiont assembly and annotation package.

Check the release agreement for the producing project.

<a name="site-atlasea"></a>

### [ATLASea](https://portal.atlasea.fr/home/)

French marine biodiversity · gateway · [index evidence for ATLASea](https://portal.atlasea.fr/summary/) · 2026-12-13

The portal has a downloadable assembly summary and separate links for ENA releases.

1. Export the summary TSV. Filter on species, assembly size and accession. Check the status and organism page.
2. Follow the accession to the released assembly. Distinguish metadata export from genome retrieval.

Check the project and ENA release conditions. [Supporting information for ATLASea](https://www.ebi.ac.uk/about/terms-of-use)

<a name="site-tsi"></a>

### [Australasian Genomes / Threatened Species Initiative](https://registry.opendata.aws/australasian-genomics/)

Australian species on AWS · host · [files evidence for Australasian Genomes / Threatened Species Initiative](https://threatenedspecies.s3.amazonaws.com/?list-type=2&prefix=Acanthiza_pusilla%2F&max-keys=200&delimiter=%2F) · 2026-12-13

The public threatened species bucket has species folders. Acanthiza pusilla includes a primary genome, a second FASTA, a GFF3 and a checksum list.

1. List the threatened species bucket with a slash delimiter, then inspect each species prefix. Start with Acanthiza_pusilla/.
2. Read the species README and verify the primary or haplotype filename. Record the exact object key and advertised digest. Inspect the separate koala bucket under its own agreement.

The registry links a data policy. Check the project and species-specific license before using files. [Supporting information for Australasian Genomes / Threatened Species Initiative](https://threatenedspeciesinitiative.com/threatened-species-initiative-data-policy-v1-0-june-2020/)

<a name="site-arga"></a>

### [Australian Reference Genome Atlas](https://arga.org.au/)

Australian biodiversity · gateway · [guide evidence for Australian Reference Genome Atlas](https://arga.org.au/user-guide/) · 2026-12-13

ARGA describes assembly reports that link to source archives. The earlier app hostname did not resolve in this pass.

1. Use the current app linked by ARGA. Choose Genome Assemblies and review the species report and data provider.
2. Follow the source download link. Preserve the upstream ID and check the submitted name for synonyms.

Use the provider's access rules. The index does not grant permissions over the original files.

<a name="site-b10k"></a>

### [B10K](https://b10k.genomics.cn/)

Bird diversity · gateway · [record evidence for B10K](https://www.ncbi.nlm.nih.gov/bioproject/PRJNA545868) · 2026-12-13

The family phase is linked to PRJNA545868. Other phases have additional project codes.

1. Look up the bird in the species database. Search the parent project and later B10K assembly projects such as PRJEB110064.
2. Use the assembly accession and release status for each species. Check for older drafts and revised scaffolds.

Check phase and publication conditions. Credit both the release and producing consortium.

<a name="site-bat1k"></a>

### [Bat1K](https://bat1k.com)

Bats · gateway · [index evidence for Bat1K](https://bat1k.com/species-database/) · 2026-12-13

The species table reports sequencing and assembly status. Prerelease data have separate collaboration rules.

1. Search the status list by species and follow any public project, GenomeArk or assembly links.
2. Find a publicly released version and its accession before acquiring files. Keep status-only entries as leads.

Use the Bat1K access policy for prerelease material. Do not assume that a status row is a release. [Supporting information for Bat1K](https://bat1k.com/access-policy/)

<a name="site-bge"></a>

### [Biodiversity Genomics Europe](https://biodiversitygenomics.eu/)

European species projects · gateway · [index evidence for Biodiversity Genomics Europe](https://biodiversitygenomics.eu/) · 2026-12-13

The program covers barcoding as well as reference genome sequencing.

1. Look for reference genome releases, then check ERGA and the relevant national project using the species name.
2. Use the accession in the genome note. Barcode and marker datasets do not qualify as nuclear assemblies.

Check the contributing project and the record-specific conditions.

<a name="site-bioplatforms"></a>

### [Bioplatforms Australia Data Portal](https://data.bioplatforms.com)

Australian sequencing initiatives · host · [files evidence for Bioplatforms Australia Data Portal](https://data.bioplatforms.com/api/3/action/package_show?id=bpa-tsi-genome-assembly-779542-v1) · 2026-12-13

A public CKAN record lists primary and secondary FASTAs for a little penguin assembly along with QC archives.

1. Search the initiative and assembly dataset type. Use package_show with the dataset ID to list resource names, dates and permissions.
2. Use the authorized resource link when eligible. Compare release IDs against INSDC and the public TSI bucket.

Metadata may be public while transfers require login or an embargo release. Respect the resource permissions. [Supporting information for Bioplatforms Australia Data Portal](https://data.bioplatforms.com/organization/pages/bioplatforms-australia/api-access)

<a name="site-blobtoolkit"></a>

### [BlobToolKit](https://blobtoolkit.genomehubs.org/)

Genome assembly quality reports · discovery · [index evidence for BlobToolKit](https://blobtoolkit.genomehubs.org/) · 2026-12-13

The resource describes quality assessment for eukaryotic assemblies and links a public viewer.

1. Search the viewer by taxon or assembly accession and note the exact version analyzed.
2. Use the cited assembly record for genome files. Retain QC and taxonomic plots as supporting information only.

Check the underlying deposit and the analysis terms separately.

<a name="site-ccgp"></a>

### [California Conservation Genomics Project](https://www.ccgproject.org/)

California biodiversity · gateway · [index evidence for California Conservation Genomics Project](https://hgdownload.soe.ucsc.edu/hubs/CCGP/index.html) · 2026-12-13

UCSC maintains a CCGP hub listing for reference assemblies.

1. Search the project and the CCGP assembly hub by species or accession.
2. Follow the versioned assembly link or use its source genome in NCBI. Exclude population read sets.

Check project publication conditions and upstream release terms.

<a name="site-cbp"></a>

### [Canadian BioGenome Project](https://earthbiogenome.ca/)

Canadian biodiversity · gateway · [guide evidence for Canadian BioGenome Project](https://earthbiogenome.ca/status.mhtml) · 2026-12-13

The indexed status table points to projects and archive records. The TLS connection to that page failed on review.

1. Find the species on the status table. Cross-check the project and specimen in GoaT or the public archives.
2. Follow a released genome accession. Target selection and sequencing progress do not count as assemblies.

Verify contributor and community conditions at the release.

<a name="site-catalan"></a>

### [Catalan Initiative for the Earth BioGenome Project](https://dades.biogenoma.cat/)

Catalan biodiversity · gateway · [record evidence for Catalan Initiative for the Earth BioGenome Project](https://www.ebi.ac.uk/ena/browser/view/PRJEB49670) · 2026-12-13

The project data page identifies a regional initiative and ENA project PRJEB49670.

1. Look up the project at ENA and check subprojects, names and specimens. The abbreviation CBP is ambiguous.
2. Follow released assembly records, keeping BioProject links for provenance.

Check consortium guidance and the release page for the individual assembly.

<a name="site-dtol"></a>

### [Darwin Tree of Life / Wellcome Sanger Tree of Life](https://portal.darwintreeoflife.org/)

Britain and Ireland · gateway · [index evidence for Darwin Tree of Life / Wellcome Sanger Tree of Life](https://portal.darwintreeoflife.org/data) · 2026-12-13

The portal separates submitted assemblies from raw data and genome notes.

1. Search the species and sample code under Data. Confirm the assembly stage, accession and associated genome note.
2. Follow the assembly links to ENA. Retain the alternative haplotype when available and preserve the exact version.

Check project release guidance and credit the sequencing and curation efforts. [Supporting information for Darwin Tree of Life / Wellcome Sanger Tree of Life](https://www.darwintreeoflife.org/faqs/2591-2/)

<a name="site-dnazoo"></a>

### [DNA Zoo](https://www.dnazoo.org/assemblies)

Chromosome-length scaffolding · host · [files evidence for DNA Zoo](https://dnazoo.s3.wasabisys.com/?list-type=2&prefix=Acinonyx_jubatus%2F&max-keys=200&delimiter=%2F) · 2026-12-13

The cheetah directory includes a Hi-C FASTA, README and layout files. Earlier revisions occupy a separate prefix.

1. Search the assemblies list or list the public Wasabi bucket by species. Inspect README.json for the input assembly and citation.
2. Use the released Hi-C genomic FASTA. Distinguish .hic maps and .assembly layouts from sequence. Check revisions and preliminary status.

DNA Zoo requests citation of its methods and the underlying genome sources. Check the current usage statement. [Supporting information for DNA Zoo](https://www.dnazoo.org/usage)

<a name="site-ebp"></a>

### [Earth BioGenome Project affiliates](https://www.earthbiogenome.org/)

Global eukaryote initiatives · discovery · [index evidence for Earth BioGenome Project affiliates](https://www.earthbiogenome.org/affiliated-project-networks) · 2026-12-13

The Earth BioGenome Project links national and taxon-focused networks.

1. Use the affiliated project directory and GoaT to identify the lead consortium for a clade or region.
2. Follow the consortium to an assembly accession or public release manifest. Avoid using target counts as file counts.

Apply the contributor's policy and record-specific conditions, including any local governance.

<a name="site-ebibio"></a>

### [EMBL-EBI Biodiversity Portal](https://www.ebi.ac.uk/biodiversity/)

Biodiversity project data · gateway · [guide evidence for EMBL-EBI Biodiversity Portal](https://www.ebi.ac.uk/about/news/announcements/the-global-biodiversity-portal-enabling-biodiversity-research-worldwide/) · 2026-12-13

The portal brings biodiversity projects together under EMBL-EBI.

1. Browse projects and species and filter to assembly data. Capture the project and specimen as well as the taxon.
2. Follow released accession links to ENA. Ignore records containing only reads or samples when looking for genomes.

Review contributor conditions and the relevant archive policy.

<a name="site-ergacommunity"></a>

### [ERGA Community Genomes](https://www.erga-biodiversity.eu/erga-satellite-genomes)

Related European projects · discovery · [index evidence for ERGA Community Genomes](https://www.erga-biodiversity.eu/erga-satellite-genomes) · 2026-12-13

The community page links regional initiatives, including the Catalan project, and GoaT.

1. Check associated projects and their current species pages as well as the central ERGA collection.
2. Follow each initiative to its released assembly or DOI. Deduplicate by accession across the two routes.

Review contributor-specific terms and publication status.

<a name="site-erga"></a>

### [European Reference Genome Atlas](https://portal.erga-biodiversity.eu/)

European reference genomes · gateway · [index evidence for European Reference Genome Atlas](https://portal.erga-biodiversity.eu/data_portal) · 2026-12-13

The ERGA portal offers separate metadata and data controls and links to genome notes.

1. Filter the data portal by taxon and assembly status. Include community and satellite projects where relevant.
2. Export metadata first. Follow the released assembly record and keep each accession version with its genome note.

Check the portal terms and contributor release status before use. [Supporting information for European Reference Genome Atlas](https://www.erga-biodiversity.eu/resources-1)

<a name="site-faang"></a>

### [FAANG Data Portal](https://data.faang.org/)

Farm animal studies · discovery · [index evidence for FAANG Data Portal](https://data.faang.org/api/dataset/PRJNA305081) · 2026-12-13

The public FAANG API documents record lists and individual datasets. Study records can lead to functional data aligned against an existing assembly.

1. Look up an animal or project accession such as PRJNA305081. Use the published record-detail pattern and trace the referenced study and sample to ENA.
2. Check the analysis type and reference accession. A run file, a functional annotation or an alignment alone does not establish a newly assembled genome.

Review consortium and original archive terms for the dataset. [Supporting information for FAANG Data Portal](https://dcc-documentation.readthedocs.io/en/master/api/)

<a name="site-fish10k"></a>

### [Fish10K](https://db.cngb.org/genomics/datasets/GDS0000019)

Fish diversity · gateway · [index evidence for Fish10K](https://db.cngb.org/genomics/datasets/GDS0000019) · 2026-12-13

Fish10K appears as a CNGBdb collection. Individual projects can also have CNP identifiers.

1. Search Fish10K, GDS0000019 and the taxon in the Genomics Data Portal. Inspect project and assembly records.
2. Trace the species to its released assembly manifest. Check CNSA and INSDC before treating it as a separate build.

Review the data-use notice for the project and any registration conditions. [Supporting information for Fish10K](https://db.cngb.org/cnsa/download/)

<a name="site-goat"></a>

### [Genomes on a Tree](https://goat.genomehubs.org/)

Eukaryotic species and project status · discovery · [index evidence for Genomes on a Tree](https://goat.genomehubs.org/api-docs) · 2026-12-13

GoaT provides a search interface and API documentation for project and assembly metadata.

1. Start with a taxon, expand to descendants and inspect project status, assembly identifier and level. Record which fields are estimates.
2. Follow individual assembly identifiers to release records. A taxon summary, genome-size estimate or target is insufficient.

Check GoaT attribution and underlying assembly terms.

<a name="site-genrefbr"></a>

### [GenRefBR / Genomics of Brazilian Biodiversity](https://genrefbr.itv.org)

Brazilian biodiversity · gateway · [index evidence for GenRefBR / Genomics of Brazilian Biodiversity](https://genrefbr.itv.org/plataforma/genomas-nucleares) · 2026-12-13

The portal has separate views for nuclear genomes and complete mitogenomes.

1. Open Genomas nucleares. Search by species or higher taxon, then record the original assembly ID.
2. Follow the source archive link and confirm a released genome. Keep organellar references separate.

Check the portal citation guidance and the license of the source data. [Supporting information for GenRefBR / Genomics of Brazilian Biodiversity](https://genrefbr.itv.org/termos-de-uso)

<a name="site-giga"></a>

### [Global Invertebrate Genomics Alliance](http://www.gigacos.org/)

Invertebrate project directory · discovery · [index evidence for Global Invertebrate Genomics Alliance](http://www.gigacos.org/) · 2026-12-13

GIGA points to a BioProject and GIGA-GoaT. It is separate from the GigaDB repository.

1. Search both portals by project, species and synonym.
2. Use a released assembly accession where one exists. Keep sequencing commitments as project leads.

Read project release and contributor expectations before reuse.

<a name="site-jgi"></a>

### [JGI](https://data.jgi.doe.gov/)

JGI eukaryote and legacy animal releases · host · [files evidence for JGI](https://files.jgi.doe.gov/search/?api_version=2&q=Metazoa&x=50) · 2026-12-13

The Metazoa search exposed six animal draft genomes twice, under project and analysis views. Files were marked PURGED.

1. Search the JGI file index by species, project or IMG taxon. Check the analysis entry and collapse repeated views by taxon and filename.
2. Look for a genomic .fna and matching GFF. Files marked PURGED need restoration. Leave sign-in, staging and transfer to an authorized user.

Check use status, embargo and the current JGI policy. Access status and usage permission are different fields. [Supporting information for JGI](https://jgi.doe.gov/data-policy-support/data-policy)

<a name="site-koala"></a>

### [Koala genome data on AWS](https://koalagenomes.s3.amazonaws.com/?list-type=2&prefix=&max-keys=200&delimiter=%2F)

Australian koala sequencing collection · gateway · [index evidence for Koala genome data on AWS](https://registry.opendata.aws/australasian-genomics/) · 2026-12-13

The root listing exposes a license agreement and a metadata CSV alongside sample folders.

1. Read the agreement and the metadata first. Identify which sample identifiers correspond to a released assembly, if any.
2. Require a named assembly and file-level evidence. Sample folders and raw reads are insufficient.

Check Koala_Licence_Agreement.pdf before collecting data. Do not extend the other Australian bucket's license to this one.

<a name="site-oceanomics"></a>

### [Minderoo OceanOmics public data](https://registry.opendata.aws/oceanomics/)

Marine vertebrates on AWS · host · [files evidence for Minderoo OceanOmics public data](https://github.com/Minderoo-OceanOmics-Centre-UWA/OceanOmics-OpenData/blob/master/aws-public-data.md) · 2026-12-13

The public species tree contains assembly_curated directories. Abudefduf sexfasciatus includes separate hap1 and hap2 FASTAs and assembly statistics.

1. List the minderoo-oceanomics bucket under species, scientific name and specimen ID. Follow assembly_curated. Keep specimen and haplotype separate.
2. Use only the listed curated nuclear genome key for the chosen file. The assembly_MT, evaluation and sequencing folders serve other purposes. Trace related releases via PRJNA1046164.

The registry lists CC BY 4.0. Review the bucket's data use and sharing policy and any sample conditions. Cite the provider and date.

<a name="site-nies"></a>

### [NIES Genome Database](https://www.nies.go.jp/genome/en/genome_list.html)

Japanese environmental model species and strains · host · [files evidence for NIES Genome Database](https://www.nies.go.jp/genome/genome_list.html) · 2026-12-13

The rendered list distinguishes ZIP links for genome FASTA from mRNA, CDS and annotation products.

1. Use the English list or find FASTA形式ゲノムデータ in Japanese. Record the strain and DDBJ accession range where given.
2. Use the genome ZIP only for the selected strain. Check whether it represents a mapped strain consensus or an independent assembly.

Read the data description and research attribution for that release.

<a name="site-ocean"></a>

### [Ocean Genomes](https://pmc.ncbi.nlm.nih.gov/articles/PMC12488967/)

Marine vertebrates · gateway · [record evidence for Ocean Genomes](https://pmc.ncbi.nlm.nih.gov/articles/PMC12488967/) · 2026-12-13

The project paper points to PRJNA1046164 and affiliated studies.

1. Search Ocean Genomes plus the species name. Open the umbrella project and look for assembly links in the subprojects.
2. Use the released genomic accession. Exclude barcode panels and SRA runs. Check specimen and project correspondence.

Review governance and any community notices described for the sample.

<a name="site-psyche"></a>

### [Project Psyche](https://www.projectpsyche.org)

European Lepidoptera · gateway · [index evidence for Project Psyche](https://www.projectpsyche.org/discover/) · 2026-12-13

Discover links the project species and progress pages, GoaT and EMBL-EBI releases.

1. Search the target list for the species. Cross-check the corresponding project in GoaT.
2. Use Genomes to find released records at EMBL-EBI. Keep priority and sequencing lists separate from assemblies.

Check consortium and archive release conditions.

<a name="site-chile"></a>

### [Proyecto 1000 Genomas Chile](http://1000genomas.cl/)

Native Chilean species · discovery · [index evidence for Proyecto 1000 Genomas Chile](http://1000genomas.cl/) · 2026-12-13

The project describes species selection including marine invertebrates.

1. Find a named native animal under the biodiversity initiative. Check Spanish common names against scientific names.
2. Search the taxon and project name in the literature and archives. Voting and target lists are early leads.

Check current project guidance and permissions for the source material.

<a name="site-gap"></a>

### [Sanger Genome After Party](https://gap.cog.sanger.ac.uk/Tree_of_Life/)

Tree of Life assembly analyses · discovery · [index evidence for Sanger Genome After Party](https://gap.cog.sanger.ac.uk/Tree_of_Life/) · 2026-12-13

The assembly catalog connects species and analyses to NCBI Datasets and GoaT.

1. Select the appropriate project and search Assemblies for the taxon, specimen or assembly identifier.
2. Follow the released accession and use the assembly report. Keep QC output as supporting evidence.

Check source data policy separately from analysis outputs. [Supporting information for Sanger Genome After Party](https://www.sanger.ac.uk/terms-of-use/)

<a name="site-tolqc"></a>

### [Sanger ToLQC](https://tolqc.cog.sanger.ac.uk/)

Tree of Life species reports · discovery · [index evidence for Sanger ToLQC](https://tolqc.cog.sanger.ac.uk/) · 2026-12-13

The site distinguishes the presence of a type of data from completion of a genome.

1. Choose the project and species. Read the assembly and sample fields in the report.
2. Check any assembly identifiers at ENA or NCBI. Keep unreleased sequencing status on a separate watch list.

Honor project and prepublication guidance. [Supporting information for Sanger ToLQC](https://www.sanger.ac.uk/terms-of-use/)

<a name="site-apes"></a>

### [Telomere-to-Telomere primate releases](https://github.com/marbl/Primates)

Nonhuman ape genomes · gateway · [files evidence for Telomere-to-Telomere primate releases](https://github.com/marbl/Primates) · 2026-12-13

The release guide links versioned assemblies of six ape species in GenomeArk and describes a mitochondrial sequence formatting update in NCBI.

1. Open Assembly releases. Choose species, version and release date. Read the tags for diploid, individual haplotypes and submission variants.
2. Follow the species link to the named GenomeArk location. Map each release to the corresponding GenBank version. Count independently phased sequences separately from repackaged copies.

Check the release-specific conditions, deposit record and publication. A code licence alone cannot establish data rights.

<a name="site-genomeark"></a>

### [VGP GenomeArk](https://www.genomeark.org)

Vertebrate Genome Project and partners · host · [files evidence for VGP GenomeArk](https://www.genomeark.org/genomeark-all/Abramis_brama.html) · 2026-12-13

The Abramis brama page distinguishes primary, alternate and mitochondrial releases. The curated directory lists genome FASTAs and statistics.

1. Search GenomeArk by binomial. Record the specimen code and inspect the assembly_curated prefix and species page together.
2. Select released primary and alternate FASTAs by date. Exclude intermediate scaffolds, mitochondrial files and QC reports from the nuclear inventory.

Check the applicable release period and project policy. Genome-wide analysis can be subject to a limited embargo. [Supporting information for VGP GenomeArk](https://vertebrategenomesproject.org/data-use-policies)

<a name="site-zoonomia"></a>

### [Zoonomia](https://zoonomiaproject.org)

Mammalian comparative genomics · gateway · [index evidence for Zoonomia](https://zoonomiaproject.org/the-data) · 2026-12-13

The data guide separates single-species assemblies from the large Cactus alignment and comparative tracks.

1. Use the mammalian tree to locate a species. Record the assembly label used for that alignment.
2. Follow the individual assembly link and compare it with the INSDC release. A HAL alignment or conservation track is not a genomic FASTA.

Check site conditions and data-provider attribution. [Supporting information for Zoonomia](https://zoonomiaproject.org/terms-conditions/)

## Marine invertebrates

<a name="site-aniseed"></a>

### [ANISEED](https://www.aniseed.fr)

Ascidians · gateway · [unresolved evidence for ANISEED](https://doi.org/10.1093/nar/gkz955) · 2026-12-13

The live site returned a maintenance response. Historical publications document the species browsers.

1. Use the publication and its assembly names to search the species in ANISEED, Tunome and INSDC.
2. Confirm a current genome manifest and associated gene set before acquiring files. Historical browser coverage can outlast public links.

Verify the original release and data permissions before using an archived link.

<a name="site-annelida"></a>

### [AnnelidaDB](https://www.annelidadb.com/)

Annelids · host · [index evidence for AnnelidaDB](https://www.annelidadb.com/download/) · 2026-12-13

The Genome table offers assembly and completeness fields. The Download Bar treats genomes, mitogenomes and symbionts separately.

1. Use Genome to select a species, export the metadata and check assembly level and source.
2. Under Genome downloads select the assembly and review the chosen files. Other download sections cover different data types.

Check release provenance and attribution on the species record. Verify access before requesting a package. [Supporting information for AnnelidaDB](https://www.annelidadb.com/user-guide/)

<a name="site-cephres"></a>

### [CephRes](https://www.cephalopodresearch.org/ceph_gdatab/)

Cephalopods · gateway · [guide evidence for CephRes](https://www.cephalopodresearch.org/ceph_gdatab/) · 2026-12-13

CephRes documents a browser and custom tracks. A whole-genome file was not established there.

1. Locate the species, browser build and cited release. Check the Euprymna portal for its source.
2. Use the cited repository for the genome. Table Browser exports may cover annotations or intervals only.

Review rights at the primary release.

<a name="site-compagen"></a>

### [Compagen Japan](https://compagen.unit.oist.jp/datasets.html)

Early-diverging animals and comparators · host · [index evidence for Compagen Japan](https://compagen.unit.oist.jp/datasets.html) · 2026-12-13

The dataset selector distinguishes whole-genome assemblies from shotgun reads and predicted models.

1. Choose a species code and the contig or scaffold assembly type in DataSets.
2. Use the corresponding multi-sequence FASTA. Confirm the version and assembly level independently.

Check the site's terms and originating dataset conditions. [Supporting information for Compagen Japan](https://compagen.unit.oist.jp/terms.html)

<a name="site-coraldb"></a>

### [CoralDB](https://www.coraldb.net/page/download/genomeDownload)

Stony corals · host · [files evidence for CoralDB](https://www.coraldb.net/downloadData/getGenomeDownloadTree) · 2026-12-13

The Coral Genome branch contains genomic FASTAs and version folders. Its file sizes are bytes.

1. Inspect the public file index. Use the local converter documented in this survey to preserve separate releases.
2. Follow the release folder's genome and GFF3 links. Exclude the algal branch and pooled UCE file. Confirm chromosome scale independently.

Trace the original study and terms for each species. The index supplies no general reuse permission.

<a name="site-crustadb"></a>

### [CRUSTADB](https://doi.org/10.59717/j.xinn-life.2024.100116)

Crustacean genomics · unclear · [guide evidence for CRUSTADB](https://doi.org/10.59717/j.xinn-life.2024.100116) · 2026-12-13

The paper describes a crustacean genomics platform. The host named in the paper could not be resolved.

1. Use the publication to identify source assemblies, then search by species and version in public archives.
2. Check a current institutional link before use. Treat data offered on request as restricted until permission is established.

The paper includes an availability statement. Review it together with each archive record.

<a name="site-deepomics"></a>

### [Deep Ocean Omics](https://deepoceanomics.org/)

Deep-sea organisms · gateway · [files evidence for Deep Ocean Omics](https://deepoceanomics.org/download.php) · 2026-12-13

The Download module specifies genome FASTA, gene sequences and GFF3 separately. The wider atlas also contains symbionts.

1. Select a named animal from the species tree. Check that the genome belongs to the host.
2. Use Download for genome sequence and match the annotation to the release. Verify the original paper and accession.

Check source release and redistribution conditions.

<a name="site-echinobase"></a>

### [Echinobase](https://download.echinobase.org/echinobase/Genomics/)

Echinoderms and a hemichordate · host · [files evidence for Echinobase](https://download.echinobase.org/echinobase/Genomics/Aplan1.0/) · 2026-12-13

The public Genomics directory lists 13 release folders, including two absent from the shorter site list.

1. Use the accessible version links in the survey guide. Inspect the folder name, species and chromosome naming variants.
2. Choose the genomic FASTA and matching annotation from one folder. Check whether variants only rename sequence identifiers.

Read Terms and Conditions of Use and the assembly-specific publication notes. No blanket redistribution license was confirmed. [Supporting information for Echinobase](https://www.echinobase.org/echinobase/static-echinobase/aboutMOD.jsp)

<a name="site-echinodb"></a>

### [EchinoDB](https://echinodb.uncc.edu/)

Echinoderms · gateway · [record evidence for EchinoDB](https://echinodb.uncc.edu/) · 2026-12-13

The landing page announced closure for 16 December 2026. The sea urchin section uses a Lytechinus variegatus assembly.

1. Look up the genome in the database paper and compare its version with Echinobase Lvar3.0.
2. Trace the cited release to Lvar_3.0 and check the Echinobase version directory. The Zenodo supplement contains code, manuals and a table.

Verify rights with the original producer. The shutdown notice applies to EchinoDB, a separate service from Echinobase. [Supporting information for EchinoDB](https://pmc.ncbi.nlm.nih.gov/articles/PMC9590158/)

<a name="site-euprymna"></a>

### [Euprymna genome portal](https://metazoa.csb.univie.ac.at/)

Squid, octopus and nautilus · gateway · [record evidence for Euprymna genome portal](https://metazoa.csb.univie.ac.at/datasets) · 2026-12-13

The Datasets page directs different species to Figshare, NCBI and GigaDB.

1. Start with the species page. Use the dataset links to locate the paper and repository for that assembly.
2. Keep the upstream DOI and build identifier. Check whether the release is a chromosome assembly or an earlier scaffold set.

Follow each provider's terms and publication notes.

<a name="site-modb"></a>

### [Mollusca mitochondrial genome database](https://pmc.ncbi.nlm.nih.gov/articles/PMC8435058/)

Molluscan organelle sequences · discovery · [related evidence for Mollusca mitochondrial genome database](https://pmc.ncbi.nlm.nih.gov/articles/PMC8435058/) · 2026-12-13

The MODB paper explicitly concerns mitochondrial genomes.

1. Check molecule type before using an apparent whole genome result for a mollusc.
2. Use for organelle provenance only. For nuclear assemblies search the two MolluscDB resources and the original projects.

Review each referenced release's terms.

<a name="site-mollusc2"></a>

### [MolluscDB 2.0](http://mgbase.qnlm.ac/)

Molluscs at mgbase.qnlm.ac · unclear · [guide evidence for MolluscDB 2.0](https://pmc.ncbi.nlm.nih.gov/articles/PMC11701707/) · 2026-12-13

The 2.0 paper describes 88 high-quality genomes and a much larger mitochondrial collection. The live shell did not establish file paths.

1. Start at the paper and its species table. Track the database by domain as well as name.
2. Look for nuclear assemblies in the download section. Resolve source accessions individually if the page needs scripts.

Look up individual contributor terms. The article license covers the publication.

<a name="site-molluscorg"></a>

### [MolluscDB at molluscdb.org](https://www.molluscdb.org/)

Molluscan comparative genomics · unclear · [guide evidence for MolluscDB at molluscdb.org](https://pmc.ncbi.nlm.nih.gov/articles/PMC8059625/) · 2026-12-13

A separate paper describes a MolluscDB at this domain. Its site and download server timed out during review.

1. Use the publication to trace the species pages and download host. Keep this service distinct from mgbase.qnlm.ac.
2. If the service is unavailable, use the cited assemblies and their original repositories. Do not guess paths.

Look up each underlying assembly license and citation.

<a name="site-capitella"></a>

### [NHGRI Capitella Genome Project](https://research.nhgri.nih.gov/capitella/)

Capitella teleta · host · [files evidence for NHGRI Capitella Genome Project](https://research.nhgri.nih.gov/capitella/downloads.html) · 2026-12-13

The site identifies a Micro-C update and distinguishes nuclear genome FASTA from mitochondrial, transcript and protein products.

1. Open Downloads and read the release and masking description above the table.
2. Select the FASTA for Nuclear genome assembly and the nuclear annotation from the same release. Check the archive equivalent.

Read the Public Domain Notice and Reference link and the indicated project citation.

<a name="site-hydra2"></a>

### [NHGRI Hydra 2.0](https://research.nhgri.nih.gov/hydra/download/)

Legacy Hydra release · unclear · [related evidence for NHGRI Hydra 2.0](https://research.nhgri.nih.gov/hydra/download/) · 2026-12-13

The indexed download page describes Augustus gene models. The live page returned a service error.

1. Search Hydra 2.0 with the strain and genome version and check the publication.
2. Distinguish nucleotide sequences for gene models from the underlying genome. Try the strain-specific assembly in a public archive.

Check the underlying data release and notice.

<a name="site-hydraaep"></a>

### [NHGRI HydraAEP](https://research.nhgri.nih.gov/HydraAEP/)

Hydra · gateway · [record evidence for NHGRI HydraAEP](https://research.nhgri.nih.gov/HydraAEP/) · 2026-12-13

The AEP page distinguishes a chromosome-level Hydra vulgaris genome and an H. oligactis draft.

1. Choose the species and strain in the project browser. Compare the study version with subsequent releases.
2. Use the original assembly record if available. Confirm what a scripts and data archive contains before requesting it.

Check institutional conditions and the originating study. No individual genome file was inspected.

<a name="site-hydractinia"></a>

### [NHGRI Hydractinia project](https://research.nhgri.nih.gov/hydractinia/)

Colonial hydroids · host · [files evidence for NHGRI Hydractinia project](https://research.nhgri.nih.gov/hydractinia/) · 2026-12-13

The project menu lists Genome Assembly separately from Assembled Transcripts, Gene Models and Mitochondrial.

1. Identify the species in the project release and read the associated publication.
2. Use the link labeled Genome Assembly. The site's dl=fa label means functional annotation. Record species and WGS project for comparison.

Check the project notice and cite the specific assembly release. [Supporting information for NHGRI Hydractinia project](https://pmc.ncbi.nlm.nih.gov/articles/PMC11067881/)

<a name="site-mnemiopsis"></a>

### [NHGRI Mnemiopsis Genome Project](https://kona.nhgri.nih.gov/mnemiopsis/)

Ctenophores · host · [index evidence for NHGRI Mnemiopsis Genome Project](https://kona.nhgri.nih.gov/mnemiopsis/) · 2026-12-13

The project page gives genome, transcriptome, protein and mitochondrial downloads distinct labels.

1. Choose the Genome entry and record the stated Mnemiopsis leidyi release.
2. Use the whole-genome file after verifying the release. Avoid mistaking transcripts or the mitochondrial sequence for the assembly.

Check the project's data use guidance and paper.

<a name="site-oist"></a>

### [OIST Marine Genomics Unit genome portal](https://marinegenomics.oist.jp/gallery)

Marine invertebrates · gateway · [record evidence for OIST Marine Genomics Unit genome portal](https://doi.org/10.1093/dnares/dsaf017) · 2026-12-13

The indexed gallery and paper identify phased Acropora builds. The live portal returned a service error during the earlier check.

1. Search the gallery by species, version and Ref or Alt. For A. digitifera check 3.2. For A. tenuis check 2.2.
2. Check the release page and publication for currently available genome files. Preserve both haplotypes and their own gene sets.

Confirm file access and the project's release conditions. Avoid guessing filenames when a portal is offline.

<a name="site-oyster"></a>

### [OysterDB](https://ngdc.cncb.ac.cn/databasecommons/database/id/9327)

Ostreidae · unclear · [guide evidence for OysterDB](https://pubmed.ncbi.nlm.nih.gov/38822152/) · 2026-12-13

The publication and Database Commons describe oyster genomes and annotations. The listed service did not resolve.

1. Use the paper and Database Commons record 9327 to recover names of included species and original projects.
2. Trace each assembly to the cited archival release. Recheck official project announcements before using a changed domain.

Check source-specific terms and attribution.

<a name="site-reef"></a>

### [reefgenomics.org](http://reefgenomics.org)

Corals and sea anemones · host · [files evidence for reefgenomics.org](http://ahem.reefgenomics.org/download/) · 2026-12-13

The project sitemap leads to species-specific download pages. Some projects offer only fragments or browser views.

1. Open the sitemap and follow the species or strain. Verify the genome, fragment or annotation label.
2. Use the matching genome and gene set only from a verified release. Prefer a stable repository copy when a link is HTTP-only.

Check each project's terms. Leave authenticated pages to the owner. [Supporting information for reefgenomics.org](http://reefgenomics.org/sitemap.html)

<a name="site-shenrich"></a>

### [ShEnrich](https://bioinfo.ciba.res.in/shenrich/)

Penaeid shrimp · discovery · [related evidence for ShEnrich](https://pmc.ncbi.nlm.nih.gov/articles/PMC13721321/) · 2026-12-13

The shrimp analysis portal covers five species. The paper identifies RefSeq inputs including GCF_042767895.1.

1. Use the reference list in Genome data acquisition. Distinguish each species and release.
2. Trace the listed accession to the original assembly report. Keep enrichment resources separate from genomic data.

Check both the original reference and the portal terms.

<a name="site-tunome"></a>

### [Tunome](https://ciona.bpni.bio.keio.ac.jp/Tunome/Latest/)

Tunicates · gateway · [index evidence for Tunome](https://ciona.bpni.bio.keio.ac.jp/Tunome/Latest/) · 2026-12-13

The integrated database reports 42 assemblies from 39 species and offers a genome browser.

1. Choose the species and compare assembly versions and annotation evidence in the browser.
2. Trace a named assembly back to its release. Confirm the genomic file or accession rather than exporting a small interval.

Check the release-specific source and citation. Browser availability alone does not grant redistribution rights.

## Insects and other invertebrates

<a name="site-nematodes"></a>

### [959 Nematode Genomes](https://www.nematodes.org/)

Nematodes · discovery · [index evidence for 959 Nematode Genomes](https://www.nematodes.org/species-list/) · 2026-12-13

A species list identifies community sequencing projects and leads.

1. Search the species list, then follow project links and published accessions.
2. Look for completed assemblies in WormBase ParaSite and INSDC. Skip targets lacking a release.

Use the originating project's conditions and credit.

<a name="site-aphids"></a>

### [Aphidinae comparative genomics resource](https://zenodo.org/records/5908005)

Aphidinae · host · [files evidence for Aphidinae comparative genomics resource](https://doi.org/10.5281/zenodo.5908005) · 2026-12-13

The assembly spreadsheet labels eight chromosome-scale builds in a shared release.

1. Read Table 1 before using the archive. Match species, clone and version with BIPAA and INSDC.
2. Use the archive manifest to select the intended genome from Frozen_release.zip. Distinguish new assemblies from annotation updates.

The reviewed release is CC BY 4.0 and requests citation.

<a name="site-bdgp"></a>

### [Berkeley Drosophila Genome Project](https://www.fruitfly.org/sequence/dlMfasta.shtml)

Historical Drosophila releases · host · [index evidence for Berkeley Drosophila Genome Project](https://www.fruitfly.org/sequence/dlMfasta.shtml) · 2026-12-13

The legacy page still lists older sequence releases and carries a retirement notice.

1. Use the release number to identify an historical build, then check FlyBase archives for the same release.
2. Prefer a maintained release archive. Only use historical sequence for a study requiring that exact build.

Check release citation, redistribution and availability at the archive.

<a name="site-bipaa"></a>

### [BIPAA](https://bipaa.genouest.org/is/)

Insect genome projects · host · [files evidence for BIPAA](https://bipaa.genouest.org/is/aphidbase/myzus_persicae/downloads/) · 2026-12-13

The Myzus page lists a clone G006 assembly. Public species pages can expose several builds and annotation sets.

1. Find a species on BIPAA, then select Downloads and compare the assembly folders and clone labels.
2. Use the FASTA inside the chosen assembly folder and the annotation for the same build. Check for copies in study deposits.

Some projects require authorization. Stop at a sign-in prompt and check rights on each release.

<a name="site-caendr"></a>

### [Caenorhabditis Natural Diversity Resource](https://caendr.org/)

Wild nematode strains · gateway · [index evidence for Caenorhabditis Natural Diversity Resource](https://caendr.org/data/data-release) · 2026-12-13

Species-specific data releases and browsers are available. A release may concern variants instead of a new reference.

1. Select the species and data release. Read the reference genome name in its documentation.
2. Trace the cited reference or strain assembly. Treat genotype panels and variants as supporting data.

Check release attribution and access conditions.

<a name="site-drosgb"></a>

### [DrosGB](https://www.drosgb.com/fileindex/?table=genome)

Drosophilid flies · mirror · [files evidence for DrosGB](https://www.drosgb.com/fileindex/?table=genome) · 2026-12-13

The genome download table names GCF-labelled genome ZIP and GFF pairs, including Drosophila albomicans.

1. Search by binomial and assembly accession on the genome tab. Preserve the GCF version.
2. Check the ZIP contents and the original RefSeq accession. Match the annotation to the same ID.

Review site and upstream terms. Count the version once across mirrors.

<a name="site-flybase"></a>

### [FlyBase](https://flybase.org)

Drosophila · host · [index evidence for FlyBase](https://s3ftp.flybase.org/genomes/) · 2026-12-13

The S3-backed FTP site separates species and release directories. Bulk exports also contain database dumps.

1. Use Bulk Data, then select the species, exact release and FASTA directory.
2. Choose the full chromosome or reference sequence set. Exclude CDS, transcript and protein files. Check older releases for historical work.

Read the FlyBase citation and data-use instructions. Compare non-melanogaster builds with their original accession. [Supporting information for FlyBase](https://flybase.org/downloads/bulkdata)

<a name="site-cricket"></a>

### [Gryllus bimaculatus genome portal](https://gbimaculatusgenome.bio.edu.pl/)

Two-spotted cricket · host · [files evidence for Gryllus bimaculatus genome portal](https://gbimaculatusgenome.bio.edu.pl/) · 2026-12-13

The Download Data panel distinguishes the original genome from a new chromosome-scale version. The application warns that its other tools may still use the earlier build.

1. Choose the assembly by publication and release. Look for Whole Genome and the new version notice.
2. Use the version-specific genome FASTA and associated GFF3. Check release consistency before using coordinates from the browser.

Check release-specific terms and the cited publications.

<a name="site-heliconius"></a>

### [Heliconius synteny collection](https://zenodo.org/records/4708442)

Butterfly comparative assemblies on Zenodo · host · [files evidence for Heliconius synteny collection](https://doi.org/10.5281/zenodo.4708442) · 2026-12-13

The deposit describes reference-guided assemblies for 16 species and lists finalAssembly FASTAs.

1. Search by the species abbreviation, haplotype label and assembly stage. Read the gap and ordering conventions.
2. Choose the final nuclear file for a specific sample. Preserve its reference-guided status and ancestral draft information.

Check the specific record license and cite both source and derived assemblies.

<a name="site-hgd"></a>

### [Hymenoptera Genome Database](https://hymenoptera.elsiklab.missouri.edu)

Bees, ants, wasps and sawflies · host · [files evidence for Hymenoptera Genome Database](https://hymenoptera.elsiklab.missouri.edu/genome_fasta) · 2026-12-13

HGD lists compressed genome FASTAs that use the browser's sequence IDs.

1. Choose Genome FASTA Files from Downloads and check the species, build and identifier convention.
2. Use the genome FASTA and matching GFF. Keep protein and CDS exports separate. Compare browser IDs against archive names.

Review the species publication and HGD attribution requirements.

<a name="site-arthropodlist"></a>

### [i5K sequenced arthropod genomes](https://i5k.github.io/arthropod_genomes_at_ncbi)

Arthropod archive inventory · discovery · [index evidence for i5K sequenced arthropod genomes](https://i5k.github.io/arthropod_genomes_at_ncbi) · 2026-12-13

A separate i5K table summarizes arthropod projects deposited in public sequence archives.

1. Search the table by scientific name or Genome ID and compare dates with the current archive.
2. Follow the cited assembly or project. Count an archive release once across i5K and INSDC.

Check archive terms and any project notes.

<a name="site-i5k"></a>

### [i5k Workspace at NAL](https://i5k.nal.usda.gov)

Arthropods · host · [index evidence for i5k Workspace at NAL](https://i5k.nal.usda.gov/data-downloads) · 2026-12-13

The USDA file browser distinguishes genome, gene set and sequencing resources for community projects.

1. Find the organism in the i5k file browser. Check the associated species page for an accession and publication status.
2. Select the genome assembly release and matching annotation files. Check USDA project links and Ag Data Commons for duplicates.

The browser flags unpublished data. Check the applicable sharing agreement and contact instructions before reuse.

<a name="site-insectbase"></a>

### [InsectBase 2.0](http://v2.insect-genome.com/api/organisms/)

Insects · gateway · [record evidence for InsectBase 2.0](http://v2.insect-genome.com/api/organisms/?genomeLevel=Chromosome) · 2026-12-13

The public organism catalog reports levels and source identifiers. A sequence count can include scaffolds.

1. Filter the organism API by genomeLevel=Chromosome and also inspect Complete Genome rows. Save the source accession or DOI.
2. Follow each versioned identifier at NCBI or ENA. Keep unmatched IDs as found. IBG_00081 illustrates a GCA and GCF version discrepancy.

Check portal and source licenses separately. The resource paper links CC BY-NC 4.0. [Supporting information for InsectBase 2.0](https://doi.org/10.1093/nar/gkab1090)

<a name="site-kaiko"></a>

### [KAIKObase](https://kaikobase.dna.naro.go.jp/KAIKObase_download.html)

Silkworm strains · host · [files evidence for KAIKObase](https://kaikobase.dna.naro.go.jp/KAIKObase_download.html) · 2026-12-13

The download table lists p50T and Nichi01 genomic FASTAs. A corrected Nichi01 file is specifically marked.

1. Choose the strain and read the chromosome 24 correction note for Nichi01.
2. Follow Genome assembly and the matching GFF3. Preserve the fixed version label and compare the p50T file with SilkBase.

Check NARO terms and the cited publication for that strain.

<a name="site-lepbase"></a>

### [LepBase](https://www.lepbase.org/)

Butterflies and moths · gateway · [record evidence for LepBase](https://www.lepbase.org/sources) · 2026-12-13

The current GenomeHubs source list points to INSDC assemblies. Historical builds need separate checks.

1. Select assembly as result, NCBI as taxonomy and query tax_tree(Lepidoptera). Export the versioned accession.
2. Retrieve the release by accession. Treat older project labels without an accession as unresolved until a manifest establishes the build.

Check source attribution and the upstream archive record. [Supporting information for LepBase](https://www.lepbase.org/help/api)

<a name="site-monarch"></a>

### [MonarchBase](http://monarchbase.umassmed.edu/)

Monarch butterfly · unclear · [guide evidence for MonarchBase](https://pubmed.ncbi.nlm.nih.gov/23143105/) · 2026-12-13

A legacy publication documents genome releases. The site connection failed during review.

1. Search the assembly label and Danaus plexippus with the paper DOI or title. Compare historical names in LepBase and INSDC.
2. Prefer a documented, version-matched release. Do not construct a download URL from an old filename.

Verify current access and source conditions.

<a name="site-planmine"></a>

### [PlanMine](https://planmine-v4.mpinat.mpg.de/planmine/aspect.do?name=Genomes)

Planarians · gateway · [files evidence for PlanMine](https://planmine-v4.mpinat.mpg.de/planmine/aspect.do?name=Genomes) · 2026-12-13

The v4 Genomes page lists four NCBI haplotypes and an earlier genome. The legacy portal failed its TLS check.

1. Start at v4. Compare strain, haplotype and version against the legacy release descriptions.
2. Use the linked release or accession. Check gene predictions separately and retain both haplotypes for each strain.

Review the model and genome releases separately. Verify reuse permissions before redistribution.

<a name="site-planosphere"></a>

### [Planosphere](https://planosphere.stowers.org/chromosome)

Schmidtea mediterranea · host · [record evidence for Planosphere](https://planosphere.stowers.org/analysis/35) · 2026-12-13

Indexed methods describe smed_chr_ref_v1 from the S2 line. The retired SmedGD collection also identifies three earlier releases.

1. Open Methods and Downloads from Chromosomes. Compare the assembly name with PlanMine and SIMRbase.
2. Use the explicitly labelled assembly FASTA when accessible. Live access remains unverified.

Check project conditions and publication status. Do not automate through verification prompts.

<a name="site-silkbase"></a>

### [SilkBase](https://silkbase.ab.a.u-tokyo.ac.jp/cgi-bin/index.cgi)

Silkworm and related moths · host · [index evidence for SilkBase](https://silkbase.ab.a.u-tokyo.ac.jp/cgi-bin/index.cgi) · 2026-12-13

The site advertises Bombyx genome releases alongside transcript data and provides a Download control.

1. Select the species and release on SilkBase. Compare the genome label with KAIKObase.
2. Use a named genome assembly file. Separate transcriptomic and predicted protein exports.

Review the project terms and cite the matching release. [Supporting information for SilkBase](https://pmc.ncbi.nlm.nih.gov/articles/PMC9216573/)

<a name="site-silkmeta"></a>

### [SilkMeta via Database Commons](https://ngdc.cncb.ac.cn/databasecommons/database/id/9333)

Silkworm pan-genome · discovery · [guide evidence for SilkMeta via Database Commons](https://pubmed.ncbi.nlm.nih.gov/37941143/) · 2026-12-13

Database Commons describes a pan-genome resource for the 1K Silkworm Genome Project. Availability of individual assembly files remains unverified.

1. Use the database record and linked paper. Search for the strain or project, then follow the release and submission details.
2. Check whether the selected release provides linear genomic FASTAs per strain, graph data or a single reference. Compare against SilkBase and KAIKObase.

Use the individual project's terms. Check release and redistribution rights.

<a name="site-simr"></a>

### [SIMRbase](https://simrbase.stowers.org)

Stowers projects across animal phyla · gateway · [record evidence for SIMRbase](https://genomes.stowers.org/pacificlamprey) · 2026-12-13

Indexed project pages identify genome filenames, including female and male Pacific lamprey builds. Live controls requested verification.

1. Use the eight project descriptions and filenames in the survey guide. Check versioned archive records independently. Some RefSeq versions have been suppressed.
2. Check the current project and ask the provider for an accessible, versioned manifest where controls are inaccessible.

Review site terms, project-specific data rights and sea lamprey embargo information. Do not bypass verification. [Supporting information for SIMRbase](https://www.stowers.org/disclosures?tab=terms-of-use)

<a name="site-tardibase"></a>

### [Tardibase](https://tardibase.org/)

Tardigrades · gateway · [record evidence for Tardibase](https://tardibase.org/) · 2026-12-13

The interactive catalog links to assembly accessions including GCA_062094816.1. It also lists sequencing runs.

1. Search the species in the assembly table. Distinguish release level from sequencing project status.
2. Follow the GCA or GCF link to its versioned release. A run identifier alone is insufficient.

Check the cited archive and the original study.

<a name="site-tardigraph"></a>

### [Tardigraph](https://tardigraph.meow-meow.io/data/)

Tardigrades · gateway · [index evidence for Tardigraph](https://tardigraph.meow-meow.io/data/) · 2026-12-13

The data inventory separates genome assemblies from mitochondrial genomes and links to DNA Zoo.

1. Use the species and dataset tables to follow the cited deposits.
2. Compare release IDs with DNA Zoo and INSDC. Exclude maps, markers and derived gene sets from assembly counts.

Apply source-specific terms and verify references independently.

<a name="site-vectorbase"></a>

### [VEuPathDB / VectorBase](https://vectorbase.org/)

Arthropod reference genomes · gateway · [guide evidence for VEuPathDB / VectorBase](https://vectorbase.org/vectorbase/app/downloads.learn) · 2026-12-13

The download guide distinguishes downloadable datasets by organism. The live application required rendering.

1. Use the Data menu and Download Data Files. Filter to animal genomes, assembly name and release.
2. Trace the genome sequence for the selected release and its source archive. Check current availability before scripting.

Read the current data release policy and contributor restrictions. [Supporting information for VEuPathDB / VectorBase](https://vectorbase.org/vectorbase/app/static-content/dataSubmissionReleasePolicy.html)

<a name="site-parasite"></a>

### [WormBase ParaSite](https://parasite.wormbase.org/info/Getting_started/downloads.html)

Helminths and related species · host · [guide evidence for WormBase ParaSite](https://parasite.wormbase.org/info/Getting_started/downloads.html) · 2026-12-13

The download guide identifies separate unmasked, masked, transcript, CDS and protein FASTA files. The main page failed during review.

1. Filter the release file table by species and BioProject. Record the release and strain.
2. Select the raw genome FASTA or an explicitly requested masked copy, plus the matching annotation. Verify an accessible archive first.

Check WormBase ParaSite release attribution and upstream data terms.

## Vertebrate resources

<a name="site-axolotl"></a>

### [Axolotl-omics](https://www.axolotl-omics.org/assemblies)

Axolotl genome versions · host · [files evidence for Axolotl-omics](https://www.axolotl-omics.org/assemblies) · 2026-12-13

The assemblies page separates the v6.0-DD and v3.0.0 genome assemblies and provides download instructions.

1. Use Assemblies and open the release-specific details. Record the version and paper.
2. Use the listed whole-assembly download or linked archive release. Check that any liftovers and annotations target that build.

Review release-specific acknowledgments and any use conditions on external hosts.

<a name="site-bovine"></a>

### [Bovine Genome Database](https://bovinegenome.elsiklab.missouri.edu/)

Cattle references · mirror · [record evidence for Bovine Genome Database](https://bovinegenome.elsiklab.missouri.edu/downloads/ARS-UCD2.0) · 2026-12-13

The ARS-UCD2.0 page identifies GCF_002263795.3 and describes a chromosome identifier conversion.

1. Use Reference Genome History and select the version under Downloads.
2. For the original assembly follow the cited NCBI directory. Check identifier mapping before combining with BovineMine or browser tracks.

Check source and annotation conditions separately.

<a name="site-caribou"></a>

### [CaribouGenome](https://www.caribougenome.ca/resources/)

Caribou reference · host · [files evidence for CaribouGenome](https://www.caribougenome.ca/resources/) · 2026-12-13

The resources page labels a chromosome-scale reference published in 2023, with separate FASTA and annotation links.

1. Find Reference genome and annotation. Check the assembly publication and individual.
2. Use the FASTA assembly link and its companion annotation. Keep the raw-read BioProjects as provenance.

Check the current terms for the data and conservation material before reuse.

<a name="site-nextgen"></a>

### [Ensembl NextGen](https://projects.ensembl.org/nextgen/)

Wild sheep and goat · host · [files evidence for Ensembl NextGen](https://ftp.ebi.ac.uk/pub/databases/nextgen/ovis/assembly/mouflon.Oori1.PRJEB3141/README_assembly_oori1) · 2026-12-13

The de novo assemblies section lists Oori1 for mouflon and Caeg1 for bezoar, each with plain and repeat-masked scaffold files. Both project READMEs cite GenBank.

1. Use the de novo table, then More assembly information. Look for PRJEB3141 and PRJEB3140. Check both the project name and NCBI taxon label.
2. Select the unmasked assembly FASTA for a primary release. Keep the soft-masked form with that release. Avoid substituting the contig file or a domestic-species alignment.

Ensembl notes that third-party conditions may apply. Check the project and original deposits. [Supporting information for Ensembl NextGen](https://www.ensembl.org/info/about/legal/disclaimer.html)

<a name="site-fishdb"></a>

### [FishDB](http://fishdb.ihb.ac.cn/)

Fish genomes and related datasets · unclear · [guide evidence for FishDB](https://pmc.ncbi.nlm.nih.gov/articles/PMC7670658/) · 2026-12-13

The paper reports 233 genomes, including 11 generated by the authors. The live site timed out.

1. Use the paper's supplementary tables S1 and S2 to separate prior releases and new material.
2. Look up each assembly in its cited archive. Exclude the much larger mitochondrial collection and the transcriptome sets.

Check accession-specific terms. Treat the paper as historical evidence.

<a name="site-grc"></a>

### [Genome Reference Consortium](https://www.ncbi.nlm.nih.gov/grc/)

Curated vertebrate references · gateway · [record evidence for Genome Reference Consortium](https://www.ncbi.nlm.nih.gov/grc/zebrafish) · 2026-12-13

The GRC lists assembly releases and separate genome issues for model species including mouse and zebrafish.

1. Open the organism's Assembly Data page and record build, patch level and accession.
2. Use the linked archive report for the complete release and assembly units. Keep patches and alternative loci distinct from the primary assembly.

Review the source archive and release attribution.

<a name="site-mgi"></a>

### [Mouse Genome Informatics](https://www.informatics.jax.org/downloads/reports/index.html)

Mouse genes and features · discovery · [related evidence for Mouse Genome Informatics](https://www.informatics.jax.org/downloads/reports/index.html) · 2026-12-13

The inspected downloads are data reports on genes, phenotypes and other features.

1. Use gene locations and strain information to identify the relevant reference release.
2. Follow a cited assembly to the mouse project, GRC or archive. Do not use a feature report as DNA.

Check report attribution and the source project's data terms.

<a name="site-cetaceans"></a>

### [NOAA Cetacean Genomes Project](https://www.fisheries.noaa.gov/international/science-data/cetacean-genomes-project)

Whales, dolphins and porpoises · gateway · [index evidence for NOAA Cetacean Genomes Project](https://www.fisheries.noaa.gov/resource/data/cetacean-genomes-data-and-analysis-resources) · 2026-12-13

NOAA lists partner projects, genome archives and analysis resources for cetaceans.

1. Follow Genomes Data and Analysis Resources and search both current and historical species names.
2. Check the GenomeArk object listing or the referenced assembly report. Trace hub copies back to the same individual.

Read the contributor-specific publication and use conditions in the resource guide.

<a name="site-ratgd"></a>

### [Rat Genome Database](https://download.rgd.mcw.edu/data_release/RAT/)

Rat data release reports · discovery · [related evidence for Rat Genome Database](https://download.rgd.mcw.edu/data_release/RAT/) · 2026-12-13

The RAT release directory includes GENES_RAT.txt and STRAINS.txt among the data reports.

1. Use report headers for strain and coordinate system clues. RGD also names a ruminant database.
2. Look up the matching rat reference at GRC or the originating archive. This directory did not establish a genome FASTA.

Check RGD terms for reports and upstream assembly policies.

<a name="site-ruminants"></a>

### [Ruminant Genome Database](https://animal.nwsuaf.edu.cn/)

Ruminant comparative genomics · gateway · [index evidence for Ruminant Genome Database](https://ngdc.cncb.ac.cn/databasecommons/database/id/7968) · 2026-12-13

The animal data portal lists Ruminant Genome Database. The older RGD path redirects.

1. Use the full database name in the host directory or Database Commons record 7968. RGD also names a rat resource.
2. Trace the species and assembly in the linked paper or release. Verify a genomic file before collecting a record.

Check the originating project for citation and reuse rules.

<a name="site-salsite"></a>

### [Sal-Site](https://ambystoma.as.uky.edu/genome-resources)

Ambystoma genetic resources · gateway · [related evidence for Sal-Site](https://ambystoma.as.uky.edu/genome-resources) · 2026-12-13

The genomic resources page includes a genome browser and a V4.0 transcriptome assembly.

1. Check which molecule is described under each assembly label.
2. Follow a named genome build to its original project or Axolotl-omics. Exclude the transcriptome from nuclear candidates.

Check contributor terms for the selected release.

<a name="site-salmobase"></a>

### [Salmobase](https://salmobase.org/)

Salmonids · gateway · [files evidence for Salmobase](https://salmobase.org/genomes/AtlanticSalmon/Ssal_v3.1/overview) · 2026-12-13

The Atlantic salmon overview lists Ssal_v3.1, two additional long-read assemblies and a genome FASTA link to Ensembl.

1. Open Genomes, select species and assembly, then record the accession and reference name.
2. Follow Genome fasta file. Record the Ensembl release and cross-check its sequence names against the chosen annotation.

Read both contributor and upstream release terms.

<a name="site-sangermouse"></a>

### [Sanger Mouse Genomes Project](https://www.sanger.ac.uk/data/mouse-genomes-project/)

Laboratory and wild mouse strains · gateway · [index evidence for Sanger Mouse Genomes Project](https://www.sanger.ac.uk/data/mouse-genomes-project/) · 2026-12-13

The project page links assembled genomes, strain-specific annotation and sequencing resources.

1. Start at Assembled Genomes. Search by strain and specify the release year.
2. Follow each assembly record or FTP index and verify both strain and reference version. Retain alternate releases.

Check the project data policy and the specific dataset. [Supporting information for Sanger Mouse Genomes Project](https://www.sanger.ac.uk/terms-of-use/)

<a name="site-sangerfish"></a>

### [Sanger Zebrafish Genome Project](https://www.sanger.ac.uk/data/zebrafish-genome-project/)

Danio and related fish · gateway · [record evidence for Sanger Zebrafish Genome Project](https://www.sanger.ac.uk/data/zebrafish-genome-project/) · 2026-12-13

The page covers GRCz11 and additional assemblies for zebrafish strains and related species.

1. Distinguish the named reference from the Danioninae sequencing projects and strain collections.
2. Use the linked assembly or project record. Resolve each released accession in the archives and select genomic DNA.

Check the data policy for the specific release. [Supporting information for Sanger Zebrafish Genome Project](https://www.sanger.ac.uk/terms-of-use/)

<a name="site-squalomix"></a>

### [Squalomix](https://squalomix.github.io/selected-species/)

Sharks and relatives · gateway · [record evidence for Squalomix](https://squalomix.github.io/selected-species/) · 2026-12-13

The selected species page points to six versioned archive records for three shark species.

1. Look under each species for assembly links. Retain accessions and versions separately from project numbers.
2. Follow each accession to its assembly report, then genomic FASTA and checksum listing at the archive.

Check data availability and the project citation on the selected species page.

<a name="site-stowersbats"></a>

### [Stowers bat genome browsers](https://genomes.stowers.org/bats/data)

Bat browser collection · gateway · [retired evidence for Stowers bat genome browsers](https://doi.org/10.1038/s41559-024-02485-7) · 2026-12-13

The old route returned 404. The indexed list covers 50 browser entries and the paper documents their origin.

1. Use Extended Data Table 2 and search the assembly labels at the source projects.
2. Trace original species assemblies. A nucleotide link for a gene model is insufficient evidence of a complete genome file.

Consult the original data licenses and Stowers terms before reuse. [Supporting information for Stowers bat genome browsers](https://www.stowers.org/disclosures?tab=terms-of-use)

<a name="site-mousehub"></a>

### [UCSC mouse strain hub](https://hgdownload.soe.ucsc.edu/hubs/mouseStrains/hubIndex.html)

Historical strain assemblies · mirror · [index evidence for UCSC mouse strain hub](https://hgdownload.soe.ucsc.edu/hubs/mouseStrains/hubIndex.html) · 2026-12-13

The 2017 assembly hub describes 16 individual mouse strains.

1. Use the list to recover a strain name and assembly alias. Search the mouse project for its origin.
2. Inspect the hub's genomes file and referenced sequence format. Prefer the original release when comparing assembly sizes.

Follow the underlying project terms and check the hub description.

<a name="site-xenbase"></a>

### [Xenbase](https://www.xenbase.org)

Xenopus reference releases · gateway · [guide evidence for Xenbase](https://xenbase.org/xenbase/static-xenbase/ftpDatafiles.jsp) · 2026-12-13

The indexed FTP guide includes Xenopus laevis 10.1 and distinguishes sequence files from annotation. Direct access was rate limited.

1. Open the FTP guide and choose species and version. Check the release README.
2. Follow the documented genome FASTA location if available. Check the upstream accession when rate limited.

Honor site limits and verify terms for the assembly and annotations separately.

<a name="site-yak"></a>

### [Yak Genome Database](https://pmc.ncbi.nlm.nih.gov/articles/PMC10998334/)

Yak multi-omics · gateway · [guide evidence for Yak Genome Database](https://pmc.ncbi.nlm.nih.gov/articles/PMC10998334/) · 2026-12-13

The publication describes a genome module with sequence, annotation and variant data.

1. Start with the database paper and its genome table. Cross-check breed and reference version.
2. Use the source assembly identifier at the archive. Confirm that any portal download covers the genome rather than variants alone.

Consult the current service conditions and source assembly citation.

<a name="site-zfin"></a>

### [ZFIN](https://zfin.org/downloads)

Zebrafish reference annotation · discovery · [related evidence for ZFIN](https://zfin.org/downloads) · 2026-12-13

The download archive offers gene and feature reports by date.

1. Find the assembly context in Genomics and the feature documentation. Record the report date.
2. Use the GRC or Sanger project to retrieve the matching reference. Gene reports alone are insufficient.

Check report and source genome terms separately.

## Browsers and mirrors

<a name="site-igenomes"></a>

### [AWS iGenomes](https://registry.opendata.aws/aws-igenomes/)

Common analysis references · mirror · [files evidence for AWS iGenomes](https://ngi-igenomes.s3.amazonaws.com/?list-type=2&prefix=igenomes%2FMus_musculus%2FEnsembl%2FGRCm38%2FSequence%2FWholeGenomeFasta%2F&max-keys=200&delimiter=%2F) · 2026-12-13

The public mouse GRCm38 prefix contains genome.fa and its index under Sequence/WholeGenomeFasta.

1. Use the registry bucket and list igenomes, species, provider, build and Sequence in order.
2. Select WholeGenomeFasta/genome.fa when present. Preserve the original release. Exclude aligner indexes, dictionaries and .fai files.

Read the registry license and the original reference terms.

<a name="site-bsgenome"></a>

### [Bioconductor BSgenome](https://bioconductor.org/packages/release/bioc/html/BSgenome.html)

Versioned reference genomes in R · mirror · [index evidence for Bioconductor BSgenome](https://www.bioconductor.org/packages/release/data/annotation/) · 2026-12-13

The release catalog lists separate Apis mellifera packages for BeeBase assembly4 and Amel_HAv3.1.

1. Search annotation packages for BSgenome plus the organism. Inspect provider, build and package release.
2. Trace the indicated version to the upstream DNA release. Record any masks or naming changes before reuse.

Check package licensing and the original sequence terms separately.

<a name="site-coge"></a>

### [CoGe](https://genomevolution.org/coge/)

Comparative genome collections · gateway · [index evidence for CoGe](https://genomevolution.org/coge/) · 2026-12-13

The site lists recently added public genomes and offers a genome search.

1. Search the organism and inspect the public GenomeInfo record for source, type, version and genome ID.
2. Follow the named source or use an explicitly public genomic export. Distinguish sequence type, masked copies and private entries.

Verify the original contributor policy and site conditions.

<a name="site-ensembl"></a>

### [Ensembl](https://ftp.ensembl.org/pub/)

Vertebrate genome releases · mirror · [files evidence for Ensembl](https://ftp.ensembl.org/pub/current_fasta/danio_rerio/dna/) · 2026-12-13

The Danio rerio DNA directory lists GRCz11 FASTA products by chromosome and masking state.

1. Start in current_fasta, then select species and dna. Find the matching numbered release for a stable citation.
2. Prefer a listed dna.primary_assembly file when suitable. For dna.toplevel check which alternate regions are included. Save CHECKSUMS and README.

Check the release's attribution and source data exceptions. [Supporting information for Ensembl](https://www.ensembl.org/info/about/legal/disclaimer.html)

<a name="site-ensemblgenomes"></a>

### [Ensembl Genomes](https://ftp.ensemblgenomes.ebi.ac.uk/pub/)

Non-vertebrate releases · mirror · [index evidence for Ensembl Genomes](https://ftp.ensemblgenomes.ebi.ac.uk/pub/metazoa/current/fasta/) · 2026-12-13

The Metazoa FASTA tree lists species directories alongside separate divisions for other groups.

1. Choose the division, named release and species. Inspect the dna subdirectory and release notes.
2. Link the DNA FASTA and checksums to the original accession. Keep the release number even if the current alias changes.

Consult Ensembl terms and any included third-party data conditions. [Supporting information for Ensembl Genomes](https://www.ensembl.org/info/about/legal/disclaimer.html)

<a name="site-galaxyref"></a>

### [Galaxy open reference data](https://registry.opendata.aws/open-bio-ref-data/)

Reference assets for Galaxy · mirror · [guide evidence for Galaxy open reference data](https://registry.opendata.aws/open-bio-ref-data/) · 2026-12-13

The AWS registry describes a multi-genome reference collection for analysis tools.

1. Follow the registry's current access and documentation links. Search by species, reference nickname and build.
2. Identify the source DNA record behind any index set. Verify build and masking with the original provider.

Review the registry terms and the originating assembly's license.

<a name="site-genomesync"></a>

### [GenomeSync](https://genomesync.org/)

Cross-taxon compressed genome collection · mirror · [guide evidence for GenomeSync](https://genomesync.org/downloading.html) · 2026-12-13

The guide describes individual genomes stored in NAF format and a browsable directory.

1. Search for the species and assembly identifier. Check the source and last synchronization date.
2. Use the documented NAF route if needed or obtain the cited original release. Do not treat a change of format as a new assembly.

Preserve origin and source license information. Review service usage limits.

<a name="site-jbrowse"></a>

### [JBrowse 2 Genomes](https://genomes.jbrowse.org/)

Reference genome browser hubs · mirror · [index evidence for JBrowse 2 Genomes](https://genomes.jbrowse.org/hubs/invertebrate/) · 2026-12-13

The invertebrate table identifies the GenArk source and includes NCBI assembly fields.

1. Filter assembly status, scientific name and version. Record the source hub and assembly accession.
2. Follow the archival release or original hub. Treat aliases and browser views as representations of that release.

Check the rights of the assembly and each track separately.

<a name="site-refgenie"></a>

### [Refgenie reference assets](https://refgenie.org/)

Reference bundles and collection metadata · mirror · [record evidence for Refgenie reference assets](https://api.refgenie.org/v4/genomes?q=GCA_963993115.1) · 2026-12-20

The v4 API links a versioned bream assembly to a collection digest. The metadata include individual names, lengths and checksums even when no asset is listed.

1. Query the genome catalog by scientific name or exact accession. Verify the returned assembly version and collection digest.
2. Inspect the collection metadata before looking for a FASTA asset. Compare versioned sequence identifiers, lengths and digests. Keep derived indexes separate.

Check the registry and the terms of the original provider for each asset. [Supporting information for Refgenie reference assets](https://registry.opendata.aws/refgenie/)

<a name="site-senckenberg"></a>

### [Senckenberg Genome Browser](https://genome.senckenberg.de/)

Comparative animal genomics · gateway · [index evidence for Senckenberg Genome Browser](https://genome.senckenberg.de/) · 2026-12-13

The browser highlights haplotype-resolved garden dormouse assemblies. The TOGA2 tree separately lists alignments.

1. Use the assembly selector and follow the source publication and version for the chosen animal.
2. Seek a source genome or assembly hub sequence definition. Exclude predictions and alignments from assembly inventories.

Check the release and paper for reuse and attribution conditions.

<a name="site-trackhubs"></a>

### [Track Hub Registry](https://www.trackhubregistry.org/)

Custom browser and assembly hubs · discovery · [guide evidence for Track Hub Registry](https://genome.ucsc.edu/goldenPath/help/assemblyHubHelp.html) · 2026-12-13

The registry provides a way to find hubs. UCSC documents how assembly hubs declare their sequence sources.

1. Search by assembly or species. Look for an assembly hub with a genome definition, beyond tracks alone.
2. Read the published hub and genomes descriptors. Resolve twoBitPath relative to its descriptor, then verify provenance before considering any sequence.

Check each hub owner's release notes and terms.

<a name="site-genark"></a>

### [UCSC GenArk](https://hgdownload.soe.ucsc.edu/hubs/)

UCSC hubs for public assemblies · mirror · [index evidence for UCSC GenArk](https://hgdownload.soe.ucsc.edu/hubs/invertebrate/index.html) · 2026-12-13

The invertebrate catalog links assembly hubs with GenBank or RefSeq identifiers.

1. Search by scientific name and versioned accession. Follow the hub directory or the archive link.
2. Use the accession at NCBI for the submitted genome. A twoBit browser copy can differ in naming, masking or included sequences.

Check the UCSC terms for data and the original submitter's conditions. [Supporting information for UCSC GenArk](https://genome.ucsc.edu/FAQ/FAQlicense.html)

<a name="site-goldenpath"></a>

### [UCSC goldenPath](https://hgdownload.soe.ucsc.edu/goldenPath/)

Named browser builds · mirror · [index evidence for UCSC goldenPath](https://hgdownload.soe.ucsc.edu/goldenPath/danRer11/bigZips/) · 2026-12-13

The danRer11 bigZips directory identifies zebrafish GRCz11. Browser names and archive assembly names can differ.

1. Choose a build, open bigZips and read the directory description. Inspect the assembly report and checksum list.
2. Use a listed genome FASTA or a documented twoBit release. Check masking, aliases and excluded sequences against the archive.

Read UCSC terms and the build's credits and restrictions. [Supporting information for UCSC goldenPath](https://genome.ucsc.edu/FAQ/FAQlicense.html)

## Discovery services

<a name="site-biotools"></a>

### [bio.tools](https://bio.tools/)

Software and database directory · discovery · [index evidence for bio.tools](https://bio.tools/content/about) · 2026-12-13

The registry provides resource discovery by topic and type.

1. Search for a taxon and genome database or browser. Check the resource homepage and paper.
2. Trace a data-producing project from the tool description. Require separate evidence of an accessible assembly release.

Software licensing and data rights must be checked independently.

<a name="site-crossref"></a>

### [Crossref REST API](https://api.crossref.org/works)

Literature and dataset DOIs · discovery · [index evidence for Crossref REST API](https://www.crossref.org/documentation/retrieve-metadata/rest-api/) · 2026-12-13

A dataset title query returned DOI resolver URLs. Those alone do not identify the storage host.

1. Use query.title, a type filter and published API pagination. Examine relation, DOI and publisher.
2. Resolve likely dataset DOIs and inspect the destination manually. Search for associated paper DOIs in DataCite as well.

Observe current API etiquette and check the rights of linked materials. [Supporting information for Crossref REST API](https://www.crossref.org/documentation/retrieve-metadata/rest-api/tips-for-using-the-crossref-rest-api/)

<a name="site-datacommons"></a>

### [DataCite Commons](https://commons.datacite.org/)

Research outputs and relationships · discovery · [guide evidence for DataCite Commons](https://support.datacite.org/docs/datacite-commons) · 2026-12-13

The guide documents DOI discovery. The live web route was rate limited.

1. Use a DOI, organization or dataset phrase after any cooldown. Look for related versions and publications.
2. Follow the linked repository and verify version and access. The REST interface offers a documented metadata alternative.

Respect service limits and each dataset's license.

<a name="site-datacite"></a>

### [DataCite REST API](https://api.datacite.org/dois)

DOI metadata for datasets · discovery · [index evidence for DataCite REST API](https://support.datacite.org/docs/api-queries) · 2026-12-13

A dataset title search returned repository landing pages, publishers and DOIs across multiple providers.

1. Use resource-type-id=dataset and query the titles.title field. Page with the returned next link.
2. Read attributes.url and relatedIdentifiers. Resolve version DOIs at the host before selecting files.

DataCite metadata access does not confer rights over deposited data. Follow API usage guidance.

<a name="site-dataone"></a>

### [DataONE](https://www.dataone.org/)

Environmental research collections · discovery · [guide evidence for DataONE](https://www.dataone.org/) · 2026-12-13

The network lists data discovery services. The separate search site timed out on review.

1. Use a project, research site and species with an assembly phrase. Inspect package metadata and member repository.
2. Open the originating repository to establish file roles. Distinguish field observations and barcodes from nuclear assemblies.

Check package, object and contributing repository terms.

<a name="site-dataverse"></a>

### [Dataverse installation directory](https://dataverse.org/installations)

Institutional data repositories · discovery · [index evidence for Dataverse installation directory](https://dataverse.org/explore/) · 2026-12-13

The project lists independent Dataverse installations. Their release settings and deposited data vary.

1. Search participating institutions from the paper or DOI publisher, then use the selected host's dataset search.
2. Read the dataset version and dataFile entries via that host. Ask for an authorized release if a file is restricted.

Respect each installation's terms and record-specific access flags.

<a name="site-ebisamples"></a>

### [EMBL-EBI BioSamples](https://www.ebi.ac.uk/biosamples/)

European and imported sample records · discovery · [guide evidence for EMBL-EBI BioSamples](https://www.ebi.ac.uk/biosamples/docs/references/api) · 2026-12-13

The API documentation describes sample metadata and relationships.

1. Search by sample accession or specimen alias, then examine external references and relationships.
2. Follow ENA or other archive cross-references and verify a released assembly. Keep the original and imported identifiers linked.

Limit records to appropriate public specimen fields. Review the origin's data conditions.

<a name="site-epmc"></a>

### [Europe PMC](https://europepmc.org/)

Papers and full text · discovery · [index evidence for Europe PMC](https://www.ebi.ac.uk/europepmc/webservices/rest/search?query=EXT_ID%3A38580907&format=json) · 2026-12-13

The public REST search returned article metadata for searches on chromosome-scale genomes and genome portals.

1. Search title and abstract, then examine Data Availability, supplements and cited datasets in accessible full text.
2. Extract repository names, version DOIs and accession numbers. Check the actual deposit and distinguish study species from comparators.

Honor the article's text license and the separate repository terms.

<a name="site-fairsharing"></a>

### [FAIRsharing](https://fairsharing.org/)

Database and standards registry · discovery · [index evidence for FAIRsharing](https://fairsharing.org/) · 2026-12-13

The registry provides a route to domain databases and metadata standards.

1. Search databases by organism and scientific field. Use the database category to separate resources from standards and policies.
2. Follow the primary database and release documentation. Confirm that at least one public record describes an assembly.

Read current database terms independently of catalog metadata.

<a name="site-gbif"></a>

### [GBIF](https://www.gbif.org/dataset/search)

Occurrence, voucher and sequence links · discovery · [guide evidence for GBIF](https://docs.gbif.org/publishing-dna-derived-data/en/) · 2026-12-13

The DNA publishing guide documents links to sequence evidence. Live dataset search was restricted on review.

1. Search a scientific name, voucher or specimen identifier in public records and check associated sequences.
2. Follow sequence accessions to the archive. Occurrences and barcode records are identification aids, not assembly releases.

Respect licensing and sensitive locality protections. Omit unnecessary specimen details.

<a name="site-ggbn"></a>

### [Global Genome Biodiversity Network](https://www.ggbn.org/ggbn_portal/)

Biobanks and vouchers · discovery · [related evidence for Global Genome Biodiversity Network](https://www.ggbn.org/ggbn_portal/) · 2026-12-13

The portal catalogs physical biodiversity materials and their metadata.

1. Look for the taxon, institution and voucher associated with a study.
2. Use linked sequence or publication identifiers to locate released data. Physical samples are outside the assembly inventory.

Honor the collection's material and data access conditions.

<a name="site-datasetsearch"></a>

### [Google Dataset Search](https://datasetsearch.research.google.com/)

Indexed dataset landing pages · discovery · [guide evidence for Google Dataset Search](https://developers.google.com/search/docs/appearance/structured-data/dataset) · 2026-12-13

The dataset documentation explains discovery through structured metadata on provider pages.

1. Search quoted species names with assembly terms or an exact filename. Try accepted names and synonyms.
2. Review the original page's distribution and version fields and links. A search result snippet alone is a lead.

Use public search as permitted. Review provider rights and attribution.

<a name="site-canadadirectory"></a>

### [Government of Canada biodiversity resources](https://www.canada.ca/en/services/environment/wildlife-plants-species/biodiversity/information-sources.html)

Canadian biodiversity directories · discovery · [index evidence for Government of Canada biodiversity resources](https://www.canada.ca/en/services/environment/wildlife-plants-species/biodiversity/information-sources.html) · 2026-12-13

The government directory links biodiversity information services.

1. Find the producing institution, consortium and species. Follow its official project or data page.
2. Use a cited publication, assembly accession or dataset DOI to reach the release. Separate monitoring records from genomes.

Review conditions at the linked source.

<a name="site-ngid"></a>

### [National Genomic Information Database](https://link.springer.com/article/10.1134/S2635167623700209)

National genomic information infrastructure in Russia · unclear · [unresolved evidence for National Genomic Information Database](https://doi.org/10.1134/S2635167623700209) · 2026-12-13

A publication describes the national database initiative. No public nonhuman assembly listing was established.

1. Search for a current official service using the full name, country and publication DOI.
2. Require a verifiable public animal catalog and terms before adding a retrieval path.

Do not infer public availability from a description of planned infrastructure.

<a name="site-bioproject"></a>

### [NCBI BioProject](https://www.ncbi.nlm.nih.gov/bioproject/)

Umbrella projects and component studies · discovery · [record evidence for NCBI BioProject](https://www.ncbi.nlm.nih.gov/bioproject/1046164) · 2026-12-13

PRJNA1046164 is a starting point for the Ocean Genomes collection.

1. Look up the parent project, component projects, linked data types and organisms.
2. Select the assembly section and open the release report. Preserve the parent link and sample, even where only reads are available.

Check the project's provenance, archive terms and any source material conditions.

<a name="site-biosample"></a>

### [NCBI BioSample](https://www.ncbi.nlm.nih.gov/biosample/)

Specimens and isolates · discovery · [index evidence for NCBI BioSample](https://www.ncbi.nlm.nih.gov/biosample/) · 2026-12-13

The BioSample search provides sample-level metadata for linked research records.

1. Search the sample accession, voucher or isolate. Cross-check the organism and project at the source.
2. Follow assembly links rather than treating a SAMN or related sample ID as a genome. A sample can have multiple haplotypes and versions.

Record only needed public specimen metadata and honor collection restrictions.

<a name="site-commonsdb"></a>

### [NGDC Database Commons](https://ngdc.cncb.ac.cn/databasecommons/)

Database registry · discovery · [index evidence for NGDC Database Commons](https://ngdc.cncb.ac.cn/databasecommons/help) · 2026-12-13

Database Commons records data type, subject, organism, URL and publications.

1. Search by taxon and by resource name. Filter for genomic data and check the most recent paper.
2. Verify the current institutional page before using an external link. Name collisions and inactive domains occur.

Use the source database's current policy. A registry entry supplies discovery metadata.

<a name="site-nar"></a>

### [Nucleic Acids Research Database Issue](https://academic.oup.com/nar/issue/54/D1)

New and revised databases · discovery · [guide evidence for Nucleic Acids Research Database Issue](https://academic.oup.com/nar/pages/ms_prep_database) · 2026-12-13

The annual issue provides a route to recent database papers. Direct issue access was restricted during review.

1. Search the current and prior issues for the taxon and terms such as genome database or portal.
2. Find the database availability statement, verify the current institutional owner and look for an actual release file.

Follow article access rules and check the database license separately.

<a name="site-ogl"></a>

### [Ocean Genome Legacy](https://ogl.northeastern.edu)

Marine tissue and DNA collections · discovery · [related evidence for Ocean Genome Legacy](https://ogl.northeastern.edu) · 2026-12-13

The site links a Genomic Collection Catalog and a policies section.

1. Search the catalog by species or voucher and trace associated papers and accessions.
2. Look for a published assembly release elsewhere. A tissue or DNA entry does not establish sequence availability.

Consult the collection's policies and relevant material agreements.

<a name="site-omicsdi"></a>

### [Omics Discovery Index](https://www.omicsdi.org/)

Dataset aggregator · discovery · [guide evidence for Omics Discovery Index](https://www.omicsdi.org/help/api) · 2026-12-13

The help area provides an API entry point. A repeatable live metadata response was not established here.

1. Search by organism, project and assembly phrase, then filter to genomic data.
2. Follow the original repository identifier and confirm the data type. An experiment or read collection is insufficient.

Check the originating repository's license and access policy.

<a name="site-openaire"></a>

### [OpenAIRE Graph](https://www.openaire.eu/)

Research output links · discovery · [guide evidence for OpenAIRE Graph](https://graph.openaire.eu/docs/apis/graph-api/) · 2026-12-13

The Graph API guide documents filters and retrieval of linked research outputs.

1. Search datasets for a project or paper DOI and the scientific name. Review related results.
2. Follow the data provider and persistent identifier to the original deposit. Separate publication copies from archives.

Check API terms and destination rights for each result.

<a name="site-openalex"></a>

### [OpenAlex](https://openalex.org/)

Works and deposit locations · discovery · [index evidence for OpenAlex](https://docs.openalex.org/) · 2026-12-13

A dataset search returned DOI links alongside direct Figshare, Zenodo and institutional locations.

1. Filter works to datasets and inspect each locations entry. Search taxon names and assembly phrases separately.
2. Use landing_page_url to recover candidate hosts. A paper copy in a repository may contain no deposited data.

Follow the current authentication and quota guidance. Never share an API key in a URL. [Supporting information for OpenAlex](https://help.openalex.org/api/authentication/)

<a name="site-opendoar"></a>

### [OpenDOAR](https://opendoar.ac.uk/)

Academic repository directory · discovery · [index evidence for OpenDOAR](https://opendoar.ac.uk/) · 2026-12-13

The directory lists institutional repositories, including services focused on publications.

1. Search by institution, country and repository content. Verify the current institutional domain.
2. Search the local catalog for a dataset DOI or exact paper title and inspect supplemental files or related records.

Review repository and record-level terms before reuse.

<a name="site-re3data"></a>

### [re3data](https://www.re3data.org/)

Repository registry · discovery · [guide evidence for re3data](https://www.re3data.org/api/doc/) · 2026-12-13

The API documentation was reachable. The home page timed out on review.

1. Search the registry by subject, country, institution and data access. Look for discipline and institutional repositories.
2. Verify each repository's present owner and actual assembly records before considering it a source.

Registry classifications do not guarantee open files. Check the current repository policy.

<a name="site-aws"></a>

### [Registry of Open Data on AWS](https://registry.opendata.aws/)

Public object collections · discovery · [index evidence for Registry of Open Data on AWS](https://registry.opendata.aws/oceanomics/) · 2026-12-13

The registry describes OceanOmics, Australasian Genomes, GenomeArk and reference mirrors with distinct bucket layouts.

1. Search by taxon, consortium and terms such as assembly or biodiversity. Read documentation, region, access and license.
2. Use only documented public prefixes. List one level at a time, follow pagination and inspect the metadata for the intended release.

Check each registry license, citation, cost and access flags before use.

<a name="site-researchau"></a>

### [Research Data Australia](https://researchdata.edu.au/)

Australian institutional deposits · discovery · [record evidence for Research Data Australia](https://researchdata.edu.au/new-chromosome-scale-hydrophis-elapidae/2824338) · 2026-12-13

The Hydrophis study resolves to Adelaide DOI 10.25909/23557194.v1 through this catalog.

1. Search the taxon and genome assembly. Follow the identifier and data provider.
2. Inspect the repository's version-specific file list. Count the catalog and institutional record as one deposit when the DOI agrees.

Check the repository rights and any governing community conditions.

## Other eukaryotes

<a name="site-cotton"></a>

### [CottonGen](https://www.cottongen.org/data/download)

Cotton genomes · host · [index evidence for CottonGen](https://www.cottongen.org/data/download/HAU15A2) · 2026-12-13

The HAU 15 A2 page has a genome and accession table and distinguishes assemblies from read summaries.

1. Use Data Download and select a genome group, sequencing project and accession.
2. Follow the selected genome's download entry. Verify the assembly version alongside its gene annotation.

Read the project terms and release publication.

<a name="site-gdr"></a>

### [Genome Database for Rosaceae](https://www.rosaceae.org/data/download)

Rosaceae genome projects · gateway · [index evidence for Genome Database for Rosaceae](https://www.rosaceae.org/data/download) · 2026-12-13

The download menu distinguishes genome data, pan-genome data and sequence search.

1. Follow Genome Data, choose the species and build, then inspect its release and sources.
2. Locate the published assembly or accession. A region export or pan-genome view does not establish a complete haplotype.

Check the project and variety-specific provider terms.

<a name="site-kazusa"></a>

### [Kazusa Genome Atlas](https://genome.kazusa.or.jp)

Plant references and source papers · discovery · [index evidence for Kazusa Genome Atlas](https://www.kazusa.or.jp/e/resources/database.html) · 2026-12-13

The atlas lists assembly versions and references for plants including Arabidopsis and tomato.

1. Use the assembly version and follow the cited genome project. Check the institute directory for other datasets.
2. Obtain the corresponding sequence from the originating project or PlantGARDEN after verifying the build.

Consult each producing project's conditions.

<a name="site-legume"></a>

### [Legume Information System](https://www.legumeinfo.org/download/)

Legume assemblies · gateway · [index evidence for Legume Information System](https://www.legumeinfo.org/download/phaseolus) · 2026-12-13

The Phaseolus download page links separate genome directories for four species.

1. Use Datasets for Download and choose the genus, species, accession and version under Genomes.
2. Open the release directory and read the manifest. Distinguish genomic sequence from annotations and pan-genome products.

Check each contributor's citation and data-use notes.

<a name="site-maize"></a>

### [MaizeGDB](https://www.maizegdb.org/download)

Maize reference and inbred lines · gateway · [guide evidence for MaizeGDB](https://www.maizegdb.org/download) · 2026-12-13

The indexed download resource identifies line-specific releases. Direct requests were refused.

1. Use the site's release browser and search by assembly name, accession and line.
2. Follow the published assembly record and related archive accession when available. Leave access controls intact.

Check contributor agreements, release notes and citations.

<a name="site-mycocosm"></a>

### [MycoCosm](https://mycocosm.jgi.doe.gov/programs/fungi/tools.jsf)

Fungal genome projects · gateway · [index evidence for MycoCosm](https://mycocosm.jgi.doe.gov/programs/fungi/tools.jsf) · 2026-12-13

JGI documents a fungal portal including the 1000 Fungal Genomes project.

1. Look up the organism and project page. Confirm the release and isolate in its metadata.
2. Use the cited JGI inventory and verify the data class and access state before any retrieval.

Check JGI policy, project conditions and attribution. [Supporting information for MycoCosm](https://jgi.doe.gov/data-policy-support/data-policy)

<a name="site-openagrar"></a>

### [OpenAgrar](https://www.openagrar.de/receive/openagrar_mods_00070329)

German agricultural research · unclear · [record evidence for OpenAgrar](https://doi.org/10.5073/20210531-152902) · 2026-12-13

The DOI describes a chromosome-level ground cherry dataset. The record page requested a security check.

1. Look up the DOI and related article. Record the named release and species before requesting any data.
2. Use a documented public manifest or the assembly accession. No file list was confirmed on the gated page.

Leave the verification step to an authorized user and confirm the current dataset license.

<a name="site-phycocosm"></a>

### [PhycoCosm](https://phycocosm.jgi.doe.gov/phycocosm/home)

Algal genomics · gateway · [index evidence for PhycoCosm](https://phycocosm.jgi.doe.gov/phycocosm/home) · 2026-12-13

The portal lists genome projects and a Download menu. Some entries are extracted from mixed samples.

1. Select species, isolate, project and release. Record whether it is a cultured isolate or a recovered genome.
2. Trace the project to JGI's file inventory. Verify the sequence type and access status.

Follow JGI policy and the selected release terms. [Supporting information for PhycoCosm](https://jgi.doe.gov/data-policy-support/data-policy)

<a name="site-phytozome"></a>

### [Phytozome](https://phytozome-next.jgi.doe.gov/pz/portal.html)

Green plant comparative genomics · gateway · [guide evidence for Phytozome](https://phytozome-next.jgi.doe.gov/pz/portal.html) · 2026-12-13

The JGI portal provides a plant collection with project and release navigation.

1. Choose the organism and release. Use its JGI project ID in the file index.
2. Look for genomic sequence in the versioned assembly directory. Respect any sign-in or restoration requirement.

Check the JGI policy, project embargo and contributor terms. [Supporting information for Phytozome](https://jgi.doe.gov/data-policy-support/data-policy)

<a name="site-plantgarden"></a>

### [PlantGARDEN](https://www.plantgarden.jp/)

Plant genomes in Japan · gateway · [guide evidence for PlantGARDEN](https://www.plantgarden.jp/en/download/t4100/t4100.G001/) · 2026-12-13

The indexed download page is organized by taxon and release. The live page uses scripts.

1. Use the English download menu and select species and genome ID. Check the indexed t4100.G001 example.
2. Look for genomic sequence and its cited accession, separately from coding sequences or markers. Keep plant records outside the animal inventory.

Read each release's conditions and cite the original genome project.

<a name="site-pombase"></a>

### [PomBase](https://www.pombase.org/downloads/genome-datasets)

Fission yeast reference · host · [index evidence for PomBase](https://www.pombase.org/data/genome_sequence_and_features/) · 2026-12-13

The public data index exposes genome_sequence alongside feature data and separate release directories.

1. Select a numbered release or record the date of the current snapshot. Open genome_sequence_and_features.
2. Use the genomic sequence folder and compare the release with annotations. Keep chromosome and organelle files identifiable.

Read the release and database attribution guidance.

<a name="site-ppang"></a>

### [PPanG](https://pmc.ncbi.nlm.nih.gov/articles/PMC11044437/)

Plant pangenome browser · discovery · [related evidence for PPanG](https://pmc.ncbi.nlm.nih.gov/articles/PMC11044437/) · 2026-12-13

The paper describes graph paths built from rice genomes.

1. Look up the underlying project and accessions for individual rice assemblies.
2. Trace the contributing linear assemblies. A displayed path through the graph is not necessarily an original reference file.

Check both the pangenome and the contributing assembly terms.

<a name="site-p10k"></a>

### [Protist 10,000 Genomes Project](https://ngdc.cncb.ac.cn/p10k/)

Protist comparative resources · gateway · [index evidence for Protist 10,000 Genomes Project](https://ngdc.cncb.ac.cn/p10k/browse/genome) · 2026-12-13

The genome browser table offers species, sample and assembly identifiers, size, N50 and a scaffold or transcript count.

1. Choose Browse, then Genome. Check sample type and assembly ID together.
2. Follow the named assembly to the source archive or release manifest. Separate transcriptomes from genomic DNA. Keep this collection outside animal counts.

Consult the original provider and project conditions.

<a name="site-rapdb"></a>

### [Rice Annotation Project Database](https://rapdb.dna.naro.go.jp/)

Rice genome releases · host · [files evidence for Rice Annotation Project Database](https://rapdb.dna.naro.go.jp/download/build5.html) · 2026-12-13

RAP-DB's Build 5 page distinguishes repeat-masked genomic sequence, gene FASTA and flanking regions.

1. Choose the correct IRGSP build before opening the download section. Check masking and chromosome coverage.
2. Select genomic sequence and match the build to the annotation. Avoid pooling newer releases and the Build 5 archive.

Check the release's data-use and citation conditions.

<a name="site-rice"></a>

### [Rice Genome Annotation Project](https://rice.uga.edu/)

Rice reference and annotations · gateway · [index evidence for Rice Genome Annotation Project](https://rice.uga.edu/) · 2026-12-13

Genome Facts and Downloads provide release context for rice genome annotation.

1. Identify the reference version and cultivar used for the selected annotation release.
2. Check the matching genomic DNA release at the named source. Retain the annotation version independently.

Read the release's acknowledgment and provider requirements.

<a name="site-sgd"></a>

### [Saccharomyces Genome Database](https://www.yeastgenome.org/)

Budding yeast reference · gateway · [index evidence for Saccharomyces Genome Database](https://www.yeastgenome.org/downloads) · 2026-12-13

The official downloads page points to S288C genome releases. A legacy reference directory returned 404.

1. Use the current Download Genome link, then identify the numbered reference release.
2. Inspect the published release archive or trace the equivalent accession. Avoid hard-coding the old download host.

Read the source and release terms and retain the reference citation.

<a name="site-solgenomics"></a>

### [Sol Genomics Network](https://solgenomics.net/ftp/ftp/tomato_genome/assembly/)

Tomato releases · host · [index evidence for Sol Genomics Network](https://solgenomics.net/ftp/ftp/tomato_genome/assembly/build_4.00/) · 2026-12-13

The FTP index lists multiple tomato builds including build_4.00, with an access agreement in the parent directory.

1. Start with README_FIRST_ACCESS_AGREEMENT.txt and select the named build. Read its ReleaseNotes.txt.
2. Choose the assembly package matching the release and annotation. Record the original filename and access terms.

Read the project agreement before using the data. [Supporting information for Sol Genomics Network](https://solgenomics.net/ftp/ftp/tomato_genome/assembly/README_FIRST_ACCESS_AGREEMENT.txt)

<a name="site-treegenes"></a>

### [TreeGenes](https://treegenesdb.org/)

Forest tree genomes · gateway · [index evidence for TreeGenes](https://treegenesdb.org/) · 2026-12-13

The site links an FTP data area and a genome browser.

1. Choose Browse Genomes to determine the assembly name and version, then inspect Download Data.
2. Match the release across the data area, browser and originating archive. Distinguish genomic sequence from markers.

Verify publication and access rules for each forest genetics project.
