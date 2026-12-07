# Paired chromosome assignment from deposited proteins and protein projection

Both routes used the same retained FASTA record set within each accession. The annotation route searched the deposited proteins with the BCnS family HMMs and looked up each protein on those records. The projection route mapped the BCnS representative proteins directly onto the retained FASTA. The family inventory from each reference matched the 2,361 families in the BCnS linkage-group table. The seven annotated assemblies span arthropods, nematodes, chordates and a cnidarian, with retained fractions from 0.96% to 99.69%. They form a selected pilot. The results quantify method disagreement on these accessions and give no independent truth label for a disputed chromosome assignment.

## Results

Both routes resolved a FASTA record for 8,556 of 16,527 family–assembly comparisons. They assigned 778 of those to different records (9.1%). Another 2,549 were resolved only by annotation and 527 only by projection. Among the seven assemblies, *T. rubripes* had the most changes in ALG colocalization at both thresholds.

Each route searched 2,361 families per assembly. The last two columns count only families with a resolved FASTA record in both routes.

| Species | Retained span | FASTA records | Resolved by annotation | Resolved by projection | Same record | Different record |
|---|---:|---:|---:|---:|---:|---:|
| *Drosophila suzukii* | 0.96% | 1 | 80 | 95 | 43 | 0 |
| *Brugia pahangi* | 13.74% | 1 | 563 | 357 | 223 | 0 |
| *Strongyloides ratti* | 76.75% | 3 | 1,819 | 1,262 | 1,033 | 94 |
| *Ciona intestinalis* | 67.96% | 14 | 1,929 | 1,518 | 1,291 | 133 |
| *Drosophila melanogaster* | 95.71% | 7 | 2,148 | 1,758 | 1,564 | 139 |
| *Nematostella vectensis* | 99.69% | 15 | 2,339 | 2,168 | 2,069 | 85 |
| *Takifugu rubripes* | 71.93% | 22 | 2,227 | 1,925 | 1,555 | 327 |

The two lowest-retention assemblies each contributed one FASTA record. In *D. suzukii*, that record was chromosome 4 (NC_050699.1, 2,568,912 bp). Agreement in these two samples cannot test whether either method can distinguish chromosomes. The historical single-winner annotation replay reproduced all 11,125 archived targets across the seven assemblies. The tie-aware analysis retained the archived target for 11,095. [Per-assembly counts and tie totals](results/summary.tsv)

Each cell gives calls found **only by annotation / only by projection** at the indicated adjusted P-value cutoff. Association counts are ALG–record pairs. Colocalization counts are distinct ALG–ALG pairs enriched on a shared record.

| Species | Associations, 0.005 | Colocalizations, 0.005 | Associations, 0.05 | Colocalizations, 0.05 |
|---|---:|---:|---:|---:|
| *Drosophila suzukii* | 0 / 0 | 0 / 0 | 0 / 0 | 0 / 0 |
| *Brugia pahangi* | 0 / 0 | 0 / 0 | 0 / 0 | 0 / 0 |
| *Strongyloides ratti* | 0 / 1 | 0 / 0 | 1 / 0 | 0 / 0 |
| *Ciona intestinalis* | 4 / 1 | 4 / 0 | 6 / 1 | 6 / 0 |
| *Drosophila melanogaster* | 1 / 0 | 1 / 0 | 2 / 0 | 0 / 0 |
| *Nematostella vectensis* | 0 / 0 | 0 / 0 | 0 / 0 | 0 / 0 |
| *Takifugu rubripes* | 10 / 4 | 7 / 5 | 11 / 5 | 15 / 6 |

For example, in *Drosophila melanogaster*, annotation alone recovered colocalization of ALGs A1a and I at 0.005. The linked tables identify every affected record and ALG pair. [Associations](results/linkage.tsv) · [Colocalizations](results/colocalization.tsv)

## Reproduce the comparison

Use the dated Chrombase FASTA, chromosome-filtered annotated proteins and their coordinate table for each accession in [samples.tsv](samples.tsv). The retained fraction uses the 2025 intake’s NCBI whole-assembly span. Use the archived BCnSSimakov2022 HMM file and its ungapped marker proteins. The ODP reference bundle contains the family alignments for generating both reference formats. The September 2025 plotted RBH files used for the historical comparison are in the paper’s Dryad deposit. [ODP reference bundle](https://github.com/conchoecia/odp/blob/19d11367e833c5d108fcff93eaa1b30a9629ce2f/LG_db/BCnSSimakov2022.tar.gz) · [Published RBH archive](https://doi.org/10.5061/dryad.m905qfvbv)

The per-accession [input SHA-256 values](results/inputs.tsv) identify the data used for both runs. The family-to-ALG RBH table has SHA-256 `a613d781f8e466d2ccd48ccb7eaa921e02c3f5bd38127fd59fa5e597fac02c29`. [Reference table](https://github.com/conchoecia/schultz-et-al-2026/blob/21758d66c5a0ae00006baa74e9b3e43083e51adb/reference_data/BCnSSimakov2022.rbh)

Create one output directory per accession beneath `runs/`. Run the following commands from this directory, setting `out` to `runs/<accession.version>` and the other variables to the corresponding input paths. The pilot used HMMER 3.4 and miniprot 0.18-r281.

```bash
bash annotate.sh "$hmm" "$retained_pep_gz" "$retained_chrom_gz" "$out"
bash project.sh "$retained_fasta_gz" "$reference_pep" "$archived_plotted_rbh" "$out"
python3 inventory.py "$hmm" "$reference_pep" "$retained_fasta_gz" "$out"
```

After completing both routes for every sample, run `python3 compare.py runs BCnSSimakov2022.rbh samples.tsv results` with Python 3.9+, pandas, and SciPy.

## Interpreting the tables

- [Family assignments](results/families.tsv.gz) include every family in every assembly. An HMM hit outside the reciprocal assignment has its own status. A protein shared equally between families has status `tied families`. A missing coordinate stays unresolved. HMMER used its default reporting threshold (E-value 10) and an inclusion threshold of 1e−5. The historical pipeline ranks hits from the reported table. The annotation ranking uses full-sequence E-value then bitscore and carries through ties at the fifth candidate and at both reciprocal ranking steps. The historical single-winner replay and the archived target have separate fields.
- Projection scores use the miniprot `ms` tag across the alignments it reports under its default settings for mapping, including its limit on secondary alignments. The comparison pools reported alignments of all representatives of a family. A resolved record identifies the best reported target under these rules. No additional alignment-coverage or mapping-quality cutoff was applied. The distinct target, strand, start, and end tuples at the best score determine the number of top loci. Different representatives with identical tuples describe one locus. Overlapping alignments with different endpoints can inflate the locus count. Both routes report the deposited target IDs and retain same-record ties for chromosome comparisons. Tied families, missing coordinates and ties across records stay unresolved. Here `same` and `different` compare two resolved FASTA record IDs. These calls do not establish the biological absence of an unobserved marker.
- [Enriched ALG–record associations](results/linkage.tsv) and [colocalized pairs](results/colocalization.tsv) contain the union of the two routes’ positive calls, with a Boolean column for each route. Each route tests overrepresentation with a one-sided Fisher exact test on its chromosome-resolved families. The correction multiplies the P-value by its number of represented ALGs times its number of represented records. Two ALGs colocalize if both are enriched on a shared record. Results are given at adjusted thresholds of 0.005 and 0.05. [ODP enrichment calculation](https://github.com/conchoecia/odp/blob/19d11367e833c5d108fcff93eaa1b30a9629ce2f/source/fishers_exact.py)
- New Chrombase projections emit `*.family_support.tsv` alongside `*.filt.paf`. The support table enumerates every family in the query reference and records alternatives before the production longest-target tiebreak. Archived filtered PAFs contain only the winning alignment per query and cannot recover those alternatives. Recreating the support table for an old assembly requires the raw PAF or a fresh projection. The new filter reproduced all 26,706 selected query alignments from the previous filter when both used these seven projection PAFs.
