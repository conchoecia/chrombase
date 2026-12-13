"""
Date: 2023-12-19 This is an updated version of the original script that focuses on genomes identified as chromosome-scale by NCBI.

Build a database of chromosome-scale genome assemblies using the NCBI website

PREREQUISITES:
  - This script requires the ete4 toolkit to be installed. This can be done with conda:
    https://etetoolkit.org/download/
  - You must also preload the taxonomy toolkit with the following commands:
    https://etetoolkit.github.io/ete/tutorial/tutorial_taxonomy.html#setting-up-local-copies-of-the-ncbi-and-gtdb-taxonomy-databases
    ```
    from ete4 import NCBITaxa
    ncbi = NCBITaxa()
    ncbi.update_taxonomy_database()
    ```

"""

# Some specific NCBI taxids cause problems with the NCBI datasets tool.
# This one, GCA_900186335.3, causes a parsing error: https://github.com/ncbi/datasets/issues/300
hardcoded_ignore_accessions = ["GCA_900186335.3",
                               "GCA_000002165.1", # This is the 2009 Celera Genomics mouse genome. It was found to be contaminated, and too large.
                               "GCF_000002265.2" # This is the Celera Genomics rat genome. It is currently suppressed.
                               ]
import datetime
from datetime import timedelta
from ete4 import NCBITaxa
import os
import pandas as pd
import sys
from datetime import datetime

# import fasta parser from dependencies
snakefile_path = os.path.dirname(os.path.realpath(workflow.snakefile))
bin_path          = os.path.join(snakefile_path, "bin")
dependencies_path = os.path.join(snakefile_path, "dependencies")

src_path = os.path.join(snakefile_path, "src")
sys.path.insert(1, src_path)
from pathlib import Path
from selection_snapshot import digest, entry, revision
from InferDB import append_to_list, fields_to_print
from InferDB import return_stats_string
from InferDB import prefer_SRA_over_others, prefer_refseq, prefer_assembly_with_higher_N50
from InferDB import remove_specific_GCAs, get_best_contig_L50_assembly
from InferDB import legal_True_final_group_df, filter_raw_genome_df
from InferDB import load_and_cleanup_NCBI_datasets_tsv_df, dataset_summary_table

def ignored_accessions(path):
    entries = (line.split("#", 1)[0].split() for line in Path(path).read_text().splitlines())
    return set(hardcoded_ignore_accessions).union(tokens[0] for tokens in entries if tokens)

configfile: "chrombase.config.yaml"

if "datetime" not in config:
    # previously We recorded down to the hour and minute, but this felt a bit excessive
    #config["datetime"] = datetime.now().strftime('%Y%m%d%H%M')
    config["datetime"] = datetime.now().strftime('%Y%m%d')


config["tool"] = "odp_ncbi_genome_scraper"

wildcard_constraints:
    taxid="[0-9]+",
    datetime="[0-9]+"

rule all:
    input:
        expand(config["tool"] + "/output/cohort_{datetime}.tsv", datetime=config["datetime"]),
        # The files that will be used for downloading the database.
        expand(config["tool"] + "/output/for_downloading_humanfilt/annotated_chr_notembargoed_{datetime}.tsv",
                datetime = config["datetime"]),
        expand(config["tool"] + "/output/for_downloading_humanfilt/unannotated_chr_notembargoed_humanfilt_{datetime}.tsv",
                datetime = config["datetime"]),
        ## report of the final dataset
        #expand(config["tool"] + "/input/report_{taxid}_{datetime}.tsv",
        #        taxid = config["taxids"], datetime = config["datetime"]),
        ## report and plot of the filtered dataset
        #expand(config["tool"] + "/input/report_history_filtered_{taxid}_{datetime}.tsv",
        #        taxid = config["taxids"], datetime = config["datetime"]),
        #expand(config["tool"] + "/input/report_history_filtered_{taxid}_{datetime}.pdf",
        #        taxid = config["taxids"], datetime = config["datetime"]),
        ## report and plot of the unfiltered dataset. This is more appropriate for looking at the growth of NCBI genomes.
        #expand(config["tool"] + "/input/report_history_raw_{taxid}_{datetime}.tsv",
        #        taxid = config["taxids"], datetime = config["datetime"]),
        #expand(config["tool"] + "/input/report_history_raw_{taxid}_{datetime}.pdf",
        #        taxid = config["taxids"], datetime = config["datetime"]),

rule download_json:
    output:
        genome_report = config["tool"] + "/input/{taxid}_{datetime}.json"
    params:
        datasets = os.path.join(bin_path, "datasets")
    threads: 1
    resources:
        time    = 5, # 5 minutes
        runtime = 5,
        mem_mb = 1000
    shell:
        """
        # NCBI_API_KEY, if set, raises the NCBI request limit. The key itself is not echoed.
        {params.datasets} summary genome taxon --as-json-lines {wildcards.taxid} \
            ${{NCBI_API_KEY:+--api-key "$NCBI_API_KEY"}} > {output.genome_report}
        """

rule format_json_to_tsv:
    input:
        genome_report = config["tool"] + "/input/{taxid}_{datetime}.json",
    output:
        report_tsv = config["tool"] + "/input/{taxid}_{datetime}.tsv" # NOTE - long-term should be temp()
    params:
        fields = ",".join(fields_to_print),
        dataformat = os.path.join(bin_path, "dataformat")
    threads: 1
    resources:
        time    = 5, # 5 minutes
        runtime = 5,
        mem_mb = 1000
    shell:
        """
        {params.dataformat} tsv genome --inputfile {input.genome_report} --fields {params.fields} > {output.report_tsv}
        """

rule accession_list_raw:
    """
    This gets a list of all the accessions from the genome tsv.
    The intention with this is to download to do a dry run.

    Format: One accession per line in the file.
    """
    input:
        report_tsv = config["tool"] + "/input/{taxid}_{datetime}.tsv"
    output:
        accession_list = config["tool"] + "/input/accession_list_{taxid}_{datetime}.txt"
    threads: 1
    resources:
        time = 5,
        runtime = 5,
        mem_mb = 1000
    run:
        df = pd.read_csv(input.report_tsv, sep="\t", dtype=str)
        # output the unique entries of the Assembly Accession column
        accession_list = sorted(df["Assembly Accession"].unique())
        with open(output.accession_list, "w") as f:
            for accession in accession_list:
                f.write(accession + "\n")

rule dryrun_download_all_annotations:
    """
    Uses the dryrun mode of the datasets tool to download the json file for those assemblies.
    This json will have all the info about whether the necessary annotations exist.

    Use the datasets download --dehydrated tool.
    datasets download genome accession GCA_964023275.1,GCA_964026615.1  --include gff3,protein --dehydrated --filename temp2.zip
    """
    input:
        accession_list = config["tool"] + "/input/accession_list_{taxid}_{datetime}.txt"
    output:
        zipped = config["tool"] + "/input/dehydrated_annot_{taxid}_{datetime}.zip"
    params:
        datasets = os.path.join(bin_path, "datasets")
    threads: 1
    resources:
        time    = 10,
        runtime = 10,
        mem_mb  = 1000
    shell:
        """
        {params.datasets} download genome accession --inputfile {input.accession_list} \
            ${{NCBI_API_KEY:+--api-key "$NCBI_API_KEY"}} --no-progressbar \
            --include gff3,protein --dehydrated --filename {output.zipped}
        """

rule unzip_curation_json:
    """
    We only need one file from this download - the file that has the info about whether
    both the gff and protein fasta files are present.
    """
    input:
        zipped = config["tool"] + "/input/dehydrated_annot_{taxid}_{datetime}.zip"
    output:
        json = config["tool"] + "/input/dehydrated_annot_{taxid}_{datetime}_dataset_catalog.json"
    threads: 1
    resources:
        time    = 2,
        runtime = 2,
        mem_mb  = 1000
    shell:
        """
        unzip -p {input.zipped} ncbi_dataset/data/dataset_catalog.json > {output.json}
        """

rule dataset_catalog_json_to_tsv:
    """
    - What this does is convert the dataset catalog JSON file to a TSV file.
    - The TSV contains three columns: accession, contains_GFF3, and contains_PROTEIN_FASTA.
    - This is used to note whether something is properly annotated, since the normal json from
      NCBI doesn't contain information on whether both the GFF3 and protein fasta file are present.
    """
    input:
        json = config["tool"] + "/input/dehydrated_annot_{taxid}_{datetime}_dataset_catalog.json"
    output:
        tsv = config["tool"] + "/input/dehydrated_annot_{taxid}_{datetime}_dataset_catalog.tsv"
    threads: 1
    resources:
        time    = 2,
        runtime = 2,
        mem_mb  = 1000
    run:
        import json
        import sys
        import csv
        with open(input.json) as f:
            data = json.load(f)
        with open(output.tsv, "w", newline="") as out:
            writer = csv.writer(out, delimiter="\t")
            writer.writerow(["accession", "contains_GFF3", "contains_PROTEIN_FASTA"])
            for asm in data["assemblies"]:
                accession = asm.get("accession")
                if accession is None:
                    continue
                filetypes = {f["fileType"] for f in asm.get("files", [])}
                contains_gff = "GFF3" in filetypes
                contains_protein = "PROTEIN_FASTA" in filetypes
                writer.writerow([accession, int(contains_gff), int(contains_protein)])

rule mark_annotations:
    """
    We now mark which assemblies are properly annotated - which ones have both gff3 and protein fasta
      files. We will mark the ones that have both of these files as being annotated. The presence of
      an annotation in the NCBI json doesn't record whether both of these essential files are present.
    """
    input:
        files_tsv = config["tool"] + "/input/dehydrated_annot_{taxid}_{datetime}_dataset_catalog.tsv",
        report_tsv = config["tool"] + "/input/{taxid}_{datetime}.tsv" # NOTE - long-term should be temp()
    output:
        report_tsv = config["tool"] + "/input/{taxid}_{datetime}_annotmarked.tsv"
    threads: 1
    resources:
        time    = 2,
        runtime = 2,
        mem_mb  = 4000
    run:
        files_df  = pd.read_csv(input.files_tsv, sep="\t")
        files_df["contains_GFF3"]          = files_df["contains_GFF3"].astype(int)
        files_df["contains_PROTEIN_FASTA"] = files_df["contains_PROTEIN_FASTA"].astype(int)

        report_df = pd.read_csv(input.report_tsv, sep="\t", low_memory=False)

        # map from files_df → report_df, fill missing with 0, and cast to int
        report_df["has_GFF"] = (
            report_df["Assembly Accession"]
            .map(files_df.set_index("accession")["contains_GFF3"])
            .fillna(0)
            .astype(int)
        )

        report_df["has_protein"] = (
            report_df["Assembly Accession"]
            .map(files_df.set_index("accession")["contains_PROTEIN_FASTA"])
            .fillna(0)
            .astype(int)
        )

        # AND logic (already int 0/1, so just multiply)
        report_df["is_annotated"] = (report_df["has_GFF"] & report_df["has_protein"]).astype(int)

        # reorder columns
        new_order = ["Assembly Accession", "has_GFF", "has_protein", "is_annotated"]
        report_df = report_df[new_order + [c for c in report_df.columns if c not in new_order]]

        # save
        report_df.to_csv(output.report_tsv, sep="\t", index=False)

rule screen_nuclear_molecules:
    input:
        intake = config["tool"] + "/input/{taxid}_{datetime}_annotmarked.tsv",
        implementation = os.path.join(src_path, "nuclear.py"),
        inventory = os.path.join(src_path, "chromosome_inventory.py"),
        screen = os.path.join(snakefile_path, "scripts/screen_nuclear.py")
    output:
        status = config["tool"] + "/input/{taxid}_{datetime}_nuclear.tsv",
        coverage = config["tool"] + "/output/{taxid}_{datetime}_coverage.tsv",
        groups = config["tool"] + "/output/{taxid}_{datetime}_coverage_by_role.tsv",
        chromosome_map = config["tool"] + "/output/{taxid}_{datetime}_chromosome_map.tsv"
    params:
        datasets = os.path.join(bin_path, "datasets"),
        # An accession.version's sequence report does not change, so later
        # scrapes and retries fetch only the assemblies missing from here.
        cache = config.get("nuclear_screen_cache", config["tool"] + "/nuclear_screen_cache")
    retries: 3
    resources:
        runtime = int(config.get("nuclear_screen_minutes", 1440))
    shell:
        "python {input.screen:q} {input.intake:q} {output.status:q} {output.coverage:q} {output.groups:q} {output.chromosome_map:q} --datasets {params.datasets:q} --cache {params.cache:q}"

rule get_representative_genomes:
    """
    This rule is responsible for parsing the genome report and selecting the representative genomes
     for each species.

    Currently this does not support multiple genomes for one species.
    """
    input:
        report_tsv = config["tool"] + "/input/{taxid}_{datetime}_annotmarked.tsv",
        screen = rules.screen_nuclear_molecules.output.status,
        assembly_ignore_list = os.path.join(snakefile_path, "data/assembly_ignore_list.txt")
    output:
        report                 = config["tool"] + "/input/report_{taxid}_{datetime}.tsv",
        representative_genomes = config["tool"] + "/input/selected_genomes_{taxid}_{datetime}.tsv"
    threads: 1
    resources:
        time    = 5, # 5 minutes
        runtime = 5,
        mem_mb = 1000
    run:
        ignore_list = ignored_accessions(input.assembly_ignore_list)

        # Load in and clean up the dataframe.
        # This mostly changes certain column types to ints for consistent processing later on.
        df = load_and_cleanup_NCBI_datasets_tsv_df(input.report_tsv, ignore_list)
        df = df.merge(pd.read_csv(input.screen, sep="\t"), on="Assembly Accession", how="left", validate="many_to_one")

        # Perform filtering of the dataset to make sure that we have the best possible genomes.
        # This does the actual removal of rows of assemblies
        df = filter_raw_genome_df(df, hardcoded_ignore_accessions)

        # print out the dataset summary table
        summarydf = dataset_summary_table(df)
        summarydf.to_csv(output.report, sep="\t", index=False)

        # make a new column called Lineage. Get the NCBI Taxa lineage from ete4 NCBITaxa
        ncbi = NCBITaxa()
        taxid_dict = {}
        for taxid in df["Organism Taxonomic ID"].unique():
            # An assembly record can keep a taxid that NCBI Taxonomy has since deleted
            # (delnodes.dmp, e.g. 2986568 for GCA_062109956.1). Leave its lineage empty.
            try:
                taxid_dict[taxid] = ";".join(str(x) for x in ncbi.get_lineage(taxid))
            except ValueError:
                print(f"WARNING: taxid {taxid} is not in the local NCBI Taxonomy; its lineage is left empty.",
                      file=sys.stderr)
        df["Lineage"] = df["Organism Taxonomic ID"].map(taxid_dict)

        # save the dataframe to the output
        df.to_csv(output.representative_genomes, sep="\t", index=False)

# this checkpoint triggers re-evaluation of the DAG
checkpoint split_into_annotated_and_unannotated_and_chr_nonchr:
    """
    This rule is responsible for parsing the genome report and selecting the representative genomes

     for each species.

    Currently this does not support multiple genomes for one species.
    """
    input:
        representative_genomes = expand(config["tool"] + "/input/selected_genomes_{taxid}_{datetime}.tsv", taxid = config["taxids"], datetime = config["datetime"])
    output:
        # DO NOT CHANGE THE ORDER OF THESE FILES. THE FUNCTION get_assemblies(wildcards) DEPENDS ON IT
        annotated_genomes_chr       =       config["tool"] + "/output/annotated_genomes_chr_{datetime}.tsv",
        annotated_genomes_nonchr    =       config["tool"] + "/output/annotated_genomes_nonchr_{datetime}.tsv",
        unannotated_genomes_chr     =       config["tool"] + "/output/unannotated_genomes_chr_{datetime}.tsv",
        unannotated_genomes_nonchr  =       config["tool"] + "/output/unannotated_genomes_nonchr_{datetime}.tsv"
    threads: 1
    resources:
        time   = 5, # 5 minutes
        mem_mb = 1000
    run:
        list_of_annotated_chr_dfs      = []
        list_of_annotated_nonchr_dfs   = []
        list_of_unannotated_chr_dfs    = []
        list_of_unannotated_nonchr_dfs = []
        # load in the dataframe
        for thisfile in input.representative_genomes:
            df = pd.read_csv(thisfile, sep="\t")
            # strip leading and trailing whitespace from the column names because pandas can screw up sometimes
            df.columns = df.columns.str.strip()

            # annotated genomes.
            # use the "annotated" and "chrscale" columns to determine what goes into what
            annot_chrom_df    = df.loc[df["annotated"] == True].loc[df["chrscale"] == True]
            annot_notchrom_df = df.loc[df["annotated"] == True].loc[df["chrscale"] == False]
            list_of_annotated_chr_dfs.append(      annot_chrom_df)
            list_of_annotated_nonchr_dfs.append(annot_notchrom_df)

            # unannotated genomes.
            # use the "annotated" and "chrscale" columns to determine what goes into what
            unannot_chrom_df    = df.loc[df["annotated"] == False].loc[df["chrscale"] == True]
            unannot_notchrom_df = df.loc[df["annotated"] == False].loc[df["chrscale"] == False]
            list_of_unannotated_chr_dfs.append(      unannot_chrom_df)
            list_of_unannotated_nonchr_dfs.append(unannot_notchrom_df)

        # put all the annotated dataframes together
        annot_chr_df    = pd.concat(list_of_annotated_chr_dfs)
        annot_nonchr_df = pd.concat(list_of_annotated_nonchr_dfs)
        unann_chr_df    = pd.concat(list_of_unannotated_chr_dfs)
        unann_nonchr_df = pd.concat(list_of_unannotated_nonchr_dfs)

        # Remove duplicate rows that may have been picked up by nested taxids.
        #   For example, if we pick "Metazoa" and "Arthropoda", there will be many duplicate rows.
        annot_chr_df    = annot_chr_df.drop_duplicates()
        annot_nonchr_df = annot_nonchr_df.drop_duplicates()
        unann_chr_df    = unann_chr_df.drop_duplicates()
        unann_nonchr_df = unann_nonchr_df.drop_duplicates()

        # save the dataframe to the output
        annot_chr_df.to_csv(     output.annotated_genomes_chr,      sep="\t", index=False)
        annot_nonchr_df.to_csv(  output.annotated_genomes_nonchr,   sep="\t", index=False)
        unann_chr_df.to_csv(     output.unannotated_genomes_chr,    sep="\t", index=False)
        unann_nonchr_df.to_csv(  output.unannotated_genomes_nonchr, sep="\t", index=False)

policy_root = Path(dependencies_path, "genbargo")
policy_pin = Path(snakefile_path, "data/genbargo-revision.txt")
# Genbargo reads its policy code and every bundled evidence table (journal and preprint
#  approvals, study and initiative policies) by default. Track all of them so that a change
#  to any decision input reruns the filter and is recorded in the provenance.
policy_files = sorted({str(policy_root / "filter_assemblies.py")}
                      | {str(p) for p in policy_root.glob("genbargo/*.py")}
                      | {str(p) for p in policy_root.glob("assembly_specifications/*") if p.is_file()})

rule filter_embargoed_genomes:
    """
    This goes through the annotated and unannotated genome files and filters these based on
      embargo status. It uses a conservative option to future-proof databases s.t. even if
      annotations are released at the end of the embargo period.

    outfiles for one:
      annotated_chr_20250829_all_20250903.tsv
      annotated_chr_20250829_all_20250903_fewerColumns.tsv
      annotated_chr_20250829_embargoed_20250903.tsv
      annotated_chr_20250829_embargoed_20250903_fewerColumns.tsv
      annotated_chr_20250829_notembargoed_20250903.tsv
      annotated_chr_20250829_notembargoed_20250903_fewerColumns.tsv
      annotated_chr_20250829_report.txt
    """
    input:
        annotat = config["tool"] + "/output/annotated_genomes_chr_{datetime}.tsv",
        unannot = config["tool"] + "/output/unannotated_genomes_chr_{datetime}.tsv",
        pin = str(policy_pin),
        policies = policy_files,
        clearing = os.path.join(src_path, "unknown_policy.py"),
        publications = config.get("embargo_publications") or str(policy_root / "assembly_specifications/publications_manual.tsv")
    output:
        provenance = config["tool"] + "/output/embargo_filtered/policy_{datetime}.json",
        annotated_all   = config["tool"] + "/output/embargo_filtered/annotated_chr_all_{datetime}.tsv",
        annotated_emb   = config["tool"] + "/output/embargo_filtered/annotated_chr_embargoed_{datetime}.tsv",
        annotated_non   = config["tool"] + "/output/embargo_filtered/annotated_chr_notembargoed_{datetime}.tsv",
        annotated_rep   = config["tool"] + "/output/embargo_filtered/annotated_chr_report_{datetime}.txt",
        unannotat_all   = config["tool"] + "/output/embargo_filtered/unannotated_chr_all_{datetime}.tsv",
        unannotat_emb   = config["tool"] + "/output/embargo_filtered/unannotated_chr_embargoed_{datetime}.tsv",
        unannotat_non   = config["tool"] + "/output/embargo_filtered/unannotated_chr_notembargoed_{datetime}.tsv",
        unannotat_rep   = config["tool"] + "/output/embargo_filtered/unannotated_chr_report_{datetime}.txt"
    threads: 1
    params:
        actual_revision = lambda wc: revision(policy_root),
        evaluation_date = lambda wc: str(config.get("embargo_as_of") or datetime.strptime(wc.datetime[:8], "%Y%m%d").date()),
        # Genbargo holds an assembly for review when no public-use policy matches it.
        # Chrombase treats such an assembly as public unless this is set to False.
        clear_unknown = bool(config.get("clear_no_matching_policy", True))
    resources:
        time    = 5, # 5 minutes
        runtime = 5,
        mem_mb = 1000
    run:
        import json
        import subprocess
        import tempfile
        import shutil
        from datetime import date
        day = date.fromisoformat(params.evaluation_date)
        if Path(input.pin).read_text().strip() != params.actual_revision:
            raise ValueError("Genbargo revision differs from the pin. Run make update-genbargo.")
        outdir = Path(output.provenance).parent
        cleared_unknown = {}
        with tempfile.TemporaryDirectory(dir=outdir) as tmp:
            for route, source in (("annotated", input.annotat), ("unannotated", input.unannot)):
                prefix = route + "_chr"
                subprocess.run([sys.executable, str(policy_root / "filter_assemblies.py"), "-t", source,
                                "-c", "--no-dashboard", "--as-of", day.isoformat(),
                                "--publications-manual", input.publications, "-p", prefix, "-d", tmp], check=True)
                found = {item: Path(tmp, f"{prefix}_{item}_{day:%Y%m%d}.{'txt' if item == 'report' else 'tsv'}")
                         for item in ("all", "embargoed", "notembargoed", "report")}
                if params.clear_unknown:
                    from unknown_policy import clear_unknown
                    tables = [pd.read_csv(found[item], sep="\t", low_memory=False)
                              for item in ("all", "embargoed", "notembargoed")]
                    *tables, moved = clear_unknown(*tables)
                    for item, table in zip(("all", "embargoed", "notembargoed"), tables):
                        table.to_csv(found[item], sep="\t", index=False)
                    cleared_unknown[route] = len(moved)
                    with found["report"].open("a") as report:
                        report.write(f"\nChrombase cleared {len(moved)} assemblies held only because no "
                                     "public-use policy matches them (EmbargoBasis no_matching_policy).\n")
                for item, src in found.items():
                    shutil.move(src, outdir / f"{prefix}_{item}_{wildcards.datetime}{src.suffix}")
            provenance = dict(scrape_date=wildcards.datetime, embargo_as_of=day.isoformat(),
                              genbargo_revision=params.actual_revision, conservative=True,
                              clear_no_matching_policy=params.clear_unknown, cleared_no_matching_policy=cleared_unknown,
                              policies={str(Path(p).relative_to(policy_root)): digest(p) for p in input.policies},
                              reviewed_publications=entry(input.publications, outdir),
                              candidates={key: entry(p, outdir) for key, p in
                                          (("annotated", input.annotat), ("unannotated", input.unannot))})
            Path(output.provenance).write_text(json.dumps(provenance, indent=2) + "\n")

rule db_for_downloading_limited_human:
    """
    This filters the humans from the nonannotated, non-embargoed genomes.
    Takes that filtered file and the annotated, chr-scale genomes and saves them to a new directory.
    """
    input:
        policy = rules.filter_embargoed_genomes.output.provenance,
        annotated_non   = config["tool"] + "/output/embargo_filtered/annotated_chr_notembargoed_{datetime}.tsv",
        unannotat_non   = config["tool"] + "/output/embargo_filtered/unannotated_chr_notembargoed_{datetime}.tsv"
    output:
        snapshot = config["tool"] + "/output/for_downloading_humanfilt/selection_{datetime}.json",
        annotated_non   = config["tool"] + "/output/for_downloading_humanfilt/annotated_chr_notembargoed_{datetime}.tsv",
        unannotat_non   = config["tool"] + "/output/for_downloading_humanfilt/unannotated_chr_notembargoed_humanfilt_{datetime}.tsv"
    threads: 1
    resources:
        time    = 5, # 5 minutes
        runtime = 5,
        mem_mb = 1000
    run:
        # copy the annotated file (python)
        import shutil
        shutil.copyfile(input.annotated_non, output.annotated_non)

        # For the non-annotated, read in with pandas and filter "Homo sapiens"
        #  out of the column: "Assembly BioSample Description Organism Name"
        df = pd.read_csv(input.unannotat_non, sep="\t")
        df = df.loc[df["Organism Name"] != "Homo sapiens"]
        df = df.loc[df["Organism Taxonomic ID"] != 9606]
        df.to_csv(output.unannotat_non, sep="\t", index=False)
        import json
        dest = Path(output.snapshot)
        provenance = json.loads(Path(input.policy).read_text())
        for candidate in provenance["candidates"].values():
            candidate["path"] = os.path.relpath(Path(input.policy).parent / candidate["path"], dest.parent)
        pub = provenance["reviewed_publications"]
        pub["path"] = os.path.relpath(Path(input.policy).parent / pub["path"], dest.parent)
        snapshot = dict(version=1, **provenance, selection={
            "annotated_chr": entry(output.annotated_non, dest.parent),
            "unannotated_chr": entry(output.unannotat_non, dest.parent)})
        dest.write_text(json.dumps(snapshot, indent=2) + "\n")

rule export_cohort:
    input:
        intake = expand(config["tool"] + "/input/{taxid}_{{datetime}}_annotmarked.tsv", taxid=config["taxids"]),
        screens = expand(config["tool"] + "/input/{taxid}_{{datetime}}_nuclear.tsv", taxid=config["taxids"]),
        selected = expand(config["tool"] + "/input/selected_genomes_{taxid}_{{datetime}}.tsv", taxid=config["taxids"]),
        emb_a = rules.filter_embargoed_genomes.output.annotated_all,
        emb_u = rules.filter_embargoed_genomes.output.unannotat_all,
        final_a = rules.db_for_downloading_limited_human.output.annotated_non,
        final_u = rules.db_for_downloading_limited_human.output.unannotat_non,
        ignored = os.path.join(snakefile_path, "data/assembly_ignore_list.txt")
    output:
        all = config["tool"] + "/output/cohort_{datetime}.tsv",
        taxa = config["tool"] + "/output/one_per_taxon_{datetime}.tsv"
    run:
        from cohort import ACC, ledger, per_taxon
        def read_all(paths):
            return [pd.read_csv(path, sep="\t", low_memory=False) for path in paths]
        statuses = pd.concat(read_all(input.screens)).set_index(ACC)["nuclear_screen"].to_dict()
        ignored = ignored_accessions(input.ignored)
        final = set(pd.concat(read_all([input.final_a, input.final_u]))[ACC])
        frame = ledger(read_all(input.intake), statuses, read_all(input.selected),
                       read_all([input.emb_a, input.emb_u]), final, ignored)
        frame.to_csv(output.all, sep="\t", index=False)
        per_taxon(frame).to_csv(output.taxa, sep="\t", index=False)

rule history_of_assemblies_filtered:
    """
    Takes in the genome report and outputs the stats of the dataframe for different points in time.
      - This rule is for the filtered version of the dataset, in which each species can occur in multiple categories.
      - This is better for looking at the datasets that will be used for whole-genome comparisons.
    Step backward 7 days in time until we run out of assemblies to consider.
    """
    input:
        report_tsv = config["tool"] + "/input/{taxid}_{datetime}_annotmarked.tsv",
        screen = rules.screen_nuclear_molecules.output.status,
        ignored = os.path.join(snakefile_path, "data/assembly_ignore_list.txt"),
    output:
        report     = config["tool"] + "/input/report_history_filtered_{taxid}_{datetime}.tsv",
    threads: 1
    resources:
        time    = 5, # 5 minutes
        runtime = 5,
        mem_mb = 1000
    params:
        day_step = 7
    run:
        historical_view_dfs = []
        # load in and clean up the dataframe
        df = load_and_cleanup_NCBI_datasets_tsv_df(input.report_tsv, ignored_accessions(input.ignored))
        df = df.merge(pd.read_csv(input.screen, sep="\t"), on="Assembly Accession", how="left", validate="many_to_one")

        # go back in time 7 days at a time until we run out of assemblies to consider
        # go back until January 2000
        jan2000 = datetime.strptime("2000-01-01", '%Y-%m-%d')
        current_date = datetime.strptime(wildcards.datetime[:8], "%Y%m%d").strftime('%Y-%m-%d')
        while current_date >= jan2000.strftime('%Y-%m-%d'):
            # print to sys.stderr in a progress-bar type configuration that just prints out the date
            print("   Filtering on or before date: {}".format(current_date), file=sys.stderr, end="\r")
            # filter the dataframe to only include assemblies that were released before seven_days_ago
            dftemp = df.loc[df["Assembly Release Date"] <= current_date].copy()
            # annotations may have come at a later date
            future = dftemp["Annotation Release Date"] > current_date
            dftemp.loc[future, "is_annotated"] = 0
            dftemp.loc[future, "Annotation Release Date"] = np.nan
            # if there are no assemblies left, then we are done
            # print out the dataset summary table
            dftemp = filter_raw_genome_df(dftemp, [], suppress_text = True)
            summarydf = dataset_summary_table(dftemp, assembly_release_date = current_date)
            historical_view_dfs.append(summarydf)
            current_date = datetime.strptime(current_date, '%Y-%m-%d')
            current_date = (current_date - timedelta(days=params.day_step)).strftime('%Y-%m-%d')
        # print a newline to keep the progress bar on the screen/in the log
        print("   Filtering on or before date: {}".format(current_date), file=sys.stderr)
        # concatenate all the dataframes together
        concatdf = pd.concat(historical_view_dfs)
        # save to the output
        concatdf.to_csv(output.report, sep="\t", index=False)

rule assembly_report_plot_filtered:
    """
    Make a pdf of the filtered dataset assembly report.
    """
    input:
        report          = config["tool"] + "/input/report_history_filtered_{taxid}_{datetime}.tsv",
        plotting_script = os.path.join(snakefile_path, "scripts/plot_NCBI_genomes_history.py")
    output:
        pdf             = config["tool"] + "/input/report_history_filtered_{taxid}_{datetime}.pdf",
    threads: 1
    resources:
        time    = 1, # 5 minutes
        runtime = 1,
        mem_mb = 500
    shell:
        """
        python {input.plotting_script} -i {input.report} -o {output.pdf}
        """

rule history_of_assemblies_raw:
    """
    Takes in the genome report and outputs the stats of the dataframe for different points in time.
      - This rule is for the raw version of the dataset, in which each species can only occur in one category.
      - This is more accurate for looking at the absolute growth of the NCBI dataset over time.
    Step backward 7 days in time until we run out of assemblies to consider.
    """
    input:
        report_tsv = config["tool"] + "/input/{taxid}_{datetime}.tsv",
    output:
        report     = config["tool"] + "/input/report_history_raw_{taxid}_{datetime}.tsv",
    threads: 1
    resources:
        time    = 5, # 5 minutes
        runtime = 5,
        mem_mb = 1000
    params:
        day_step = 7
    run:
        historical_view_dfs = []
        # load in and clean up the dataframe
        df = load_and_cleanup_NCBI_datasets_tsv_df(input.report_tsv, hardcoded_ignore_accessions)

        # go back in time 7 days at a time until we run out of assemblies to consider
        # go back until January 2000
        jan2000 = datetime.strptime("2000-01-01", '%Y-%m-%d')
        current_date = datetime.strptime(wildcards.datetime[:8], "%Y%m%d").strftime('%Y-%m-%d')
        while current_date >= jan2000.strftime('%Y-%m-%d'):
            # print to sys.stderr in a progress-bar type configuration that just prints out the date
            print("   Filtering on or before date: {}".format(current_date), file=sys.stderr, end="\r")
            # filter the dataframe to only include assemblies that were released before seven_days_ago
            dftemp = df.loc[df["Assembly Release Date"] <= current_date]
            # if there are no assemblies left, then we are done
            # print out the dataset summary table
            # sort by Assembly Accession, then Annotation release date, preferring the ones with annotations first
            dftemp = dftemp.sort_values(by=["Assembly Accession", "Annotation Release Date"], ascending=[True, False])
            # drop duplicates, keeping the first one
            dftemp = dftemp.drop_duplicates(subset=["Assembly Accession"], keep="first")
            # add the columns called "chrscale" and "annotated", set them to False
            dftemp = dftemp.assign(chrscale=False, annotated=False)
            # for "Annotation Release Date", make the cells after current date NaN
            dftemp.loc[dftemp["Annotation Release Date"] > current_date, "Annotation Release Date"] = np.nan
            # if Annotation Release Date is NaN, then set "annotated" to False, otherwise True. We already handled False, just do True
            dftemp.loc[~dftemp["Annotation Release Date"].isna(), "annotated"] = True
            # if Assembly level == "Chromosome", then set "chrscale" to True
            dftemp.loc[dftemp["Assembly Level"] == "Chromosome", "chrscale"] = True
            summarydf = dataset_summary_table(dftemp, assembly_release_date = current_date)
            historical_view_dfs.append(summarydf)
            current_date = datetime.strptime(current_date, '%Y-%m-%d')
            current_date = (current_date - timedelta(days=params.day_step)).strftime('%Y-%m-%d')
        # print a newline to keep the progress bar on the screen/in the log
        print("   Filtering on or before date: {}".format(current_date), file=sys.stderr)
        # concatenate all the dataframes together
        concatdf = pd.concat(historical_view_dfs)
        # save to the output
        concatdf.to_csv(output.report, sep="\t", index=False)

rule assembly_report_plot_raw:
    """
    Make a pdf of the raw dataset assembly report.
    """
    input:
        report          = config["tool"] + "/input/report_history_raw_{taxid}_{datetime}.tsv",
        plotting_script = os.path.join(snakefile_path, "scripts/plot_NCBI_genomes_history.py")
    output:
        pdf             = config["tool"] + "/input/report_history_raw_{taxid}_{datetime}.pdf",
    threads: 1
    resources:
        time  = 1, # 5 minutes
        runtime = 1,
        mem_mb = 500
    shell:
        """
        python {input.plotting_script} -i {input.report} -o {output.pdf}
        """

## TODO -implement this rule to summarize all the chromosome-scale genomes
#rule generate_report_allchr:
#    """
#    Generate a report that summarizes the genome provenance of all the chromosome-scale genomes.
#    """
#    input:
#        annotated_non   = config["tool"] + "/output/for_downloading_humanfilt/annotated_chr_notembargoed_{datetime}.tsv",
#        unannotat_non   = config["tool"] + "/output/for_downloading_humanfilt/unannotated_chr_notembargoed_humanfilt_{datetime}.tsv"
#    output:
#        report          = config["tool"] + "/output/for_downloading_humanfilt/report_allchr_{datetime}.txt"