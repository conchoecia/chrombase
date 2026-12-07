"""
Program  : GenDB_build_db_annotated.snakefile
Language : snakemake
Date     : 2023-10-01
Author   : Darrin T. Schultz
Email    : darrin.schultz@univie.ac.at
Github   : https://github.com/conchoecia/odp
License  : GNU GENERAL PUBLIC LICENSE, Version 3, 29 June 2007. See the LICENSE file.

Updates:
  - September 2025 - updates for chrombase

This takes the list of annotated and unannotated genomes and prepares a database from them for ODP.

The program requires that either a directory of the annotated and unannotated genome lists be provided.

Otherwise the user has to specify specific paths to those tsv files.

# Use `find odp_ncbi_genome_db/ -type f -exec touch {} +` to touch all of the files
#  in this directory after updating the pipeline to avoid re-downloading everything.
"""

import pandas as pd
from datetime import datetime
import yaml

# This block imports fasta-parser as fasta and GebDB
import os
import sys
snakefile_path = os.path.dirname(os.path.realpath(workflow.snakefile))
dependencies_path = os.path.join(snakefile_path, "dependencies")
sys.path.insert(1, dependencies_path)
import fasta
src_path = os.path.join(snakefile_path, "src")
sys.path.insert(1, src_path)
import GenDB

# figure out where bin is because we need to use some outside tools
bin_path = os.path.join(snakefile_path, "bin")

configfile: "config.yaml"
config["tool"] = "odp_ncbi_genome_db"

# Do some logic to see if the user has procided enough information for us to analyse the genomes
config = GenDB.opening_logic_GenDB_build_db(config, chr_scale = True, annotated = True)

# Print some info about the files that we found.
printed = False
if not printed:
    GenDB.print_gendb_config_summary(config, chr_scale=True, annotated=True)
    printed = True

wildcard_constraints:
    taxid="[0-9]+",

# first we must load in all of the files. Only do it once
onstart:
    from database_releases import lock_working_build
    lock_working_build()
    from assembly_refresh import check_refresh
    check_refresh(config, ["NCBI_odp_db.annotated.chr.yaml"])

rule all:
    input:
        config["tool"] + "/output/" + config["selection_route"] + ".selection.json",
        expand(config["tool"] + "/output/source_data/annotated_genomes/{assemAnn}/{assemAnn}.chr.fasta.gz",
            assemAnn = config["assemAnn"]),
        expand(config["tool"] + "/output/source_data/annotated_genomes/{assemAnn}/{assemAnn}.chrFilt.pep.gz",
            assemAnn = config["assemAnn"]),
        expand(config["tool"] + "/output/source_data/annotated_genomes/{assemAnn}/{assemAnn}.chrFilt.chrom.gz",
            assemAnn = config["assemAnn"]),
        "NCBI_odp_db.annotated.chr.yaml",
        "NCBI_odp_sp_list.annotated.chr.txt"

genome_dir = config["tool"] + "/output/source_data/annotated_genomes/{assemAnn}"
include: "scripts/chromosome_download.smk"

rule dlPepGff:
    """
    Because the other rule downloads only the chromosome-scale scaffolds, we need to download
      the pep file and gff file for this entry.

    The data package is downloaded into a job-local temporary directory and only protein.faa
      and genomic.gff are extracted from it, so no pepDl/ directory, zip or NCBI metadata files
      are left in the database. A failed download now fails the job instead of being ignored.
    """
    output:
        stage = temp(directory(genome_dir + "/.verified-annotations"))
    retries: 3
    params:
        datasets = os.path.join(bin_path, "datasets"),
    threads: 1
    resources:
        mem_mb  = 987, # Usually only uses 100MB of RAM
        runtime = 10,
        download_slots = 1
    script:
        "scripts/download_annotations.py"

localrules: publishAnnotations

rule publishAnnotations:
    input:
        stage = rules.dlPepGff.output.stage
    output:
        protein = temp(update(ensure(genome_dir + "/{assemAnn}.pep", non_empty=True))),
        gff = temp(update(ensure(genome_dir + "/{assemAnn}.gff", non_empty=True)))
    script:
        "scripts/publish_download.py"

rule prep_chrom_file_from_NCBI:
    """
    This takes the output files from the NCBI database and puts them into the file format we need for odp, clink, et cetera

    This works with gzipped fasta files.
    """
    input:
        genome   = config["tool"] + "/output/source_data/annotated_genomes/{assemAnn}/{assemAnn}.chr.fasta.gz",
        protein  = config["tool"] + "/output/source_data/annotated_genomes/{assemAnn}/{assemAnn}.pep",
        gff      = config["tool"] + "/output/source_data/annotated_genomes/{assemAnn}/{assemAnn}.gff"
    output:
        chrom  = temp(ensure(config["tool"] + "/output/source_data/annotated_genomes/{assemAnn}/{assemAnn}.chrFilt.chrom", non_empty=True)),
        pep    = temp(ensure(config["tool"] + "/output/source_data/annotated_genomes/{assemAnn}/{assemAnn}.chrFilt.pep",   non_empty=True)),
        report = ensure(config["tool"] + "/output/source_data/annotated_genomes/{assemAnn}/{assemAnn}.chrFilt.report.txt", non_empty=True)
    threads: 1
    retries: 4 # failures here are mostly data problems that more RAM or time will not fix
    resources:
        mem_mb  = GenDB.prep_chrom_get_mem_mb, # shouldn't take much RAM, 231228 - I have seen mostly 200 MB or less. Sometimes it blows up to multiple GB.
        time    = GenDB.prep_chrom_get_time,    # Most of these end by 5 minutes, but occassionally they take longer.
        runtime = GenDB.prep_chrom_get_time
    params:
        chromgen = os.path.join(snakefile_path, "scripts", "NCBIgff2chrom.py"),
        prefix  = config["tool"] + "/output/source_data/annotated_genomes/{assemAnn}/{assemAnn}.chrFilt"
    shell:
        """
        rm -f {output.chrom} {output.pep} {output.report} 2>/dev/null
        python {params.chromgen} \
            -f {input.genome} \
            -p {input.protein} \
            -g {input.gff} \
            --union \
            -o {params.prefix}
        """

rule gzPepGff:
    """
    This gzips the pep and gff files to conserve disk space.
    """
    input:
        chrom  = config["tool"] + "/output/source_data/annotated_genomes/{assemAnn}/{assemAnn}.chrFilt.chrom",
        pep    = config["tool"] + "/output/source_data/annotated_genomes/{assemAnn}/{assemAnn}.chrFilt.pep",
    output:
        chrom  = config["tool"] + "/output/source_data/annotated_genomes/{assemAnn}/{assemAnn}.chrFilt.chrom.gz",
        pep    = config["tool"] + "/output/source_data/annotated_genomes/{assemAnn}/{assemAnn}.chrFilt.pep.gz",
    threads: 1
    resources:
        mem_mb  = 4007, # shouldn't take a lot of RAM.
        time    = 10, # 1 minutes
        runtime = 10
    shell:
        """
        # first gzip the chrom file
        gzip < {input.chrom} > {output.chrom}
        # second gzip the pep file. This will be bigger.
        gzip < {input.pep} > {output.pep}
        """

rule generate_assembled_config_entry:
    """
    Print out a small piece of a yaml file specifically for ODP.
    These will be gathered and concatenated later.
    """
    input:
        scaffolds         = rules.publishChromosomes.output.chrscaf,
        annotated_genomes = ancient(config["annotated_genome_chr_tsv"]),
        genome            = config["tool"] + "/output/source_data/annotated_genomes/{assemAnn}/{assemAnn}.chr.fasta.gz",
        protein           = config["tool"] + "/output/source_data/annotated_genomes/{assemAnn}/{assemAnn}.chrFilt.pep.gz",
        chrom             = config["tool"] + "/output/source_data/annotated_genomes/{assemAnn}/{assemAnn}.chrFilt.chrom.gz",
        report            = config["tool"] + "/output/source_data/annotated_genomes/{assemAnn}/{assemAnn}.chrFilt.report.txt",
    output:
        yaml   = ensure(config["tool"] + "/output/source_data/annotated_genomes/{assemAnn}/{assemAnn}.yaml.part", non_empty=True),
    params:
        # This doesn't need to be in input. The file itself can change, but as long as we have the assembly already this rule does
        #   not need to be run again.
    threads: 1
    resources:
        mem_mb  = 1999,
        time    = 10,
        runtime = 10
    run:
        # load in the dataframe of the annotated genomes
        df = pd.read_csv(input.annotated_genomes, sep="\t")
        # strip leading and trailing whitespace from the column names because pandas can screw up sometimes
        df.columns = df.columns.str.strip()

        # minscaflen is the smallest chromosome-scale scaffold that carries a protein, minus 1000 bp.
        #  It used to be read from the per-scaffold table in the NCBIgff2chrom.py report, which the bundled
        #  version of that script no longer writes. The lengths come from the scaffold table saved by dlChrs.
        scaf_df = pd.read_csv(input.scaffolds, sep="\t")
        scafs_with_proteins = set(pd.read_csv(input.chrom, sep="\t", header=None, usecols=[1],
                                              dtype=str).iloc[:, 0])
        minscaflen = GenDB.shortest_protein_scaffold(scaf_df, scafs_with_proteins) - 1000

        row = df.loc[df["Assembly Accession"] == wildcards.assemAnn]
        taxid = int(row["Organism Taxonomic ID"].values[0])

        # s is the output string.
        # h is headspace. Currently 2 spaces because the odp yaml files are compoased like so:
        #species:
        #  Sp_name:
        #    taxid:
        #    genus:
        #    species:
        #    assembly_accession:
        #    proteins:
        #    chrom:
        #    genome:
        #    minscaflen:
        #    ....

        # genus
        try:
            genus = row["Organism Name"].values[0].split(" ")[0]
        except:
            genus = row["Organism Name"].values[0]
        # species
        try:
            species = row["Organism Name"].values[0].split(" ")[1]
        except:
            species = "None"
        # cleanup the species name
        species = species.replace("sp.", "sp")
        assemAnn = wildcards.assemAnn

        # now we strip unwanted characters from the genus, species name, and assembly accession
        strip_these_chars = [" ", "_", "-",]
        for char in strip_these_chars:
            genus = genus.replace(char, "")
            species = species.replace(char, "")
            assemAnn = assemAnn.replace(char, "")


        if "|" in [genus, species, taxid, wildcards.assemAnn]:
            raise ValueError("You cannot have a | character in the genus, species, taxid, or assembly accession.")
        # We currently cannot have "_" characters in the species name because of problems it causes downstream with snakemake.
        spstring = "{}{}-{}-{}".format(genus, species, taxid, assemAnn)
        # if there are more than three '-' characters in the string, then we have a problem.
        if spstring.count("-") > 3:
            raise ValueError("There are too many '-' characters in the string: {}".format(spstring))
        h = "  "
        s = ""
        s += h + "{}:\n".format(spstring)
        s += h + h + "assembly_accession: {}\n".format(wildcards.assemAnn)
        s += h + h + "taxid:              {}\n".format(str(int(taxid)))
        s += h + h + "genus:              {}\n".format(genus)
        s += h + h + "species:            {}\n".format(species)
        s += h + h + "proteins:           {}\n".format(os.path.abspath(input.protein))
        s += h + h + "chrom:              {}\n".format(os.path.abspath(input.chrom))
        s += h + h + "genome:             {}\n".format(os.path.abspath(input.genome))
        s += h + h + "minscafsize:        {}\n".format(str(int(minscaflen)))

        # write the string to the output
        with open(output.yaml, "w") as f:
            f.write(s)

rule collate_assembled_config_entries:
    """
    Concatenate all of the yaml files together into one big file.
    """
    input:
        selection = rules.build_selection_record.output,
        yaml_parts = expand(config["tool"] + "/output/source_data/annotated_genomes/{assemAnn}/{assemAnn}.yaml.part",
                            assemAnn=config["assemAnn"])
    output:
        yaml = update(ensure("NCBI_odp_db.annotated.chr.yaml", non_empty=True))
    threads: 1
    resources:
        mem_mb  = 2003,
        time    = 10,
        runtime = 10
    run:
        collate_yaml_parts(input.yaml_parts, output.yaml)

rule generate_species_list_for_timetree:
    """
    Generates a list of species that are in this database.
    One species per line.
    """
    input:
        yaml    = "NCBI_odp_db.annotated.chr.yaml"
    output:
        sp_list = "NCBI_odp_sp_list.annotated.chr.txt"
    threads: 1
    resources:
        mem_mb  = 2004,
        time    = 10,
        runtime = 10
    run:
        # open the yaml file into a dictionary
        with open(input.yaml, "r") as f:
            yaml_dict = yaml.load(f, Loader=yaml.FullLoader)
        # open the output file for writing
        with open(output.sp_list, "w") as f:
            # loop through the dictionary and write the species names to the file
            for sp in yaml_dict["species"]:
                f.write("{}\t{}\n".format(yaml_dict["species"][sp]["genus"], yaml_dict["species"][sp]["species"]))
