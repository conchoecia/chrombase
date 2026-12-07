from snakemake.utils import min_version

# Earlier releases can remove existing update() outputs on a failed job.
min_version("9.14.0")

rule dlChrs:
    """Stage and verify all three files on the database filesystem."""
    output:
        stage = temp(directory(genome_dir + "/.verified-chromosomes"))
    retries: 3
    params:
        datasets = os.path.join(bin_path, "datasets")
    threads: 4
    resources:
        mem_mb = GenDB.dlChrs_get_mem_mb,
        runtime = lambda wc, attempt: GenDB.dlChrs_get_runtime(config["assemAnn_to_scaflen"][wc.assemAnn], attempt),
        download_slots = 1
    script:
        "download_chromosomes.py"

# Keep scheduler cleanup of failed compute jobs away from published outputs.
# The controller only links and renames files on the shared database filesystem.
localrules: publishChromosomes

rule publishChromosomes:
    input:
        stage = rules.dlChrs.output.stage
    output:
        allscaf = update(ensure(genome_dir + "/{assemAnn}.scaffold_df.all.tsv", non_empty=True)),
        chrscaf = update(ensure(genome_dir + "/{assemAnn}.scaffold_df.chr.tsv", non_empty=True)),
        fasta = update(ensure(genome_dir + "/{assemAnn}.chr.fasta.gz", non_empty=True))
    script:
        "publish_download.py"
