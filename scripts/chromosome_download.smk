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
    # pigz compresses the kept chromosomes. Across 370 annotated animal
    # assemblies a 4-CPU job kept about 2 CPUs busy (90th percentile 2.65), so
    # 2 CPUs bill about half as much and finish as fast.
    threads: int(config.get("download_threads", 2))
    resources:
        mem_mb = GenDB.dlChrs_get_mem_mb,
        runtime = lambda wc, attempt: GenDB.dlChrs_get_runtime(config["assemAnn_to_scaflen"][wc.assemAnn], attempt),
        download_slots = 1
    script:
        "download_chromosomes.py"

# Keep scheduler cleanup of failed compute jobs away from published outputs.
# The controller only links and renames files on the shared database filesystem.
localrules: publishChromosomes, build_selection_record

rule publishChromosomes:
    input:
        stage = rules.dlChrs.output.stage
    output:
        allscaf = update(ensure(genome_dir + "/{assemAnn}.scaffold_df.all.tsv", non_empty=True)),
        chrscaf = update(ensure(genome_dir + "/{assemAnn}.scaffold_df.chr.tsv", non_empty=True)),
        fasta = update(ensure(genome_dir + "/{assemAnn}.chr.fasta.gz", non_empty=True))
    script:
        "publish_download.py"

rule build_selection_record:
    input:
        selection = config["selection_file"],
        snapshot = [config["verified_snapshot"]["snapshot_file"]] if config["verified_snapshot"] else [],
        ignore_list = [config["temporary_ignore"]["path"]] if config["temporary_ignore"] else []
    output:
        config["tool"] + "/output/" + config["selection_route"] + ".selection.json"
    params:
        selection_sha256 = config["selection_sha256"],
        snapshot_sha256 = (config["verified_snapshot"] or {}).get("snapshot_sha256"),
        ignore_sha256 = (config["temporary_ignore"] or {}).get("sha256")
    run:
        import json
        from pathlib import Path
        from assembly_refresh import membership
        from selection_snapshot import digest
        if digest(input.selection) != params.selection_sha256:
            raise ValueError("The selection changed after the workflow loaded its accessions")
        if input.snapshot and digest(input.snapshot[0]) != params.snapshot_sha256:
            raise ValueError("The selected snapshot changed after the workflow loaded it")
        if input.ignore_list and digest(input.ignore_list[0]) != params.ignore_sha256:
            raise ValueError("The temporary ignore list changed after the workflow loaded it")
        record = dict(scrape_date=None, embargo_as_of=None, genbargo_revision=None)
        record.update(config["verified_snapshot"] or {})
        record.update(route=config["selection_route"], selection_file=str(Path(input.selection).resolve()),
                      selection_sha256=params.selection_sha256, counted_accessions=len(config["assemAnn"]),
                      temporary_ignore=config["temporary_ignore"],
                      effective_membership_sha256=membership(config["assemAnn"]))
        Path(output[0]).write_text(json.dumps(record, indent=2) + "\n")


def collate_yaml_parts(parts, output_file):
    """Stream the selected per-assembly YAML entries in selection order."""
    import shutil
    from pathlib import Path
    from tempfile import TemporaryDirectory
    with TemporaryDirectory(dir=Path(output_file).parent) as directory:
        staged = Path(directory, "manifest.yaml")
        with staged.open("wb") as destination:
            destination.write(b"species:\n" if parts else b"species: {}\n")
            for part in parts:
                with open(part, "rb") as source:
                    shutil.copyfileobj(source, destination)
        staged.replace(output_file)
