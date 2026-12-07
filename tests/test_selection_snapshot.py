import json
import os
from pathlib import Path
import shutil
import subprocess
import sys

import pandas as pd
import pytest
import yaml

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))
from selection_snapshot import entry, read_snapshot
from cohort import differences, per_taxon
from assembly_refresh import confirm, preview, source_spec
import GenDB


def test_snapshots_verify_both_routes(tmp_path):
    inputs = {}
    for route in ("annotated_chr", "unannotated_chr"):
        path = tmp_path / (route + ".tsv")
        path.write_text("Assembly Accession\n")
        inputs[route] = entry(path, tmp_path)
    snap = tmp_path / "selection_20250906.json"
    snap.write_text(json.dumps(dict(version=1, selection=inputs)))
    paths, info = read_snapshot(snap)
    assert set(paths) == set(inputs)
    assert info["snapshot_file"] == str(snap.resolve())
    (tmp_path / "unannotated_chr.tsv").write_text("changed")
    with pytest.raises(ValueError, match="changed"):
        read_snapshot(snap)


def test_legacy_directory_without_a_snapshot(tmp_path):
    path = tmp_path / "annotated_genomes_chr_20250906.tsv"
    path.write_text("Assembly Accession\tAssembly Stats Total Ungapped Length\nGCA_1.1\t100\n")
    with pytest.warns(UserWarning, match="There are no accession TSV files"):
        config = GenDB.opening_logic_GenDB_build_db({"directory": str(tmp_path)}, True, True)
    assert config["assemAnn"] == ["GCA_1.1"]
    assert config["selection_sha256"] == entry(path, tmp_path)["sha256"]
    assert config["verified_snapshot"] is None
    with pytest.raises(ValueError, match="exactly one"):
        GenDB.opening_logic_GenDB_build_db({"directory": str(tmp_path), "selection_snapshot": "other"}, True, True)
    with path.open("a") as stream:
        stream.write("GCA_1.1\t100\n")
    with pytest.raises(ValueError, match="duplicate"):
        GenDB.opening_logic_GenDB_build_db({"accession_tsvs": {"annotated_chr": str(path)}}, True, True)


@pytest.mark.parametrize("kind", ["annotated", "unannotated"])
def test_cached_build_rollback_and_empty_selection(tmp_path, kind):
    executable = shutil.which("snakemake")
    if not executable:
        pytest.skip("requires Snakemake on PATH")
    project = Path(__file__).resolve().parents[1]
    checkout = tmp_path / "checkout"
    checkout.mkdir()
    for name in ("src", "scripts", "dependencies"):
        (checkout / name).symlink_to(project / name, target_is_directory=True)
    (checkout / "data").mkdir()
    ignore = checkout / "data/temporary_ignore_list.txt"
    ignore.write_text("# temporary exclusions\n")
    workflow = checkout / f"chrombase_build_db_{kind}_chr.snakefile"
    shutil.copyfile(project / workflow.name, workflow)
    lg = tmp_path / "markers"
    (lg / "aligned").mkdir(parents=True)
    (lg / "genes.rbh").write_text("rbh\n")
    assemblies = ["GCA_000000001.1", "GCA_000000002.1"]
    route = kind + "_chr"
    dates = ("20250906", "20260906")
    for day, selected in zip(dates, (assemblies[:1], assemblies)):
        records = {}
        for name in ("annotated_chr", "unannotated_chr"):
            tsv = tmp_path / f"{name}_notembargoed_{day}.tsv"
            tsv.write_text("Assembly Accession\tAssembly Stats Total Ungapped Length\n" +
                           "".join(f"{acc}\t100\n" for acc in selected))
            records[name] = entry(tsv, tmp_path)
        snapshot = tmp_path / f"selection_{day}.json"
        snapshot.write_text(json.dumps(dict(version=1, selection=records, scrape_date=day)))

    output = tmp_path / "odp_ncbi_genome_db/output"
    cached = {}
    for i, acc in enumerate(assemblies):
        prefix = output / "source_data" / f"{kind}_genomes" / acc
        prefix.mkdir(parents=True)
        part = ".yaml.part" if kind == "annotated" else "_annotated_with_markers.yaml.part"
        annotation = ".chrFilt" if kind == "annotated" else "_annotated_with_markers"
        for suffix in (".chr.fasta.gz", annotation + ".chrom.gz", annotation + ".pep.gz"):
            product = prefix / (acc + suffix)
            product.write_bytes(b"cached")
            cached[product] = product.stat().st_mtime_ns
        (prefix / (acc + part)).write_text(f"  {acc}:\n    genus: Genus\n    species: species{i}\n")

    suffix = "annotated.chr" if kind == "annotated" else "unannotated.markers"
    manifest = tmp_path / f"NCBI_odp_db.{suffix}.yaml"
    species_file = tmp_path / f"NCBI_odp_sp_list.{suffix}.txt"
    receipt = output / (route + ".selection.json")
    # Run the production wrapper with its actual rerun flags, substituting only
    # the scheduler so this offline regression can run on a workstation.
    commands = tmp_path / "commands"
    commands.mkdir()
    local_snakemake = commands / "snakemake"
    local_snakemake.write_text(
        "#!/usr/bin/env python3\nimport os, sys\nargs = sys.argv[1:]\n"
        "assert args[args.index('--executor') + 1] == 'slurm'\n"
        "args[args.index('--executor') + 1] = 'local'\n"
        "index = args.index('--slurm-logdir')\ndel args[index:index+2]\n"
        "program = os.environ['TEST_SNAKEMAKE']\n"
        "os.execv(program, [program, '--force-use-threads', '--cores', '1', *args])\n"
    )
    local_snakemake.chmod(0o755)
    env = dict(os.environ, PATH=str(commands) + os.pathsep + os.environ["PATH"],
               CHROMBASE=str(checkout), TEST_SNAKEMAKE=executable, JOBS="1")

    def build(selector, expected, blocked=False):
        (tmp_path / "config.yaml").write_text(yaml.safe_dump(dict(LG_db_directories=[str(lg)], **selector)))
        result = subprocess.run(["bash", checkout / "scripts/run_build_slurm.sh", kind], cwd=tmp_path,
                                env=env, capture_output=True, text=True)
        if blocked:
            assert result.returncode != 0 and "Refresh requires confirmation" in result.stdout + result.stderr
        else:
            assert result.returncode == 0, result.stdout + result.stderr
        assert list(yaml.safe_load(manifest.read_text())["species"]) == expected
        assert species_file.read_text().splitlines() == [f"Genus\tspecies{assemblies.index(acc)}" for acc in expected]
        assert {path: path.stat().st_mtime_ns for path in cached} == cached
        record = json.loads(receipt.read_text())
        assert record["counted_accessions"] == len(expected)
        return record

    assert build({"directory": "."}, assemblies)["scrape_date"] == dates[1]
    older = tmp_path / f"selection_{dates[0]}.json"
    latest = tmp_path / f"selection_{dates[1]}.json"
    build({"selection_snapshot": str(older)}, assemblies, blocked=True)

    def reviewed(name, current, candidate):
        where = tmp_path / name
        preview(current, candidate, where)
        output_dir = tmp_path / (name + "-confirmed")
        confirm(where, output_dir, accept_all=True)
        return {"selection_snapshot": str(output_dir / "selection.json")}

    base = source_spec(latest, None)
    older_spec = source_spec(older, None)
    approved = reviewed("rollback", base, older_spec)
    record = build(approved, assemblies[:1])
    assert record["refresh_review"]["candidate_inputs"]["scrape_date"] == dates[0]
    # Reusing the same confirmation once applied is idempotent.
    build(approved, assemblies[:1])

    tsv = tmp_path / "legacy.tsv"
    tsv.write_text("Assembly Accession\tAssembly Stats Total Ungapped Length\n")
    unannotated = tsv
    if kind == "unannotated":
        unannotated = tmp_path / f"{route}_notembargoed_{dates[0]}.tsv"
        ignore.write_text(assemblies[0] + "\n")
    empty = source_spec(None, [tsv, unannotated], ignore)
    for path in (tsv, ignore):
        os.utime(path, (1, 1))
    build({"accession_tsvs": {route: str(unannotated)}}, assemblies[:1], blocked=True)
    empty_config = reviewed("empty", older_spec, empty)
    record = build(empty_config, [])
    if kind == "unannotated":
        assert record["refresh_review"]["candidate_inputs"]["ignore_sha256"] == entry(ignore, tmp_path)["sha256"]
        ignore.write_text("# include all rows\n")
        os.utime(ignore, (1, 1))
        restore = reviewed("restore", source_spec(empty_config["selection_snapshot"], None), older_spec)
        build(restore, assemblies[:1])
    else:
        assert record["temporary_ignore"] is None


def test_eligibility_changes_versions_and_replicates():
    old = pd.DataFrame({"accession": ["GCA_1.1", "GCA_7.1"], "included": [True, True]})
    new = pd.DataFrame(
        {
            "accession": ["GCA_1.2", "GCA_2.1", "GCA_7.1", "GCF_8.1"],
            "taxid": [2, 3, 8, 8],
            "included": [True, False, True, True],
            "selection_reason": ["selected", "organelle", "selected", "selected"],
            "annotation_route": ["projected", "projected", "projected", "downloaded"],
        }
    )
    changes = differences(old, new).set_index("accession")
    assert changes.loc["GCA_1.1", "replacement"] == "GCA_1.2"
    assert changes.loc["GCA_2.1", "change"] == "excluded"
    assert per_taxon(new).set_index("taxid").loc[8, "accession"] == "GCF_8.1"
