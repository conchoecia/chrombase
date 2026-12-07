import csv
import json
import shutil
import subprocess
import sys
from pathlib import Path

import pytest
import yaml

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))
import database_releases as db
from assembly_refresh import (
    ACCESSION,
    FIELDS,
    confirm,
    membership,
    preview,
    source_spec,
    write_table,
)


def working_build(root):
    root.mkdir()
    accession = "GCF_000000001.1"
    files = {k: f"{accession}.{k}.gz" for k in db.ASSETS}
    for field, filename in files.items():
        (root / filename).write_bytes((field + "-original").encode())
    manifest = root / "NCBI_odp_db.annotated.chr.yaml"
    manifest.write_text(
        yaml.safe_dump(
            {"species": {"Sample-1": dict(assembly_accession=accession, **files)}}
        )
    )
    return manifest, files


def test_versions_survive_inplace_writes_and_working_cleanup(tmp_path, monkeypatch):
    manifest, files = working_build(tmp_path / "work")
    cfg = {
        "release_store": str(tmp_path / "archive"),
        "release_name": "paper",
        "manifests": {"animals": str(manifest)},
    }
    before = db.plan(cfg)
    assert before[0] == 3 and before[1] == before[2]
    assert not Path(cfg["release_store"]).exists()
    v1 = db.publish(cfg)
    sample = lambda release: yaml.safe_load(
        (release / "manifests/animals.yaml").read_bytes()
    )["species"]["Sample-1"]
    p1 = sample(v1)
    assert db.publish(cfg) == v1
    assert db.plan(cfg)[2] == 0
    live_genome = manifest.parent / files["genome"]
    assert not live_genome.samefile(p1["genome"])
    live_genome.write_bytes(b"genome-modified")
    with pytest.raises(ValueError, match="different inputs"):
        db.publish(cfg)
    assert Path(p1["genome"]).read_bytes() == b"genome-original"
    v2 = db.publish(dict(cfg, release_name="next"))
    p2 = sample(v2)
    for field in ("proteins", "chrom"):
        assert Path(p1[field]).samefile(p2[field])
    assert not Path(p1["genome"]).samefile(p2["genome"])
    assert db.releases(cfg) == ["next", "paper"]
    shutil.rmtree(manifest.parent)
    assert db.verify(cfg) == 4
    assert db.verify(dict(cfg, release_name="next")) == 4
    assert len(list((Path(cfg["release_store"]) / "objects").glob("*/*"))) == 4
    Path(p2["genome"]).chmod(0o644)
    Path(p2["genome"]).write_bytes(b"corrupt")
    with pytest.raises(ValueError, match="Checksum mismatch"):
        db.verify(dict(cfg, release_name="next"))


def test_receipts_failure_and_lock(tmp_path, monkeypatch):
    manifest, files = working_build(tmp_path / "work")
    store = tmp_path / "archive"
    cfg = {
        "release_store": store,
        "release_name": "r1",
        "manifests": {"deposited": manifest},
    }
    output = manifest.parent / "odp_ncbi_genome_db" / "output"
    output.mkdir(parents=True)
    acc = "GCF_000000001.1"
    tsv = output / "table.tsv"
    tsv.write_text(ACCESSION + "\n" + acc + "\n")
    record = {
        "route": "annotated_chr",
        "counted_accessions": 1,
        "effective_membership_sha256": membership([acc]),
        "selection_file": str(tsv),
        "selection_sha256": db.digest(tsv),
    }
    receipt = output / "annotated_chr.selection.json"
    receipt.write_text(json.dumps(record))
    with (
        db.directory_lock(manifest.parent, True),
        pytest.raises(ValueError, match="in progress"),
    ):
        db.publish(cfg)
    # Failure after the first asset has been staged must not reveal a release or leak new objects.
    protein = manifest.parent / files["proteins"]
    protein.unlink()
    with pytest.raises(FileNotFoundError):
        db.publish(cfg)
    assert db.releases(cfg) == [] and list((store / "objects").glob("*/*")) == []
    protein.write_text("protein")
    out = db.publish(cfg)
    assert (
        out / "provenance/deposited/route-selection.tsv"
    ).read_bytes() == tsv.read_bytes()
    assert (
        json.loads((out / "provenance/deposited/receipt.json").read_bytes()) == record
    )
    tsv.write_text("altered")
    with pytest.raises(ValueError, match="differs from its receipt"):
        db.publish(dict(cfg, release_name="next"))
    monkeypatch.chdir(out / "manifests")
    with pytest.raises(ValueError, match="published release"):
        db.lock_working_build()


def test_keep_both_is_one_explicit_decision(tmp_path):
    old, new = tmp_path / "old.tsv", tmp_path / "new.tsv"
    blank = tmp_path / "blank.tsv"
    for p, ids in [(old, ["GCA_1.1"]), (new, ["GCA_1.2", "GCA_2.1"]), (blank, [])]:
        write_table(p, [ACCESSION], [{ACCESSION: a} for a in ids])
    plan = tmp_path / "plan"
    rows = preview(
        source_spec(None, [old, blank]), source_spec(None, [new, blank]), plan
    )
    for row in rows:
        row["apply"] = "both"
    write_table(plan / "changes.tsv", FIELDS, rows)
    with pytest.raises(ValueError, match="both for a version"):
        confirm(plan, tmp_path / "bad")
    next(r for r in rows if r["change"] == "add")["apply"] = "no"
    write_table(plan / "changes.tsv", FIELDS, rows)
    out = tmp_path / "selected"
    assert confirm(plan, out) == (1, 2)
    with (out / "annotated_chr.tsv").open() as f:
        assert [r[ACCESSION] for r in csv.DictReader(f, delimiter="\t")] == [
            "GCA_1.1",
            "GCA_1.2",
        ]
    approve_all = tmp_path / "all"
    assert confirm(plan, approve_all, accept_all=True) == (2, 2)
    with (approve_all / "annotated_chr.tsv").open() as f:
        assert {r[ACCESSION] for r in csv.DictReader(f, delimiter="\t")} == {
            "GCA_1.1",
            "GCA_1.2",
            "GCA_2.1",
        }


def test_two_versions_and_multiple_marker_sets(tmp_path):
    manifest, files = working_build(tmp_path / "work")
    v1 = "GCF_000000001.1"
    v2 = "GCF_000000001.2"
    species = yaml.safe_load(manifest.read_bytes())["species"]
    second = {field: filename.replace(v1, v2) for field, filename in files.items()}
    for field, filename in second.items():
        (manifest.parent / filename).write_bytes(
            (manifest.parent / files[field]).read_bytes()
        )
    species["Sample-2"] = {"assembly_accession": v2, **second}
    manifest.write_text(yaml.safe_dump({"species": species}))
    marker_manifest = manifest.parent / "NCBI_odp_db.unannotated.other.yaml"
    species["Sample-2"]["proteins"] = "other-marker.pep.gz"
    (manifest.parent / "other-marker.pep.gz").write_bytes(b"another marker set")
    marker_manifest.write_text(yaml.safe_dump({"species": species}))
    cfg = {
        "release_store": tmp_path / "store",
        "release_name": "r",
        "manifests": {"annotated": manifest, "projected": marker_manifest},
    }
    out = db.publish(cfg)
    a, b = [
        yaml.safe_load((out / "manifests" / f"{label}.yaml").read_bytes())["species"]
        for label in ("annotated", "projected")
    ]
    assert {fields["assembly_accession"] for fields in a.values()} == {v1, v2}
    assert a["Sample-1"]["genome"] != a["Sample-2"]["genome"]
    assert Path(a["Sample-1"]["genome"]).samefile(b["Sample-2"]["genome"])
    assert (
        Path(a["Sample-2"]["proteins"]).read_bytes()
        != Path(b["Sample-2"]["proteins"]).read_bytes()
    )
    assert db.verify(cfg) == 14


def test_recover_interrupted_publication(tmp_path):
    manifest, files = working_build(tmp_path / "work")
    cfg = {
        "release_store": str(tmp_path / "archive"),
        "release_name": "first",
        "manifests": {"set": str(manifest)},
    }
    db.publish(cfg)
    cfg["release_name"] = "interrupted"
    genome = manifest.parent / files["genome"]
    genome.write_bytes(b"interrupted content")
    orphan = db.object_path(Path(cfg["release_store"]), db.digest(genome))
    # Kill the process after the first object import, before any release is visible.
    child = """
import json, os, sys
sys.path.insert(0, sys.argv[1])
import database_releases as db
capture = db.capture
def crash(*args):
    capture(*args)
    os._exit(71)
db.capture = crash
db.publish(json.loads(sys.argv[2]))
"""
    result = subprocess.run(
        [sys.executable, "-c", child, str(Path(db.__file__).parent), json.dumps(cfg)],
        check=False,
    )
    assert (
        result.returncode == 71 and orphan.is_file() and db.releases(cfg) == ["first"]
    )
    genome.write_bytes(b"final content")
    db.publish(dict(cfg, release_name="next"))
    assert not orphan.exists() and db.releases(cfg) == ["first", "next"]
    assert db.verify(dict(cfg, release_name="first")) == 4


def test_archival_copy_fallback_and_duplicate_content(tmp_path, monkeypatch):
    import errno

    manifest, files = working_build(tmp_path / "work")
    cfg = {
        "release_store": str(tmp_path / "archive"),
        "release_name": "v1",
        "manifests": {"set": str(manifest)},
    }

    def no_reflinks(*_):
        raise OSError(errno.EOPNOTSUPP, "no reflinks")

    monkeypatch.setattr(db.fcntl, "ioctl", no_reflinks)
    db.publish(cfg)
    # Same bytes, different source paths, no room for a second full copy.
    duplicate = tmp_path / "duplicate"
    shutil.copytree(manifest.parent, duplicate)
    monkeypatch.setattr(
        db.shutil, "disk_usage", lambda _: type("Usage", (), {"free": 0})()
    )
    newer = dict(
        cfg, release_name="v2", manifests={"set": str(duplicate / manifest.name)}
    )
    assert db.publish(newer).is_dir()
    for field in db.ASSETS:
        suffix = Path("files", "set", "GCF_000000001.1", files[field])
        assert (tmp_path / "archive/releases/v1" / suffix).samefile(
            tmp_path / "archive/releases/v2" / suffix
        )
    (duplicate / files["proteins"]).write_text("novel content")
    with pytest.raises(OSError, match="Insufficient space"):
        db.publish(dict(newer, release_name="v3"))
    assert db.releases(newer) == ["v1", "v2"]


def test_real_snakemake_release_targets(tmp_path):
    snake = shutil.which("snakemake")
    if snake is None:
        pytest.skip("Snakemake not installed")
    smk = Path(__file__).resolve().parents[1] / "chrombase_releases.snakefile"
    manifest, files = working_build(tmp_path / "source")
    store = tmp_path / "store"
    config = tmp_path / "config.yaml"
    config.write_text(
        yaml.safe_dump(
            {
                "release_store": str(store),
                "release_name": "v1",
                "manifests": {"ref": str(manifest)},
            }
        )
    )

    def run(*args, success=True, force=False):
        result = subprocess.run(
            [
                snake,
                "-s",
                str(smk),
                "--cores",
                "1",
                "--force-use-threads",
                *(["--forceall"] if force else []),
                "--configfile",
                str(config),
                "--",
                *args,
            ],
            cwd=tmp_path,
            check=False,
            text=True,
            capture_output=True,
        )
        assert (result.returncode == 0) is success, result.stdout + result.stderr
        return result.stdout + result.stderr

    assert "logical bytes" in run("plan_release")
    run("publish_release")
    assert "Verified 4" in run("verify_release")
    assert "v1" in run("list_releases")
    (manifest.parent / files["genome"]).write_text("new contents")
    assert "different inputs" in run("publish_release", success=False, force=True)
    assert "Verified 4" in run("verify_release")
