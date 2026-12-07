import csv
import json
import os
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

    def run(*args, success=True, force=False, overrides=()):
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
                *(["--config", *overrides] if overrides else []),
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
    cfg = yaml.safe_load(config.read_bytes())
    cfg["keep_last"] = 1
    cfg["release_name"] = "v2"
    config.write_text(yaml.safe_dump(cfg))
    run("publish_release")
    config.write_text(yaml.safe_dump(dict(cfg, release_name="v1")))
    assert "different inputs" in run("publish_and_prune", success=False)
    paper = ["release_name=v1", "pin_owner=Alex", "pin_project=scallop paper"]
    assert "Pinned: v1" in run("pin_release", overrides=paper)
    assert "v1\tAlex\tscallop paper" in run("list_release_pins")
    assert "Retired: (none)" in run("prune_releases")
    assert "Alex (scallop paper)" in run(
        "delete_release", success=False, overrides=["delete_name=v1"]
    )
    assert "Unpinned: v1" in run("unpin_release", overrides=paper)
    assert "Would retire: v1" in run("plan_prune_releases")
    assert "Retired: v1" in run("prune_releases")
    config.write_text(yaml.safe_dump(dict(cfg, release_name="v3")))
    assert "Retired: v2" in run("publish_and_prune")
    shutil.rmtree(manifest.parent)
    config.write_text(
        yaml.safe_dump(
            {
                "release_store": str(store),
                "keep_last": 1,
                "delete_name": "v3",
                "release_name": "v3",
            }
        )
    )
    assert "Verified 4" in run("verify_release")
    assert "Would retire: v3" in run("plan_delete_release")
    assert "Retired: v3" in run("delete_release")
    assert "Retired: (none)" in run("delete_release", force=True)


def test_same_size_rewrite_in_one_filesystem_tick(tmp_path, monkeypatch):
    manifest, files = working_build(tmp_path / "work")
    store = tmp_path / "store"
    cfg = {
        "release_store": store,
        "release_name": "first",
        "manifests": {"set": manifest},
    }
    genome = manifest.parent / files["genome"]
    original_sig = db.signature
    stalled = original_sig(genome)
    stalled[-2:] = [2**63 - 1] * 2
    monkeypatch.setattr(
        db, "signature", lambda p: stalled if p == genome else original_sig(p)
    )
    first = db.publish(cfg)
    original = genome.read_bytes()
    genome.write_bytes(b"x" * len(original))
    assert db.plan(cfg)[2] == len(original)
    with pytest.raises(ValueError, match="different inputs"):
        db.publish(cfg)
    second = db.publish(dict(cfg, release_name="second"))
    assert next(first.glob("files/*/*/*genome*")).read_bytes() == original
    assert next(second.glob("files/*/*/*genome*")).read_bytes() == genome.read_bytes()


def test_rolling_retention_and_one_off_deletion(tmp_path):
    manifest, files = working_build(tmp_path / "work")
    store = tmp_path / "archive"
    cfg = {
        "manifests": {"animals": manifest},
        "release_store": store,
        "keep_last": 1,
        "protect_releases": ["z-paper"],
    }
    genome = manifest.parent / files["genome"]
    protein = manifest.parent / files["proteins"]
    # An object is shared by both middle releases, and by neither survivor.
    for i, label in enumerate(["z-paper", "m-middle", "a-middle", "b-current"]):
        genome.write_text(f"genome-{i}")
        protein.write_text(
            "private-to-middle" if i in (1, 2) else "shared-by-survivors"
        )
        out = db.publish(dict(cfg, release_name=label))
        assert next(out.glob("files/*/*/*genome*")).read_bytes() == genome.read_bytes()
        if i == 0:
            descriptor = out / "release.json"
            doc = json.loads(descriptor.read_bytes())
            doc.pop("published_at_ns")
            descriptor.chmod(0o644)
            descriptor.write_bytes(db.json_bytes(doc))
            os.utime(descriptor, ns=(100, 100))
            assert db.publish(dict(cfg, release_name=label)) == out
    all_objects = set((store / "objects").glob("*/*"))
    preview = db.retention(cfg, single=False)
    assert (
        "Would retire: m-middle, a-middle" in preview
        and "3 objects, 33 logical bytes" in preview
    )
    assert (
        set((store / "objects").glob("*/*")) == all_objects
        and not (store / "retired").exists()
    )
    with (
        db.directory_lock(store, False),
        pytest.raises(ValueError, match="in progress"),
    ):
        db.retention(cfg, single=False, apply=True)
    assert db.retention(cfg, single=False, apply=True) == preview.replace(
        "Would retire", "Retired"
    )
    assert len(all_objects - set((store / "objects").glob("*/*"))) == 3
    assert db.releases(cfg) == ["b-current", "z-paper"]
    for label in db.releases(cfg):
        assert db.verify(dict(cfg, release_name=label)) == 4
    assert protein.read_text() == "shared-by-survivors"
    with pytest.raises(ValueError, match="protected"):
        db.retention(dict(cfg, delete_name="z-paper"), single=True, apply=True)
    with pytest.raises(ValueError, match="was retired"):
        db.publish(dict(cfg, release_name="m-middle"))
    assert "0 objects" in db.retention(cfg, single=False, apply=True)
    assert "1 object," in db.retention(
        dict(cfg, delete_name="b-current"), single=True, apply=True
    )
    assert db.verify(dict(cfg, release_name="z-paper")) == 4


def test_interrupted_retirement_replays_only_approved_names(tmp_path, monkeypatch):
    manifest, files = working_build(tmp_path / "work")
    store = tmp_path / "store"
    cfg = {"release_store": store, "manifests": {"animals": manifest}, "keep_last": 1}
    genome = manifest.parent / files["genome"]
    for i in range(3):
        genome.write_text(f"genome {i}")
        db.publish(dict(cfg, release_name=f"v{i}"))
    original = db.write_atomic

    def interrupt(path, data):
        if path == store / "retired" / "v1":
            raise InterruptedError("stopped after detaching the second release")
        original(path, data)

    with monkeypatch.context() as m:
        m.setattr(db, "write_atomic", interrupt)
        with pytest.raises(InterruptedError):
            db.retention(cfg, single=False, apply=True)
    assert db.verify(dict(cfg, release_name="v2")) == 4
    with pytest.raises(ValueError, match="Interrupted"):
        db.retention(cfg, single=False)
    # Publishing finishes the recorded retirement before adding a new release.
    db.publish(dict(cfg, release_name="v3"))
    assert db.releases(cfg) == ["v2", "v3"]
    assert {p.name for p in (store / "retired").iterdir()} == {"v0", "v1"}
    assert len(list((store / "objects").glob("*/*"))) == 3
    for label in db.releases(cfg):
        assert db.verify(dict(cfg, release_name=label)) == 4
    assert "0 objects" in db.retention(
        dict(cfg, delete_name="v1"), single=True, apply=True
    )


def test_paper_pins_survive_other_configs_and_independent_unpins(tmp_path):
    manifest, _ = working_build(tmp_path / "work")
    store = tmp_path / "archive"
    for label in ("older", "latest"):
        db.publish(
            {
                "release_store": store,
                "release_name": label,
                "manifests": {"animals": manifest},
            }
        )
    archive = {"release_store": store}
    cleanup = {**archive, "keep_last": 1, "delete_name": "older"}
    alex = {
        **archive,
        "release_name": "older",
        "pin_owner": "Alex",
        "pin_project": "Scallop paper",
    }
    bo = {**alex, "pin_owner": "Bo"}
    atlas = {**alex, "pin_project": "Marine atlas"}
    assets = list((store / "objects").glob("*/*"))
    for pin in (alex, bo, atlas):
        db.change_pin(pin, add=True)
    assert "Already pinned" in db.change_pin(alex, add=True)
    assert len(list((store / "objects").glob("*/*"))) == len(assets)
    assert "Would retire: (none)" in db.retention(cleanup, single=False)
    for pin in (alex, bo):
        db.change_pin(pin, add=False)
        assert "No matching pin" in db.change_pin(pin, add=False)
    assert db.list_pins(archive).splitlines() == [
        "release\towner\tproject",
        "older\tAlex\tMarine atlas",
    ]
    assert "Retired: (none)" in db.retention(cleanup, single=False, apply=True)
    with pytest.raises(ValueError, match="Alex \\(Marine atlas\\)"):
        db.retention(cleanup, single=True, apply=True)
    assert db.verify(alex) == 4
    db.change_pin(atlas, add=False)
    assert "Would retire: (none)" in db.retention(
        dict(cleanup, protect_releases=["older"]), single=False
    )
    assert "Retired: older" in db.retention(cleanup, single=False, apply=True)
    assert db.verify(dict(archive, release_name="latest")) == 4
    with pytest.raises(ValueError, match="retired release"):
        db.change_pin(alex, add=True)


def test_pins_and_interrupted_retirement(tmp_path, monkeypatch):
    manifest, _ = working_build(tmp_path / "work")
    store = tmp_path / "store"
    cfg = {
        "release_store": store,
        "manifests": {"set": manifest},
        "keep_last": 1,
        "pin_owner": "Alex",
        "pin_project": "Marine atlas",
    }
    for label in ("older", "latest"):
        db.publish(dict(cfg, release_name=label))
    with db.directory_lock(store, True), pytest.raises(ValueError, match="in progress"):
        db.change_pin(dict(cfg, release_name="older"), add=True)
    original = db.finish_retirement

    def interrupt(s):
        if (s / ".release-transactions/retire.json").exists():
            raise InterruptedError
        original(s)

    with monkeypatch.context() as m:
        m.setattr(db, "finish_retirement", interrupt)
        with pytest.raises(InterruptedError):
            db.retention(cfg, single=False, apply=True)
    with pytest.raises(ValueError, match="already being retired"):
        db.change_pin(dict(cfg, release_name="older"), add=True)
    db.change_pin(dict(cfg, release_name="latest"), add=True)
    db.retention(cfg, single=False, apply=True)
    assert db.list_pins(cfg).endswith("latest\tAlex\tMarine atlas")
    assert db.verify(dict(cfg, release_name="latest")) == 4
    (store / "release-pins.json").write_text('{"format": 2}')
    with pytest.raises(ValueError, match="Invalid release pin register"):
        db.retention(dict(cfg, delete_name="latest"), single=True, apply=True)
    assert db.releases(cfg) == ["latest"]


def test_retention_configuration_errors_preserve_releases(tmp_path):
    manifest, _ = working_build(tmp_path / "work")
    cfg = {
        "release_store": tmp_path / "store",
        "release_name": "v1",
        "manifests": {"animals": manifest},
    }
    db.publish(cfg)
    for count in (0, -1, None, True, "1"):
        with pytest.raises(ValueError, match="positive integer"):
            db.retention(dict(cfg, keep_last=count), single=False, apply=True)
    for bad, reason in [
        ({"delete_name": "../v1"}, "Invalid"),
        ({"delete_name": "typo"}, "Unknown release"),
        ({"delete_name": "v1", "protect_releases": ["typo"]}, "Unknown protected"),
    ]:
        with pytest.raises(ValueError, match=reason):
            db.retention(dict(cfg, **bad), single=True, apply=True)
    assert db.verify(cfg) == 4
