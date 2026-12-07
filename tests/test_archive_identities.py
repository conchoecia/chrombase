"""Exercise release permissions with two real unprivileged identities in a disposable fixture."""

import csv
import os
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path

import yaml

REPO = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO / "src"))
import database_releases as db

WRITER, READER, GROUP = 21001, 21002, 21000


def run_role(role, root):
    store = root / "archive"
    work = root / "build"
    manifest = work / "manifest.yaml"
    cfg = {
        "release_store": str(store),
        "release_name": "paper",
        "manifests": {"animals": str(manifest)},
        "pin_owner": "author",
        "pin_project": "paper",
    }
    trial = dict(cfg, release_name="trial")
    if role == "prepare":
        os.umask(0o027)
        assets = {field: field + ".gz" for field in db.ASSETS}
        for field, filename in assets.items():
            (work / filename).write_bytes(field.encode())
        manifest.write_text(
            yaml.safe_dump(
                {"species": {"sample": dict(assembly_accession="GCA_1.1", **assets)}}
            )
        )
        for name, text in [
            ("current", "GCA_1.1\n"),
            ("candidate", "GCA_1.2\n"),
            ("empty", ""),
        ]:
            (work / name).write_text("Assembly Accession\n" + text)
        os.umask(0o002)  # A shared group must still get a read-only archive.
        db.publish(cfg)
        db.publish(trial)
        db.change_pin(cfg, add=True)
        return

    subprocess.run(
        [
            sys.executable,
            str(REPO / "scripts/check_archive_access.py"),
            "--store",
            str(store),
            "--release",
            "paper",
            "--writer-uid",
            str(WRITER),
            "--role",
            role,
        ],
        check=True,
    )
    case = unittest.TestCase()
    if role == "writer":
        # An older archive might grant the readers group write permission.
        store.chmod(0o2770)
        with case.assertRaises(PermissionError):
            db.change_pin(cfg, add=False)
        store.chmod(0o2750)
        db.change_pin(cfg, add=False)
        case.assertIn(
            "Retired: trial",
            db.retention(dict(cfg, delete_name="trial"), single=True, apply=True),
        )
        db.publish(dict(cfg, release_name="next"))
        case.assertEqual(db.releases(cfg), ["next", "paper"])
        case.assertNotIn("author", db.list_pins(cfg))
        return
    case.assertGreater(db.verify(cfg), 0)
    archived = yaml.safe_load(
        (store / "releases/paper/manifests/animals.yaml").read_bytes()
    )
    case.assertEqual(
        Path(archived["species"]["sample"]["genome"]).read_bytes(), b"genome"
    )
    preview = root / "agent" / "preview"
    subprocess.run(
        [
            sys.executable,
            str(REPO / "scripts/review_refresh.py"),
            "plan",
            "--current-tsvs",
            work / "current",
            work / "empty",
            "--candidate-tsvs",
            work / "candidate",
            work / "empty",
            "--out",
            preview,
        ],
        check=True,
    )
    with (preview / "changes.tsv").open() as table:
        rows = list(csv.DictReader(table, delimiter="\t"))
    case.assertEqual(
        [(r["change"], r["apply"]) for r in rows], [("version update", "no")]
    )
    # A valid unpinned target distinguishes permission denial from pin protection.
    case.assertIn("trial", db.retention(dict(cfg, delete_name="trial"), single=True))
    for operation in (
        lambda: db.publish(dict(cfg, release_name="forbidden")),
        lambda: db.change_pin(cfg, add=False),
        lambda: db.change_pin(trial, add=True),
        lambda: db.retention(dict(cfg, delete_name="trial"), single=True, apply=True),
        lambda: db.retention(dict(cfg, keep_last=1), single=False, apply=True),
        lambda: (store / "release-pins.json").open("r+b"),
        lambda: (store / "releases/trial/release.json").unlink(),
    ):
        with case.assertRaises(PermissionError):
            operation()
    case.assertEqual(db.releases(cfg), ["paper", "trial"])
    case.assertIn("paper\tauthor\tpaper", db.list_pins(cfg))
    case.assertGreater(db.verify(cfg), 0)


@unittest.skipUnless(
    os.geteuid() == 0, "requires a disposable POSIX environment able to switch UIDs"
)
class ArchiveIdentityTest(unittest.TestCase):
    def test_roles(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            root.chmod(0o755)
            for name, uid in [
                ("archive", WRITER),
                ("build", WRITER),
                ("agent", READER),
            ]:
                path = root / name
                path.mkdir()
                os.chown(path, uid, GROUP)
                path.chmod(0o2750)
            for role, uid in [
                ("prepare", WRITER),
                ("reader", READER),
                ("writer", WRITER),
            ]:
                with self.subTest(role=role):
                    subprocess.run(
                        [sys.executable, __file__, role, tmp],
                        cwd=tmp,
                        check=True,
                        user=uid,
                        group=GROUP,
                        extra_groups=[],
                        umask=0o002,
                    )


if __name__ == "__main__":
    if len(sys.argv) == 3:
        run_role(sys.argv[1], Path(sys.argv[2]))
    else:
        unittest.main()
