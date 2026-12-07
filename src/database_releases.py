"""Publish immutable, content-deduplicated ODP manifests from finished Chrombase builds."""

import errno
import fcntl
import hashlib
import json
import os
import re
import shutil
import stat
import time
from contextlib import ExitStack, contextmanager
from pathlib import Path
from tempfile import TemporaryDirectory

import yaml

from assembly_refresh import VERSION, membership
from selection_snapshot import digest

ASSETS = ("genome", "proteins", "chrom")
FICLONE = 0x40049409  # Linux _IOW(0x94, 9, int), clone into an open destination.
BLOCK = 1024 * 1024
_BUILD_LOCKS = {}


def name(value):
    if not isinstance(value, str) or not re.fullmatch(
        r"[A-Za-z0-9][A-Za-z0-9._-]*", value
    ):
        raise ValueError(f"Invalid release or manifest name: {value!r}")
    return value


@contextmanager
def directory_lock(path, exclusive):
    fd = os.open(path, os.O_RDONLY | os.O_DIRECTORY)
    try:
        try:
            fcntl.flock(
                fd, (fcntl.LOCK_EX if exclusive else fcntl.LOCK_SH) | fcntl.LOCK_NB
            )
        except BlockingIOError as exc:
            raise ValueError(
                f"Build or release publication in progress in {path}. Retry after it completes."
            ) from exc
        yield
    finally:
        os.close(fd)


def archive_directory(path):
    """Create each missing archive directory without granting write access to readers."""
    if not path.parent.is_dir():
        archive_directory(path.parent)
    path.mkdir(mode=0o755, exist_ok=True)


@contextmanager
def archive_lock(store, write):
    # The deployment chooses the writer via filesystem ownership, never a value
    # supplied by an invoking account in a config file or environment variable.
    if write:
        info = store.stat()
        if info.st_uid != os.geteuid():
            raise PermissionError(
                "Only the archive directory owner may change releases or pins."
            )
        if info.st_mode & 0o022:
            raise PermissionError(
                "The archive root must grant write access only to its owner."
            )
    with directory_lock(store, exclusive=write):
        yield


def lock_working_build():
    # Snakemake controller owns this descriptor until the process exits. Slurm
    # workers do not run controller hooks. No lock file is needed on the source.
    cwd = Path.cwd().resolve()
    if any((p / "release.json").is_file() for p in (cwd, *cwd.parents)):
        raise ValueError(
            "This is a published release. Run the build from its working directory."
        )
    if cwd not in _BUILD_LOCKS:
        stack = ExitStack()
        stack.enter_context(directory_lock(cwd, True))
        _BUILD_LOCKS[cwd] = stack


def signature(path):
    s = path.stat()
    if not stat.S_ISREG(s.st_mode):
        raise ValueError(f"Expected a regular file: {path}")
    return [s.st_dev, s.st_ino, s.st_size, s.st_mtime_ns, s.st_ctime_ns]


def json_bytes(value):
    return (json.dumps(value, indent=2, sort_keys=True) + "\n").encode()


def read_cache(root):
    cache = root / ".source-cache.json"
    return json.loads(cache.read_bytes()) if cache.is_file() else {}


def object_path(store, checksum):
    return store / "objects" / checksum[:2] / checksum[2:]


def trusted_source(prior, sig):
    return prior and len(prior) == 4 and prior[3] and prior[0] == sig


def recover_interrupted(store, transactions):
    # The publisher has exclusive access to the store. A hard kill can leave
    # a staged tree and imported objects that no published release references.
    for stage in transactions.glob("publish-*"):
        draft = stage / "release"
        if draft.exists():
            shutil.rmtree(draft)
        for imported in (stage / "imports").glob("*"):
            if not re.fullmatch(r"[0-9a-f]{64}", imported.name):
                continue
            obj = object_path(store, imported.name)
            if obj.is_file() and obj.samefile(imported) and obj.stat().st_nlink == 2:
                obj.unlink()
        shutil.rmtree(stage)


def capture(path, scratch, store, cache, existing_name, rollback):
    """Snapshot a mutable source before sharing the object between releases."""
    path = path.resolve(strict=True)
    sig = signature(path)
    prior = cache.get(str(path))
    if trusted_source(prior, sig):
        obj = object_path(store, prior[1])
        if obj.is_file() and obj.stat().st_size == sig[2]:
            if obj.stat().st_mtime_ns != prior[2] and digest(obj) != prior[1]:
                raise ValueError(f"Damaged release object: {obj}")
            return prior[1], sig

    # Hash before copying so identical bytes under a different accession or path
    # never need temporary room for a second full FASTA on a non-reflink store.
    # A filesystem may give two same-size rewrites the same mtime AND ctime.
    # Only reuse a hash later if the source timestamps had already settled
    # before this read, measured on the same filesystem. Older cache formats
    # and sources on another filesystem are rehashed.
    clock = scratch.parent.stat()
    settled = (
        sig[0] == clock.st_dev and max(sig[3:]) < clock.st_mtime_ns - 2_000_000_000
    )
    checksum = digest(path)
    obj = object_path(store, checksum)
    if obj.exists():
        if obj.stat().st_size != sig[2] or digest(obj) != checksum:
            raise ValueError(f"Damaged release object: {obj}")
    elif not existing_name:
        with path.open("rb") as source, scratch.open("xb") as dest:
            try:
                fcntl.ioctl(dest.fileno(), FICLONE, source.fileno())
            except OSError as exc:
                if exc.errno not in {
                    errno.EOPNOTSUPP,
                    errno.EXDEV,
                    errno.ENOTTY,
                    errno.EINVAL,
                    errno.ENOSYS,
                }:
                    raise
                if shutil.disk_usage(scratch.parent).free < sig[2]:
                    raise OSError(
                        errno.ENOSPC,
                        f"Insufficient space to copy {sig[2]:,} bytes for {path}",
                    )
                shutil.copyfileobj(source, dest, length=BLOCK)
        if digest(scratch) != checksum:
            raise ValueError(
                f"Source changed or archival copy verification failed: {path}"
            )
        scratch.chmod(0o444)
        archive_directory(obj.parent)
        imported = scratch.parent / "imports" / checksum
        scratch.rename(imported)
        os.link(imported, obj)
        rollback.callback(obj.unlink)
    if signature(path) != sig:
        raise ValueError(f"Source changed while publishing: {path}")
    if obj.exists():
        cache[str(path)] = [sig, checksum, obj.stat().st_mtime_ns, settled]
    return checksum, sig


def manifest_source(path):
    raw = path.read_bytes()
    doc = yaml.load(raw, Loader=getattr(yaml, "CSafeLoader", yaml.SafeLoader))
    if not isinstance(doc, dict) or not isinstance(doc.get("species"), dict):
        raise TypeError(f"Expected an ODP species mapping in {path}")
    return doc, hashlib.sha256(raw).hexdigest()


def accession(sample, fields):
    acc = fields.get("assembly_accession")
    if not acc:
        match = re.fullmatch(
            r"(GC[AF]_\d+\.\d+)\.chr\.fasta(?:\.gz)?", Path(fields["genome"]).name
        )
        acc = match[1] if match else sample
    if not isinstance(acc, str) or not VERSION.fullmatch(acc):
        raise ValueError(
            f"Cannot determine a versioned assembly accession for {sample}"
        )
    return acc


def provenance(manifest, accessions):
    if manifest.name == "NCBI_odp_db.annotated.chr.yaml":
        route = "annotated_chr"
    elif manifest.name.startswith("NCBI_odp_db.unannotated."):
        route = "unannotated_chr"
    else:
        return {}
    receipt = (
        manifest.parent / "odp_ncbi_genome_db" / "output" / (route + ".selection.json")
    )
    if not receipt.exists():
        return {}  # Legacy Chrombase directories can predate build receipts.
    raw = receipt.read_bytes()
    record = json.loads(raw)
    if record["route"] != route or record["counted_accessions"] != len(accessions):
        raise ValueError(f"Build receipt and manifest disagree: {manifest}")
    receipt_hash = record.get("effective_membership_sha256")
    if receipt_hash and receipt_hash != membership(accessions):
        raise ValueError(f"Build membership differs from receipt: {manifest}")

    def checked(path, expected):
        data = path.read_bytes()
        if hashlib.sha256(data).hexdigest() != expected:
            raise ValueError(f"Build input differs from its receipt: {path}")
        return data

    files = {"receipt.json": raw}
    table = Path(record["selection_file"])
    files["route-selection.tsv"] = checked(table, record["selection_sha256"])
    if not receipt_hash:
        import csv
        import io

        excluded = (record.get("temporary_ignore") or {}).get("excluded_accessions", [])
        members = {
            r["Assembly Accession"]
            for r in csv.DictReader(
                io.StringIO(files["route-selection.tsv"].decode()), delimiter="\t"
            )
        }
        if members.difference(excluded) != accessions:
            raise ValueError(
                f"Build membership differs from legacy receipt: {manifest}"
            )
    if record.get("snapshot_file"):
        snap = Path(record["snapshot_file"])
        files["source-snapshot.json"] = checked(snap, record["snapshot_sha256"])
        review = json.loads(files["source-snapshot.json"]).get("refresh_review")
        if review:
            d = review["decisions"]
            files["refresh-decisions.tsv"] = checked(
                snap.parent / d["path"], d["sha256"]
            )
    return files


def sources(config):
    paths = config.get("manifests")
    if not isinstance(paths, dict) or not paths:
        raise ValueError(
            "Configure manifests as a mapping of labels to finished ODP YAML files."
        )
    return {name(label): Path(p).resolve(strict=True) for label, p in paths.items()}


def canonical_inputs(manifests):
    files = {}
    for label, path in manifests.items():
        doc, checksum = manifest_source(path)
        accessions = set()
        assets = []
        for sample, fields in doc["species"].items():
            if not isinstance(fields, dict) or any(
                not isinstance(fields.get(k), str) or not fields[k] for k in ASSETS
            ):
                raise ValueError(
                    f"Missing genome, proteins or chrom path for {sample} in {path}"
                )
            acc = accession(sample, fields)
            if acc in accessions:
                raise ValueError(f"Duplicate accession {acc} in {path}")
            accessions.add(acc)
            for field in ASSETS:
                original = Path(fields[field])
                # Resolve relative inputs beside the source manifest, as when run from the build directory.
                source = (path.parent / original).absolute()
                if original.name in ("", ".", ".."):
                    raise ValueError(f"Invalid artifact name: {original}")
                rel = Path("files", label, acc, original.name)
                assets.append((fields, field, source, rel))
        files[label] = (doc, checksum, assets, provenance(path, accessions))
    return files


def release_root(config):
    if not config.get("release_store"):
        raise ValueError(
            "Set release_store to the directory for immutable Chrombase releases."
        )
    return Path(config["release_store"]).resolve()


def plan(config):
    store = release_root(config)
    name(config.get("release_name"))
    cached = read_cache(store)
    rows = canonical_inputs(sources(config))
    paths = {p.resolve() for _, _, assets, _ in rows.values() for _, _, p, _ in assets}
    total = unknown = 0
    for path in paths:
        sig = signature(path)
        prior = cached.get(str(path))
        total += sig[2]
        if prior and prior[0] == sig:
            checksum = prior[1] if trusted_source(prior, sig) else digest(path)
            if object_path(store, checksum).is_file():
                continue
        unknown += sig[2]
    return len(paths), total, unknown


def publish(config):
    store = release_root(config)
    release = name(config.get("release_name"))
    archive_directory(store)
    dest = store / "releases" / release
    with ExitStack() as locks:
        locks.enter_context(archive_lock(store, True))
        manifests = sources(config)
        check_archive_directories(store)
        transactions = store / ".release-transactions"
        archive_directory(transactions)
        recover_interrupted(store, transactions)
        finish_retirement(store)
        if (store / "retired" / release).exists():
            raise ValueError(
                f"Release name {release} was retired. Choose a new release_name."
            )
        for parent in sorted({p.parent for p in manifests.values()} - {store}):
            locks.enter_context(directory_lock(parent, False))
        existing = dest.exists()
        if existing and not (dest / "release.json").is_file():
            raise ValueError(f"Existing path is not a published release: {dest}")
        cache = read_cache(store)
        inputs = canonical_inputs(manifests)
        tracked = {}
        descriptor = {"format": 1, "name": release, "source_manifests": {}, "files": {}}
        archive_directory(store / "releases")
        with (
            TemporaryDirectory(dir=transactions, prefix="publish-") as tmp,
            ExitStack() as rollback,
        ):
            work = Path(tmp)
            staged = work / "release"
            archive_directory(staged)
            (work / "imports").mkdir()

            def small_file(rel, content):
                p = staged / rel
                archive_directory(p.parent)
                p.write_bytes(content)
                p.chmod(0o444)
                descriptor["files"][str(rel)] = hashlib.sha256(content).hexdigest()

            for label, (doc, source_hash, assets, provenance_files) in inputs.items():
                descriptor["source_manifests"][label] = source_hash
                for fields, field, source, rel in assets:
                    checksum, sig = capture(
                        source, work / "payload", store, cache, existing, rollback
                    )
                    if source in tracked and tracked[source] != sig:
                        raise ValueError(f"Source changed between references: {source}")
                    tracked[source] = sig
                    prior = descriptor["files"].get(str(rel))
                    if prior is not None and prior != checksum:
                        raise ValueError(f"Artifact name collision: {rel}")
                    if not existing and prior is None:
                        dst = staged / rel
                        archive_directory(dst.parent)
                        os.link(object_path(store, checksum), dst)
                    descriptor["files"][str(rel)] = checksum
                    fields[field] = str(dest / rel)
                small_file(
                    Path("manifests", label + ".yaml"),
                    yaml.safe_dump(doc, sort_keys=False).encode(),
                )
                for filename, data in provenance_files.items():
                    small_file(Path("provenance", label, filename), data)

            if any(signature(p) != sig for p, sig in tracked.items()) or any(
                digest(path) != descriptor["source_manifests"][label]
                for label, path in manifests.items()
            ):
                raise ValueError(
                    "A source changed during publication. Retry against a completed build."
                )
            if existing:
                previous = json.loads((dest / "release.json").read_bytes())
                if "published_at_ns" in previous:
                    descriptor["published_at_ns"] = previous["published_at_ns"]
            else:
                descriptor["published_at_ns"] = time.time_ns()
            data = json_bytes(descriptor)
            if existing and previous != descriptor:
                raise ValueError(
                    f"Release {release} already names different inputs. Choose a new release_name."
                )
            if not existing:
                (staged / "release.json").write_bytes(data)
                (staged / "release.json").chmod(0o444)
                staged.rename(dest)
            else:
                for rel, checksum in descriptor["files"].items():
                    p = dest / rel
                    obj = object_path(store, checksum)
                    if rel.startswith("files/"):
                        intact = p.is_file() and obj.is_file() and p.samefile(obj)
                    else:
                        intact = p.is_file() and digest(p) == checksum
                    if not intact:
                        raise ValueError(f"Damaged published release: {p}")
            rollback.pop_all()
            index = work / "cache.json"
            index.write_bytes(json_bytes(cache))
            index.chmod(index.stat().st_mode & 0o644)
            index.replace(store / ".source-cache.json")
    return dest


def verify(config):
    store = release_root(config)
    with directory_lock(store, False):
        return verify_files(store / "releases" / name(config.get("release_name")))


def verify_files(dest):
    record = json.loads((dest / "release.json").read_bytes())
    if record["format"] != 1 or record["name"] != dest.name:
        raise ValueError(f"Invalid release descriptor: {dest}")
    checked = set()
    for rel, expected in record["files"].items():
        path = (dest / rel).resolve(strict=True)
        if dest not in path.parents:
            raise ValueError(f"File outside release: {rel}")
        key = (*signature(path)[:2], expected)
        if key not in checked and digest(path) != expected:
            raise ValueError(f"Checksum mismatch: {path}")
        checked.add(key)
    return len(record["files"])


def releases(config):
    store = release_root(config)
    if not store.exists():
        return []
    with directory_lock(store, False):
        return sorted(
            p.parent.name for p in (store / "releases").glob("*/release.json")
        )


def release_inventory(store):
    inventory = {}
    for path in (store / "releases").iterdir():
        descriptor = path / "release.json"
        if path.is_symlink() or descriptor.is_symlink() or not descriptor.is_file():
            raise ValueError(f"Unrecognized release directory: {path}")
        record = json.loads(descriptor.read_bytes())
        if record.get("format") != 1 or record.get("name") != name(path.name):
            raise ValueError(f"Invalid release descriptor: {descriptor}")
        objects = {v for k, v in record["files"].items() if k.startswith("files/")}
        if any(not re.fullmatch(r"[0-9a-f]{64}", checksum) for checksum in objects):
            raise ValueError(f"Invalid object checksum in {descriptor}")
        # Format-1 releases published before timestamps were recorded also work.
        published = record.get("published_at_ns", descriptor.stat().st_mtime_ns)
        inventory[path.name] = (published, objects)
    return inventory


def pin_text(value):
    if not isinstance(value, str) or not value.strip() or not value.isprintable():
        raise ValueError(
            "pin_owner and pin_project must each be nonempty, single-line text."
        )
    return value.strip()


def read_pins(store):
    path = store / "release-pins.json"
    if path.is_symlink():
        raise ValueError(f"Unexpected symlink in archive: {path}")
    if not path.exists():
        return set()
    record = json.loads(path.read_bytes())
    if (
        not isinstance(record, dict)
        or record.get("format") != 1
        or not isinstance(record.get("pins"), list)
    ):
        raise ValueError(f"Invalid release pin register: {path}")
    return {
        (name(pin["release"]), pin_text(pin["owner"]), pin_text(pin["project"]))
        for pin in record["pins"]
    }


def change_pin(config, *, add):
    store = release_root(config)
    label = name(config.get("release_name"))
    owner = pin_text(config.get("pin_owner"))
    project = pin_text(config.get("pin_project"))
    pin = (label, owner, project)
    with archive_lock(store, True):
        check_archive_directories(store)
        pins = read_pins(store)
        if add:
            journal = store / ".release-transactions" / "retire.json"
            if (
                journal.is_file()
                and label in json.loads(journal.read_bytes())["releases"]
            ):
                raise ValueError(
                    f"Release {label} is already being retired and cannot be pinned."
                )
            release = store / "releases" / label
            descriptor = release / "release.json"
            if (
                release.is_symlink()
                or descriptor.is_symlink()
                or not descriptor.is_file()
            ):
                raise ValueError(f"Cannot pin unpublished or retired release: {label}")
            if pin in pins:
                return f"Already pinned: {label} for {owner} ({project})."
            pins.add(pin)
        else:
            if pin not in pins:
                return f"No matching pin: {label} for {owner} ({project})."
            pins.remove(pin)
        records = [{"release": r, "owner": o, "project": p} for r, o, p in sorted(pins)]
        write_atomic(store / "release-pins.json", {"format": 1, "pins": records})
        verb = "Pinned" if add else "Unpinned"
        return f"{verb}: {label} for {owner} ({project})."


def list_pins(config):
    store = release_root(config)
    with directory_lock(store, False):
        return "\n".join(
            [
                "release\towner\tproject",
                *("\t".join(pin) for pin in sorted(read_pins(store))),
            ]
        )


def choose_retirements(config, store, inventory, single, archive_pins):
    protected = config.get("protect_releases", [])
    if not isinstance(protected, list):
        raise TypeError("protect_releases must be a list of release names.")
    pins = {name(label) for label in protected} | {r for r, _, _ in archive_pins}
    unknown = pins - inventory.keys()
    if unknown:
        raise ValueError(f"Unknown protected releases: {', '.join(sorted(unknown))}")
    if single:
        label = name(config.get("delete_name"))
        holders = sorted(f"{o} ({p})" for r, o, p in archive_pins if r == label)
        if holders:
            raise ValueError(f"Release {label} is pinned for {', '.join(holders)}.")
        if label in pins:
            raise ValueError(f"Release {label} is protected by protect_releases.")
        if label in inventory:
            return [label]
        if (store / "retired" / label).is_file():
            return []
        raise ValueError(f"Unknown release: {label}")

    count = config.get("keep_last")
    if type(count) is not int or count < 1:
        raise ValueError("Set keep_last to a positive integer.")
    ordered = sorted(
        inventory, key=lambda label: (inventory[label][0], label), reverse=True
    )
    return [label for label in reversed(ordered[count:]) if label not in pins]


def checked_object(store, checksum):
    if not re.fullmatch(r"[0-9a-f]{64}", checksum):
        raise ValueError(f"Invalid retirement checksum: {checksum!r}")
    obj = object_path(store, checksum)
    if obj.parent.is_symlink() or obj.is_symlink():
        raise ValueError(f"Unexpected symlink in archive: {obj}")
    return obj


def write_atomic(path, data):
    temp = path.parent / ".retirement-write.tmp"
    temp.unlink(missing_ok=True)
    with os.fdopen(
        os.open(temp, os.O_CREAT | os.O_EXCL | os.O_WRONLY, 0o644), "wb"
    ) as output:
        output.write(json_bytes(data))
    temp.replace(path)


def finish_retirement(store):
    transactions = store / ".release-transactions"
    journal = transactions / "retire.json"
    if not journal.is_file():
        return
    saved = json.loads(journal.read_bytes())
    conflicts = {r for r, _, _ in read_pins(store)}.intersection(saved["releases"])
    if conflicts:
        raise ValueError(
            f"Cannot finish retirement of pinned releases: {', '.join(sorted(conflicts))}"
        )
    retired = store / "retired"
    archive_directory(retired)
    # All archive writers hold the same lock and finish this journal before
    # publishing or selecting more releases. Each step can be retried.
    for label in saved["releases"]:
        label = name(label)
        live = store / "releases" / label
        draft = transactions / (
            "retiring-" + hashlib.sha256(label.encode()).hexdigest()
        )
        if live.exists():
            live.rename(draft)
        if draft.exists():
            shutil.rmtree(draft)
        write_atomic(
            retired / label, {"name": label, "retired_at_ns": saved["retired_at_ns"]}
        )
    removed = set(saved["objects"])
    for checksum in removed:
        obj = checked_object(store, checksum)
        obj.unlink(missing_ok=True)
    if removed and (store / ".source-cache.json").is_file():
        cached = read_cache(store)
        write_atomic(
            store / ".source-cache.json",
            {p: v for p, v in cached.items() if v[1] not in removed},
        )
    journal.unlink()


def check_archive_directories(store):
    for key in ("releases", "objects", ".release-transactions", "retired"):
        if (store / key).is_symlink():
            raise ValueError(f"Unexpected symlink in archive: {store / key}")


def retention(config, *, single, apply=False):
    """Plan or apply a named deletion or rolling window using published manifests only."""
    store = release_root(config)
    with archive_lock(store, apply):
        check_archive_directories(store)
        transactions = store / ".release-transactions"
        if apply:
            recover_interrupted(store, transactions)
            finish_retirement(store)
        elif (transactions / "retire.json").exists():
            raise ValueError(
                "Interrupted release deletion. Rerun the deletion target to finish it."
            )
        inventory = release_inventory(store)
        archive_pins = read_pins(store)
        labels = choose_retirements(config, store, inventory, single, archive_pins)
        chosen = set(labels)
        kept = sorted(inventory.keys() - chosen)
        candidates = set().union(*(inventory[label][1] for label in labels))
        for label in kept:
            candidates.difference_update(inventory[label][1])
        size = sum(
            checked_object(store, checksum).stat().st_size for checksum in candidates
        )
        if apply and labels:
            archive_directory(transactions)
            write_atomic(
                transactions / "retire.json",
                {
                    "releases": labels,
                    "objects": sorted(candidates),
                    "retired_at_ns": time.time_ns(),
                },
            )
            finish_retirement(store)
        verb = "Retired" if apply else "Would retire"
        unit = "object" if len(candidates) == 1 else "objects"
        return (
            f"{verb}: {', '.join(labels) or '(none)'}. Keep: {', '.join(kept) or '(none)'}. "
            f"Exclusive archive payload: {len(candidates):,} {unit}, {size:,} logical bytes."
        )
