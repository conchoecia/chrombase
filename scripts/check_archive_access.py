"""Check a pinned release under the current POSIX account without changing the archive."""

import argparse
import json
import os
import stat
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))
from database_releases import directory_lock, name, read_pins


def check(store, release, writer_uid, role):
    uid = os.geteuid()
    if uid == 0 or writer_uid <= 0 or (uid == writer_uid) != (role == "writer"):
        raise PermissionError(
            f"Effective UID {uid} does not match the requested {role} check."
        )
    release = name(release)
    if store.absolute() != store.resolve(strict=True):
        raise ValueError("Supply the canonical archive path without symlinks or '..'.")
    store = store.resolve()
    for parent in store.parents:
        info = parent.stat()
        if info.st_uid not in {0, writer_uid} or (
            info.st_mode & 0o022 and not info.st_mode & stat.S_ISVTX
        ):
            raise PermissionError(
                f"Untrusted owner or write access on archive ancestor: {parent}"
            )

    def inspect(path):
        info = path.lstat()
        is_dir = stat.S_ISDIR(info.st_mode)
        if not (is_dir or stat.S_ISREG(info.st_mode)):
            raise ValueError(f"Unexpected file type: {path}")
        if info.st_uid != writer_uid or info.st_mode & 0o022:
            raise PermissionError(
                f"Unexpected owner or group/other write permission: {path}"
            )
        writable = os.access(path, os.W_OK, effective_ids=True)
        if role == "reader" and writable:
            raise PermissionError(f"Reader can write: {path}")
        if role == "writer" and is_dir and not writable:
            raise PermissionError(f"Writer cannot write directory: {path}")

    def raise_walk_error(error):
        raise error

    with directory_lock(store, False):
        inspect(store)
        for root, dirs, files in os.walk(store, onerror=raise_walk_error):
            for child in dirs + files:
                inspect(Path(root, child))
        if not any(pin[0] == release for pin in read_pins(store)):
            raise ValueError(f"Expected a pinned release: {release}")
        dest = store / "releases" / release
        record = json.loads((dest / "release.json").read_bytes())
        if record["format"] != 1 or record["name"] != release:
            raise ValueError(f"Invalid descriptor for {release}")
        for rel in record["files"]:
            path = (dest / rel).resolve(strict=True)
            if dest not in path.parents:
                raise ValueError(f"File outside release: {rel}")
            with path.open("rb") as handle:
                handle.read(1)
        return len(record["files"])


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--store", required=True, type=Path)
    parser.add_argument("--release", required=True)
    parser.add_argument("--writer-uid", required=True, type=int)
    parser.add_argument("--role", required=True, choices=["reader", "writer"])
    args = parser.parse_args()
    try:
        count = check(args.store, args.release, args.writer_uid, args.role)
    except (OSError, ValueError, KeyError, TypeError) as exc:
        parser.exit(1, f"Archive access check failed: {exc}\n")
    print(
        f"Passed for {args.role} UID {os.geteuid()}. Opened {count} files in pinned release {args.release}."
    )
