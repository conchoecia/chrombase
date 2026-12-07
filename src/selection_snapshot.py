"""Bind a build to a specific selection, policy checkout and input content."""

import hashlib
import json
import os
import subprocess
from pathlib import Path


def digest(path):
    sha = hashlib.sha256()
    with open(path, "rb") as stream:
        for block in iter(lambda: stream.read(1024 * 1024), b""):
            sha.update(block)
    return sha.hexdigest()


def revision(directory):
    return subprocess.check_output(
        ["git", "-C", str(directory), "rev-parse", "HEAD"], text=True
    ).strip()


def entry(path, directory):
    return {"path": os.path.relpath(path, directory), "sha256": digest(path)}


def read_snapshot(path):
    path = Path(path)
    contents = path.read_bytes()
    data = json.loads(contents)
    if data["version"] != 1:
        raise ValueError("Unsupported Chrombase selection snapshot")
    files = {}
    for name in ("annotated_chr", "unannotated_chr"):
        record = data["selection"][name]
        source = path.parent / record["path"]
        if digest(source) != record["sha256"]:
            raise ValueError(f"Selection file has changed: {source}")
        files[name] = str(source)
    if "refresh_review" in data:
        decisions = data["refresh_review"]["decisions"]
        if digest(path.parent / decisions["path"]) != decisions["sha256"]:
            raise ValueError("Confirmed refresh decisions changed. Confirm the plan again.")
    data["snapshot_file"] = str(path.resolve())
    data["snapshot_sha256"] = hashlib.sha256(contents).hexdigest()
    return files, data
