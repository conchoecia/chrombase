"""Download one catalog row's files and check them against the source's MD5 sums."""
import hashlib
import os
import re
import urllib.request
from pathlib import Path

from .http import USER_AGENT
from .gwh import parse_md5

ROLES = ("genome", "gff", "protein")


def _name(url, role):
    base = re.sub(r"[^A-Za-z0-9_.-]", "_", url.rstrip("/").split("/")[-1])
    return base if "." in base else f"{role}_{base}"      # figshare URLs end in a number


def download(url, path, expected_md5="", chunk=1 << 22, timeout=120):
    """Stream to path.partial, check the MD5 when one is known, then rename. Returns the MD5."""
    path = Path(path)
    partial = path.with_name(path.name + ".partial")
    digest = hashlib.md5()
    request = urllib.request.Request(url, headers={"User-Agent": USER_AGENT})
    with urllib.request.urlopen(request, timeout=timeout) as response, open(partial, "wb") as out:
        for block in iter(lambda: response.read(chunk), b""):
            digest.update(block)
            out.write(block)
    actual = digest.hexdigest()
    if expected_md5 and actual != expected_md5.lower():
        partial.unlink()
        raise ValueError(f"MD5 mismatch for {url}: expected {expected_md5}, got {actual}")
    os.replace(partial, path)
    return actual


def fetch_row(row, client, out_dir):
    """Download genome, GFF and protein FASTA for one catalog row. Returns {role: (path, md5, checked)}."""
    out = Path(out_dir)
    out.mkdir(parents=True, exist_ok=True)
    sums = {}
    if row.get("checksum_url"):
        sums = parse_md5(client.get(row["checksum_url"], allow_missing=True))
    result = {}
    for role in ROLES:
        url = row.get(f"{role}_url")
        if not url:
            continue
        name = _name(url, role)
        expected = row.get(f"{role}_md5") or sums.get(url.rstrip("/").split("/")[-1], "")
        path = out / name
        if path.exists() and expected and _md5(path) == expected:
            result[role] = (str(path), expected, True)
            continue
        actual = download(url, path, expected)
        result[role] = (str(path), actual, bool(expected))
    return result


def _md5(path):
    digest = hashlib.md5()
    with open(path, "rb") as handle:
        for block in iter(lambda: handle.read(1 << 22), b""):
            digest.update(block)
    return digest.hexdigest()
