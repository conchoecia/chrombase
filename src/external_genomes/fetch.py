"""Download one catalog row's files and check them against the source's MD5 sums."""
import hashlib
import http.client
import os
import re
import urllib.error
import urllib.request
from pathlib import Path

from .http import USER_AGENT
from .gwh import parse_md5

ROLES = ("genome", "gff", "protein")


def _name(url, role):
    base = re.sub(r"[^A-Za-z0-9_.-]", "_", url.rstrip("/").split("/")[-1])
    return base if "." in base else f"{role}_{base}"      # figshare URLs end in a number


def download(url, path, expected_md5="", expected_bytes=None, chunk=1 << 22, timeout=120, attempts=6):
    """Stream to path.partial, check its length and (when known) MD5, then rename. Returns the MD5.

    A dropped connection can end the stream early without an error, so the
    byte count is checked against Content-Length and the size the catalog
    recorded. A short transfer is resumed with an HTTP Range request when the
    server allows it, and started again when it does not.
    """
    path = Path(path)
    partial = path.with_name(path.name + ".partial")
    total = None
    for attempt in range(attempts):
        have = partial.stat().st_size if partial.exists() else 0
        headers = {"User-Agent": USER_AGENT}
        if have:
            headers["Range"] = f"bytes={have}-"
        try:
            with urllib.request.urlopen(urllib.request.Request(url, headers=headers), timeout=timeout) as response:
                resumed = have and response.status == 206
                length = response.headers.get("Content-Length")
                if length is not None:
                    total = int(length) + (have if resumed else 0)
                with open(partial, "ab" if resumed else "wb") as out:
                    for block in iter(lambda: response.read(chunk), b""):
                        out.write(block)
        except (urllib.error.URLError, http.client.HTTPException, TimeoutError, OSError) as error:
            if isinstance(error, urllib.error.HTTPError) and error.code not in (416, 429, 500, 502, 503, 504):
                raise
            if attempt == attempts - 1:
                raise
        size = partial.stat().st_size if partial.exists() else 0
        if total is not None and size == total:
            break
    size = partial.stat().st_size if partial.exists() else 0
    for label, want in (("Content-Length", total), ("catalog size", expected_bytes)):
        if want not in (None, "") and int(want) != size:
            partial.unlink(missing_ok=True)
            raise IOError(f"{url}: received {size:,} bytes, {label} is {int(want):,}")
    actual = _md5(partial)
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
        actual = download(url, path, expected, row.get(f"{role}_bytes") or None)
        result[role] = (str(path), actual, bool(expected))
    return result


def _md5(path):
    digest = hashlib.md5()
    with open(path, "rb") as handle:
        for block in iter(lambda: handle.read(1 << 22), b""):
            digest.update(block)
    return digest.hexdigest()
