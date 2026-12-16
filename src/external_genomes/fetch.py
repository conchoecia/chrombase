"""Download a catalog row's files into a permanent store, check them, and log the transfer speed.

Downloads from these sources can be slow (GWH serves about 1 MB/s), so nothing
in the store is ever deleted:

- a verified file is made read-only and is never downloaded again;
- a short transfer stays as NAME.partial and the next run resumes it;
- a file whose MD5 does not match is kept as NAME.md5-mismatch-<md5> for inspection.

Layout: STORE/<source>/<accession>/<file name>, and STORE/downloads.tsv, one
line per transfer with its size, time and speed.
"""
import csv
import datetime
import hashlib
import http.client
import os
import re
import stat
import threading
import time
import urllib.error
import urllib.request
from pathlib import Path

from .http import USER_AGENT
from .gwh import parse_md5

ROLES = ("genome", "gff", "protein")
LOG_COLUMNS = ["started_utc", "client", "catalog_id", "role", "url", "file", "outcome", "bytes_total",
               "bytes_this_run", "resumed_from", "seconds", "mb_per_s", "attempts", "md5", "md5_checked"]


def _name(url, role):
    base = re.sub(r"[^A-Za-z0-9_.-]", "_", url.rstrip("/").split("/")[-1])
    return base if "." in base else f"{role}_{base}"      # figshare URLs end in a number


def accession_dir(store, row):
    source = re.sub(r"[^A-Za-z0-9]+", "_", row.get("source", "unknown")).strip("_").lower() or "unknown"
    return Path(store) / source / row["catalog_id"].replace(":", "_")


class TransferError(IOError):
    """A download that did not finish or did not match; .stats holds what was measured."""

    def __init__(self, message, stats):
        super().__init__(message)
        self.stats = stats


def download(url, path, expected_md5="", expected_bytes=None, chunk=1 << 22, timeout=120, attempts=6,
             pause=lambda attempt: time.sleep(min(60, 5 * 2 ** attempt))):
    """Fetch url to path, resuming a short transfer. Returns transfer statistics.

    The byte count is checked against Content-Length and the catalog size, since
    a dropped connection can end a stream early without an error. A short
    transfer is resumed with an HTTP Range request when the server allows it,
    and started again when it does not. On failure the partial file is kept.
    """
    path = Path(path)
    partial = path.with_name(path.name + ".partial")
    resumed_from = partial.stat().st_size if partial.exists() else 0
    total, received, tries = None, 0, 0
    started = time.monotonic()
    for attempt in range(attempts):
        tries += 1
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
                        received += len(block)
        except (urllib.error.URLError, http.client.HTTPException, TimeoutError, OSError) as error:
            if isinstance(error, urllib.error.HTTPError) and error.code not in (416, 429, 500, 502, 503, 504):
                raise
            if attempt == attempts - 1:
                raise
            pause(attempt)
            continue
        size = partial.stat().st_size if partial.exists() else 0
        if total is not None and size == total:
            break
    seconds = time.monotonic() - started
    size = partial.stat().st_size if partial.exists() else 0
    stats = {"bytes_total": size, "bytes_this_run": received, "resumed_from": resumed_from,
             "seconds": round(seconds, 1), "mb_per_s": round(received / 1e6 / seconds, 3) if seconds > 0 else "",
             "attempts": tries}
    for label, want in (("Content-Length", total), ("catalog size", expected_bytes)):
        if want not in (None, "") and int(want) != size:
            raise TransferError(f"{url}: have {size:,} bytes, {label} is {int(want):,}; "
                                f"kept {partial.name} to resume", stats)
    actual = _md5(partial)
    stats["md5"] = actual
    if expected_md5 and actual != expected_md5.lower():
        os.replace(partial, path.with_name(f"{path.name}.md5-mismatch-{actual}"))
        raise TransferError(f"MD5 mismatch for {url}: expected {expected_md5}, got {actual}; file kept", stats)
    os.replace(partial, path)
    os.chmod(path, stat.S_IRUSR | stat.S_IRGRP | stat.S_IROTH)       # read-only: the store is permanent
    return stats


def fetch_row(row, client, store, client_label=""):
    """Download genome, GFF and protein FASTA for one catalog row into the store.

    Returns {role: (path, md5, md5_checked)}. A file already in the store is
    kept and not downloaded again. Every transfer is logged to STORE/downloads.tsv.
    """
    out = accession_dir(store, row)
    out.mkdir(parents=True, exist_ok=True)
    sums = {}
    if row.get("checksum_url"):
        sums = parse_md5(client.get(row["checksum_url"], allow_missing=True))
    result = {}
    for role in ROLES:
        url = row.get(f"{role}_url")
        if not url:
            continue
        path = out / _name(url, role)
        expected = row.get(f"{role}_md5") or sums.get(url.rstrip("/").split("/")[-1], "")
        if path.exists():
            result[role] = (str(path), _md5(path), bool(expected))
            continue
        started = datetime.datetime.now(datetime.timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ")
        entry = {"started_utc": started, "client": client_label, "catalog_id": row["catalog_id"], "role": role,
                 "url": url, "file": str(path.relative_to(store)), "md5_checked": bool(expected)}
        try:
            stats = download(url, path, expected, row.get(f"{role}_bytes") or None)
        except TransferError as error:
            entry.update(error.stats, outcome=str(error))
            _log(store, entry)
            raise
        entry.update(stats, outcome="ok")
        _log(store, entry)
        result[role] = (str(path), stats["md5"], bool(expected))
    return result


_LOG_LOCK = threading.Lock()


def _log(store, entry):
    log = Path(store) / "downloads.tsv"
    with _LOG_LOCK, open(log, "a", newline="") as handle:
        new = handle.tell() == 0
        writer = csv.DictWriter(handle, fieldnames=LOG_COLUMNS, delimiter="\t", lineterminator="\n",
                                extrasaction="ignore")
        if new:
            writer.writeheader()
        writer.writerow(entry)


def _md5(path):
    digest = hashlib.md5()
    with open(path, "rb") as handle:
        for block in iter(lambda: handle.read(1 << 22), b""):
            digest.update(block)
    return digest.hexdigest()
