"""Revisit known public dataset manifests. Never resolve a DOI or follow a supplied file URL."""

from urllib.error import HTTPError
import re
from urllib.parse import quote

from external_genomes import figshare

DATAVERSE = {
    "borealis": ("borealisdata.ca", r"10\.5683/[a-z0-9./_-]+"),
    "cuhk": ("researchdata.cuhk.edu.hk", r"10\.48668/[a-z0-9]+"),
    "edmond": ("edmond.mpg.de", r"10\.17617/3\.[a-z0-9]+"),
    "harvard": ("dataverse.harvard.edu", r"10\.7910/dvn/[a-z0-9]+"),
}
INVENIO = {
    "zenodo": ("zenodo.org", r"10\.5281/zenodo\.(\d+)"),
    "caltech": ("data.caltech.edu", r"10\.22002/([a-z0-9]+-[a-z0-9]+)"),
}
DRYAD = "https://datadryad.org/api/v2/"
SITES = [*INVENIO, "dryad", *DATAVERSE]
FIELDS = (
    "site_id source_doi landing_url last_seen detail release access file_count genome_files archive_files"
).split()
FILES = FIELDS[:7] + ["tracked_dois", "role", "file_name", "size_bytes", "reported_checksum"]


def endpoint(site, doi):
    if site in INVENIO:
        host, pattern = INVENIO[site]
        match = re.fullmatch(pattern, doi)
        if match:
            return f"https://{host}/api/records/{match[1]}"
    elif site in DATAVERSE:
        host, pattern = DATAVERSE[site]
        if re.fullmatch(pattern, doi) and ".." not in doi:
            return f"https://{host}/api/datasets/:persistentId/?persistentId=doi:" + doi.upper()
    elif site == "dryad" and re.fullmatch(r"10\.5061/dryad\.[a-z0-9.]+", doi):
        return DRYAD + "datasets/" + quote("doi:" + doi, safe="")
    return ""


def allowed(url):
    if url.startswith(DRYAD):
        return bool(
            re.fullmatch(
                r"(?:datasets/doi%3A10\.5061%2Fdryad\.[a-z0-9.]+|versions/\d+/files(?:\?page=\d+)?)",
                url[len(DRYAD) :],
            )
        )
    for host, pattern in DATAVERSE.values():
        prefix = f"https://{host}/api/datasets/:persistentId/?persistentId=doi:"
        if url.startswith(prefix):
            return bool(re.fullmatch(pattern, url[len(prefix) :].lower())) and ".." not in url
    for site, (host, _) in INVENIO.items():
        if url.startswith(f"https://{host}/api/records/"):
            suffix = r"\d+" if site == "zenodo" else r"[a-z0-9]+-[a-z0-9]+"
            return bool(re.fullmatch(suffix, url.partition("/api/records/")[2]))
    return False


def file_info(name, size, checksum="", access=""):
    if not name or int(size) < 0:
        raise ValueError("Bad file metadata")
    return dict(name=name, size=int(size), checksum=checksum or "", access=access)


def manifest(client, site, doi):
    url = endpoint(site, doi)
    release = url.rsplit("/", 1)[-1]
    try:
        data = client.get_json(url)
    except HTTPError as exc:
        # A Zenodo concept DOI can name the latest version. Only accept a numeric ID on the
        # same public metadata endpoint, rebuild the URL and verify both IDs on the response.
        match = re.fullmatch(
            r"(?:https://zenodo\.org)?/api/records/(\d+)", exc.headers.get("Location", "")
        )
        if site != "zenodo" or exc.code not in {301, 302, 303, 307, 308} or not match:
            raise
        release = match[1]
        data = client.get_json(endpoint(site, "10.5281/zenodo." + release))
        if str(data.get("conceptrecid")) != url.rsplit("/", 1)[-1]:
            raise ValueError("Unexpected Zenodo concept ID")
    if site == "dryad":
        if data["identifier"].lower() != "doi:" + doi:
            raise ValueError("Unexpected Dryad identifier")
        href = data["_links"]["stash:version"]["href"]
        match = re.fullmatch(r"/api/v2/versions/(\d+)", href)
        if not match:
            raise ValueError("Unknown Dryad version format")
        version = match[1]
        files, seen = [], set()
        for n in range(1, 101):
            url = DRYAD + "versions/" + version + "/files"
            page = client.get_json(url if n == 1 else url + f"?page={n}")
            entries = page["_embedded"]["stash:files"]
            if n == 1:
                count = int(page["total"])
            if count != int(page["total"]) or int(page["count"]) != len(entries):
                break
            for f in entries:
                if f["path"] in seen:
                    raise ValueError("Repeated Dryad file")
                seen.add(f["path"])
                files.append(file_info(f["path"], f["size"], f.get("digest")))
            if len(files) == count:
                return version, data.get("versionStatus", ""), files
            if not entries or len(files) > count:
                break
        raise ValueError("Incomplete Dryad file list")
    if site in DATAVERSE:
        record = data["data"]
        if data["status"] != "OK" or record["persistentUrl"].lower() != "https://doi.org/" + doi:
            raise ValueError("Unexpected Dataverse record")
        latest = record["latestVersion"]
        files = []
        for item in latest["files"]:
            f = item["dataFile"]
            files.append(
                file_info(
                    f["filename"],
                    f["filesize"],
                    (f.get("checksum") or {}).get("value"),
                    "restricted" if item["restricted"] else "listed",
                )
            )
        return (
            str(latest["versionNumber"]) + "." + str(latest["versionMinorNumber"]),
            latest["versionState"],
            files,
        )
    if str(data["id"]) != release:
        raise ValueError("Unexpected record identifier")
    files = data["files"]
    if isinstance(files, dict):
        access = data["access"]["files"]
        entries = list(files["entries"].values())
        if len(entries) != files["count"]:
            raise ValueError("Incomplete file list")
    else:
        access = data["metadata"]["access_right"]
        entries = files
    return str(data["id"]), access, [file_info(f["key"], f["size"], f.get("checksum")) for f in entries]


def records(client, site, leads, previous, budget, today, digest):
    """Rotate through tracked deposits, giving new and modified records first priority."""
    updated = {
        r["source_doi"].lower(): r.get("updated", "") for r in leads.values() if r.get("source_doi")
    }
    result, order = {}, []
    for doi in sorted(set(previous) | set(updated)):
        url = endpoint(site, doi)
        if not url:
            continue
        prior = previous.get(doi, {})
        # A broken DOI must not permanently occupy the first slot of a limited scan.
        attempted = prior.get("last_attempt", prior.get("last_seen", ""))
        changed = updated.get(doi, "") > prior.get("attempted_update", prior.get("updated", ""))
        result[doi] = {
            "revision": "",
            **prior,
            "landing_url": "https://doi.org/" + doi,
            "detail": "pending",
        }
        order.append((not changed and bool(attempted), attempted, doi))
    for _, _, doi in sorted(order)[:budget]:
        result[doi].update(last_attempt=str(today), attempted_update=updated.get(doi, ""))
        try:
            release, access, files = manifest(client, site, doi)
        except (KeyError, TypeError, ValueError) as error:
            result[doi]["issue"] = "manifest " + type(error).__name__
            continue
        except HTTPError as error:
            if error.code not in (301, 302, 303, 307, 308, 404, 410):
                raise
            result[doi]["issue"] = f"HTTP {error.code}"
            continue
        genomes, archives, _, _ = figshare.classify_files(files)
        saved = [
            dict(
                file_name=f["name"],
                size_bytes=f["size"],
                reported_checksum=f["checksum"],
                role=role,
                access=f["access"] or access,
            )
            for role, selection in (("sequence lead", genomes), ("archive lead", archives))
            for f in selection
        ]
        result[doi].pop("issue", None)
        result[doi].update(
            revision=digest([release, access, sorted(files, key=lambda r: r["name"])]),
            release=release,
            access=access,
            last_seen=str(today),
            updated=updated.get(doi, ""),
            file_count=len(files),
            genome_files=len(genomes),
            archive_files=len(archives),
            files=saved,
            detail="checked",
        )
    return result


def tables(indexes):
    """Keep each DOI's check history. Collapse only verified aliases of an identical release."""
    deposits, files, groups = [], [], {}
    for site in SITES:
        for doi, item in sorted(indexes.get(site, {}).items()):
            row = dict(item, site_id=site, source_doi=doi)
            deposits.append(row)
            if not item.get("files"):
                continue
            # A version number alone is not globally unique (e.g. Dataverse version 1.0).
            release_doi = doi
            if site == "zenodo" and item.get("release") and item.get("revision"):
                release_doi = "10.5281/zenodo." + item["release"]
            groups.setdefault((site, release_doi, item["revision"]), []).append(row)
    for (_, doi, _), rows in groups.items():
        latest = max(rows, key=lambda r: (r["detail"] == "checked", r["last_seen"]))
        public = dict(
            latest,
            source_doi=doi,
            landing_url="https://doi.org/" + doi,
            tracked_dois=";".join(r["source_doi"] for r in rows),
        )
        files.extend({**public, **f} for f in latest["files"])
    return deposits, files


def compare(row, item):
    """A changed or restricted file needs a human check even if the species is new to NCBI."""
    if not item or item.get("detail") != "checked" or not row.get("genome_file"):
        return ""
    name = row["genome_file"]
    found = [f for f in item["files"] if f["file_name"] == name or f["file_name"].endswith("/" + name)]
    if len(found) != 1:
        return "verify_file_list"
    (entry,) = found
    if entry["access"].lower() in ("restricted", "closed", "embargoed", "embargo", "private"):
        return "verify_access"
    if row.get("genome_bytes") and row["genome_bytes"] != str(entry["size_bytes"]):
        return "verify_file_size"
    supplied = entry["reported_checksum"].rsplit(":", 1)[-1].lower()
    for field in ("genome_md5", "genome_sha256"):
        expected = row.get(field, "").lower()
        if expected and len(expected) == len(supplied) and expected != supplied:
            return "verify_checksum"
    return ""
