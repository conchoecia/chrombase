"""Render and search the reviewed site log, or triage saved public metadata offline."""

import argparse
from collections import Counter, defaultdict
import csv
from datetime import date
from html import unescape
import json
from pathlib import Path
import re
import sys
from urllib.parse import parse_qsl, urlsplit


ROOT = Path(__file__).resolve().parent
GROUPS = (
    "Sequence archives", "General repositories", "Institutional repositories",
    "Project collections", "Marine invertebrates", "Insects and other invertebrates",
    "Vertebrate resources", "Browsers and mirrors", "Discovery services", "Other eukaryotes",
)
ROUTES = {
    "host": "Files or deposits at the provider",
    "gateway": "Project or portal directing readers to a release",
    "mirror": "Repackaged, synchronized or browser copy",
    "discovery": "Registry, paper, project index or metadata service",
    "unclear": "Current route to sequence data unconfirmed",
}
EVIDENCE = {
    "files": "A genomic file, labeled download control or archive is listed. Contents and access are untested.",
    "record": "A named assembly, accession, release or deposit is described.",
    "index": "A catalog or directory offers a route to search.",
    "guide": "Documentation, a publication or indexed description supplies the route.",
    "related": "The example yielded related material such as gene models, reports or vouchers.",
    "retired": "A historical route has closed, moved or returned a missing page.",
    "unresolved": "The check did not establish a usable route. Revisit the stated gap.",
}
SITES = ("source entry_url site_id group scope route evidence reviewed_on finding find "
         "retrieve terms policy_url evidence_url").split()
SEARCHES = "source entry_url reviewed_on method query site_ids outcome next_step".split()
PRIVATE_QUERY = re.compile(
    r"token|signature|credential|secret|password|session|auth|email|api[-_]?key|(^|[-_])(key|sig)($|[-_])", re.I
)


def domain(url):
    """Return a plain DNS host for review. Discard paths, ports and private links."""
    if not isinstance(url, str) or re.search(r"[\s\\<>@\x00-\x1f]|;jsessionid", url, re.I):
        return ""
    try:
        parts = urlsplit(url)
        host = (parts.hostname or "").lower().removeprefix("www.")
        if parts.scheme not in {"http", "https"} or parts.port not in (None, 80, 443):
            return ""
        if parts.fragment and PRIVATE_QUERY.search(parts.fragment):
            return ""
        if not re.fullmatch(r"(?:[a-z0-9](?:[a-z0-9-]{0,61}[a-z0-9])?\.)+[a-z]{2,63}", host):
            return ""
        if host.endswith((".local", ".internal", ".localhost", ".lan", ".home", ".invalid")):
            return ""
        if any(PRIVATE_QUERY.search(key) for key, _ in parse_qsl(parts.query, keep_blank_values=True)):
            return ""
        return host
    except ValueError:
        return ""


def read_table(path, fields):
    with path.open(encoding="utf-8", newline="") as handle:
        table = csv.DictReader(handle, delimiter="\t")
        if table.fieldnames != fields:
            raise ValueError(f"Unexpected columns in {path.name}")
        for number, row in enumerate(table, 2):
            error = f"{path.name} line {number}"
            if None in row:
                raise ValueError(f"Extra column in {error}")
            for key, value in row.items():
                if not value and key == "policy_url" and value is not None:
                    continue
                if (not value or value != value.strip() or value.startswith(("@", "=", "-", "+"))
                        or re.search(r"[\t\n\r<>@]", value)):
                    raise ValueError(f"Check {key} in {error}")
                if key.endswith("_url") and not domain(value):
                    raise ValueError(f"Check the public URL in {error}")
            date.fromisoformat(row["reviewed_on"])
            yield row


def tables(directory=ROOT):
    sites = {}
    for row in read_table(directory / "sources.tsv", SITES):
        key = row["site_id"]
        if (key in sites or not re.fullmatch("[a-z][a-z0-9-]*", key)
                or row["group"] not in GROUPS or row["route"] not in ROUTES
                or row["evidence"] not in EVIDENCE):
            raise ValueError(f"Check site ID and categories for {key}")
        sites[key] = row
    for field in ("entry_url", "source"):
        if len(sites) != len({s[field].casefold() for s in sites.values()}):
            raise ValueError(f"Repeated {field}")
    searches = list(read_table(directory / "searches.tsv", SEARCHES))
    if not sites or not searches:
        raise ValueError("Empty survey table")
    for row in searches:
        keys = row["site_ids"].split()
        if (not keys or set(keys) - sites.keys() or row["source"] != sites[keys[0]]["source"]
                or row["method"] not in {"web search", "metadata", "object listing"}):
            raise ValueError(f"Check search references for {row['source']}")
    return sites, searches


def render(sites, searches):
    grouped = defaultdict(list)
    evidence = Counter()
    for row in sites.values():
        grouped[row["group"]].append(row)
        evidence[row["evidence"]] += 1
    lines = [
        "# Genome assembly site log", "",
        f"{len(sites)} reviewed entries. The latest review was {max(r['reviewed_on'] for r in sites.values())}.",
        "A project, its data host and a mirror can all appear here. Counts describe routes and evidence.",
        "No genome sequence downloads were tested. A public listing does not establish permission to reuse data.", "",
        "[Search guide](SEARCH.md) · [Site table](sources.tsv) · "
        f"[{len(searches)} repeatable checks](searches.tsv) · [Assembly inventories](README.md)", "",
        "For direct, labeled links see the [Echinobase folders](README.md#echinobase-assembly-directories) "
        "and [SIMRbase projects](README.md#simrbase-project-pages-and-filenames).", "",
        "## Browse by topic", "",
    ]
    for group in GROUPS:
        if grouped[group]:
            anchor = group.lower().replace(" ", "-")
            lines.append(f"- [{group}](#{anchor}) ({len(grouped[group])})")
    lines.extend(["", "## How to read an entry", "",
                  "The first line gives the subject, the site's role and the strongest evidence in this check.",
                  "The two steps explain how to find a record and how to follow it to a release.", "",
                  "| Role | What to expect |", "|---|---|"])
    lines.extend(f"| {key} | {desc} |" for key, desc in ROUTES.items())
    lines.extend(["", "| Evidence | Entries | What was established |", "|---|---:|---|"])
    lines.extend(f"| {key} | {evidence[key]} | {desc} |" for key, desc in EVIDENCE.items())
    for group in GROUPS:
        if not grouped[group]:
            continue
        lines.extend(["", "## " + group])
        for row in sorted(grouped[group], key=lambda r: r["source"].casefold()):
            name = row["source"]
            evidence_link = f"[{row['evidence']} evidence for {name}]({row['evidence_url']})"
            terms = row["terms"]
            if row["policy_url"] and row["policy_url"] not in (row["entry_url"], row["evidence_url"]):
                terms += f" [Supporting information for {name}]({row['policy_url']})"
            lines.extend([
                "", f'<a name="site-{row["site_id"]}"></a>', "",
                f"### [{name}]({row['entry_url']})", "",
                f"{row['scope']} · {row['route']} · {evidence_link} · {row['reviewed_on']}", "",
                row["finding"], "", f"1. {row['find']}", f"2. {row['retrieve']}", "", terms,
            ])
    return "\n".join(lines) + "\n"


def metadata_links(payload):
    """Yield URLs in specific public metadata fields. Never follow them."""
    if not isinstance(payload, dict):
        raise ValueError("Expected a JSON metadata response")
    if isinstance(payload.get("data"), list):  # DataCite
        for item in payload["data"]:
            attributes = item["attributes"]
            yield attributes.get("url")
            for related in attributes.get("relatedIdentifiers") or []:
                if related.get("relatedIdentifierType") == "URL":
                    yield related.get("relatedIdentifier")
    elif isinstance(payload.get("results"), list):  # OpenAlex
        for item in payload["results"]:
            for location in item["locations"]:
                yield location.get("landing_page_url")
    elif "items" in payload.get("message", {}):  # Crossref
        for item in payload["message"]["items"]:
            yield item.get("URL")
            yield item.get("resource", {}).get("primary", {}).get("URL")
    elif "result" in payload.get("resultList", {}):  # Europe PMC
        for paper in payload["resultList"]["result"]:
            abstract = unescape(paper.get("abstractText") or "")
            for url in re.findall(r"https?://[^\s<>\"']+", abstract):
                yield url.rstrip(".,;:)]")
    else:
        raise ValueError("Expected DataCite, OpenAlex, Crossref or Europe PMC search JSON")


def unlisted(sites, payloads):
    """Count host mentions, retaining distinct institutional subdomains."""
    known = {domain(row[k]) for row in sites.values() for k in ("entry_url", "evidence_url", "policy_url")}
    known.update(("", "doi.org", "dx.doi.org"))
    counts = Counter()
    for payload in payloads:
        for url in metadata_links(payload):
            host = domain(url)
            if host not in known:
                counts[host] += 1
    return sorted(counts.items(), key=lambda item: (-item[1], item[0]))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    commands = parser.add_subparsers(dest="command", required=True)
    build = commands.add_parser("render", help="Validate tables and generate SITES.md")
    build.add_argument("--check", action="store_true", help="Check without writing")
    search = commands.add_parser("find", help="Find a site by ID, name, taxon, role or evidence")
    search.add_argument("terms", nargs="+")
    triage = commands.add_parser("discover", help="Print unreviewed hostnames from local search JSON")
    triage.add_argument("files", type=Path, nargs="+")
    args = parser.parse_args()
    sites, searches = tables()
    if args.command == "render":
        path = ROOT / "SITES.md"
        text = render(sites, searches)
        if args.check:
            if not path.exists() or path.read_bytes() != text.encode("utf-8"):
                parser.error("Regenerate SITES.md with render")
        else:
            path.write_text(text, encoding="utf-8")
        print(f"{len(sites)} entries and {len(searches)} example checks")
    elif args.command == "find":
        terms = [term.casefold() for term in args.terms]
        matches = 0
        phrase = " ".join(terms)
        ordered = sorted(sites.values(), key=lambda r: (
            phrase not in {r["site_id"], r["source"].casefold()}, r["source"].casefold()))
        for row in ordered:
            searchable = " ".join(row.values()).casefold()
            if not all(term in searchable for term in terms):
                continue
            matches += 1
            print(f"{row['source']} ({row['route']}, {row['evidence']}, {row['reviewed_on']})")
            print(row["entry_url"])
            print(row["finding"])
            print("1.", row["find"])
            print("2.", row["retrieve"])
            print(row["terms"])
            for url in dict.fromkeys((row["evidence_url"], row["policy_url"])):
                if url and url != row["entry_url"]:
                    print(url)
            print()
        if not matches:
            print("No matching entry. Try a different name or a broader taxon.", file=sys.stderr)
    else:
        print("Local review only. Unknown hosts can be unrelated. No URLs have been opened.", file=sys.stderr)
        payloads = (json.loads(p.read_text(encoding="utf-8")) for p in args.files)
        print("unreviewed_host\turl_mentions")
        for host, count in unlisted(sites, payloads):
            print(f"{host}\t{count}")


if __name__ == "__main__":
    main()
