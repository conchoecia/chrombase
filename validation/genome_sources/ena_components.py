"""Check small ENA releases against the chromosome inventory and component metadata.

Only the explicit component annotations can support a mitochondrial classification.
The size threshold bounds discovery work. It cannot classify an assembly.
"""

import csv
import io
import re
from urllib.parse import parse_qs, urlencode, urlsplit
from xml.etree import ElementTree

PORTAL = "https://www.ebi.ac.uk/ena/portal/api/search"
QUERY = "tax_tree(33208) AND NOT tax_tree(9605)"
XML = "https://www.ebi.ac.uk/ena/browser/api/xml/"
VERSION = re.compile(r"GCA_[0-9]{9}\.[1-9][0-9]*")
STEM = re.compile(r"[A-Z]{1,6}[0-9]{5,12}")
FIELDS = "accession sequence_version base_count organelle assembly_accession sequence_md5 tax_id".split()
OUTPUT = (
    "assembly_version component_version component_type assembly_bp xml_bp xml_scaffolds "
    "listed_components tax_id xml_tax_id observed_component component_bp component_md5 "
    "organelle observed_taxon observed_assembly link_check inventory_check total_component_bp "
    "assembly_xml component_query check_performed outcome result"
).split()
XML_BATCH = 50
COMPONENT_BATCH = 60
MAX_ASSEMBLIES = 2_000
MAX_COMPONENTS = 3_000
XML_LIMIT = 4_000_000
TSV_LIMIT = 200_000


def xml_url(versions):
    if not 1 <= len(versions) <= XML_BATCH or not all(VERSION.fullmatch(k) for k in versions):
        raise ValueError("Invalid ENA assembly version list")
    return XML + ",".join(versions)


def metadata_url(keys):
    if not 1 <= len(keys) <= COMPONENT_BATCH or not all(STEM.fullmatch(k) for k in keys):
        raise ValueError("Invalid ENA chromosome accession list")
    query = QUERY + " AND (" + " OR ".join(f'accession="{key}"' for key in keys) + ")"
    return PORTAL + "?" + urlencode(dict(
        result="sequence", query=query, fields=",".join(FIELDS), format="tsv", limit=120,
    ))


def allowed(url):
    if len(url) > 4_000:
        return False
    if url.startswith(XML):
        keys = url[len(XML):].split(",")
        return len(keys) <= XML_BATCH and all(VERSION.fullmatch(k) for k in keys)
    if not url.startswith(PORTAL + "?result=sequence&"):
        return False
    query = parse_qs(urlsplit(url).query).get("query", [""])[0]
    keys = re.findall(r'accession="([A-Z]{1,6}[0-9]{5,12})"', query)
    return 1 <= len(keys) <= COMPONENT_BATCH and url == metadata_url(keys)


def parse_xml(raw, versions):
    """Retain just assembly IDs, statistics and declared component roles."""
    if len(raw) > XML_LIMIT or re.search(rb"<!DOCTYPE|<!ENTITY|\x00", raw, re.I):
        raise ValueError("Unexpected ENA assembly XML")
    try:
        root = ElementTree.fromstring(raw)
    except (ElementTree.ParseError, LookupError) as exc:
        raise ValueError("Invalid ENA assembly XML") from exc
    if root.tag != "ASSEMBLY_SET" or not len(root):
        raise ValueError("Missing ENA assembly set")
    reports = {}
    for node in root:
        version = node.get("accession", "")
        if node.tag != "ASSEMBLY" or version not in versions or version in reports:
            raise ValueError("Unexpected or duplicate ENA assembly version")
        stats = {}
        for entry in node.findall("ASSEMBLY_ATTRIBUTES/ASSEMBLY_ATTRIBUTE"):
            tag = entry.findtext("TAG")
            if tag in {"scaffold-count", "total-length"}:
                value = entry.findtext("VALUE", "")
                if tag in stats or not re.fullmatch(r"[0-9]+", value):
                    raise ValueError("Unexpected ENA assembly statistic")
                stats[tag] = value
        items = []
        for item in node.findall("CHROMOSOMES/CHROMOSOME"):
            accession = item.get("accession", "")
            role = item.findtext("TYPE", "").strip()
            if not re.fullmatch(r"[A-Z]{1,6}[0-9]{5,12}\.[1-9][0-9]*", accession):
                raise ValueError("Expected versioned ENA component")
            if not re.fullmatch(r"[A-Za-z0-9 _-]{0,60}", role):
                raise ValueError("Unexpected chromosome type")
            items.append((accession, role))
        if len({key for key, _ in items}) != len(items):
            raise ValueError("Repeated chromosome accession")
        reports[version] = dict(
            components=items, xml_tax_id=node.findtext("TAXON/TAXON_ID", ""),
            xml_bp=stats.get("total-length", ""), xml_scaffolds=stats.get("scaffold-count", ""),
            wgs=node.find("WGS_SET") is not None,
        )
    return reports


def parse_metadata(raw, keys):
    if not raw.endswith(b"\n") or len(raw) > TSV_LIMIT:
        raise ValueError("Truncated or oversized ENA component metadata")
    data = csv.DictReader(io.StringIO(raw.decode("utf-8-sig")), delimiter="\t", strict=True)
    if data.fieldnames != FIELDS:
        raise ValueError("Unexpected ENA component fields")
    entries = {}
    for row in data:
        key = row["accession"]
        if (
            None in row or any(v is None or any(c in v for c in "\r\n\x00") for v in row.values())
            or key not in keys or key in entries
            or not all(re.fullmatch("[1-9][0-9]*", row[k]) for k in ("tax_id", "sequence_version", "base_count"))
            or row["tax_id"] in {"9605", "9606"}
            or (row["assembly_accession"] and not re.fullmatch(r"GCA_[0-9]{9}", row["assembly_accession"]))
            or (row["sequence_md5"] and not re.fullmatch("[0-9a-f]{32}", row["sequence_md5"]))
        ):
            raise ValueError("Invalid ENA component row")
        entries[key] = row
    return entries


def assess(version, assembly, report, observations):
    parts = report.get("components", [])
    matches = []
    total = 0
    for key, role in parts or [("", "")]:
        stem = key.partition(".")[0]
        observed = observations.get(stem, {})
        found = stem + "." + observed["sequence_version"] if observed else ""
        if found == key and key:
            total += int(observed["base_count"])
        if not observed:
            check = "missing_metadata"
        elif found != key:
            check = "different_version"
        elif observed["tax_id"] != assembly["tax_id"]:
            check = "different_taxon"
        elif not observed["assembly_accession"]:
            check = "missing_assembly_pointer"
        elif observed["assembly_accession"] != version.partition(".")[0]:
            check = "different_assembly_pointer"
        else:
            check = "consistent"
        matches.append(dict(
            assembly_version=version, component_version=key, component_type=role,
            assembly_bp=assembly["base_count"], xml_bp=report.get("xml_bp", ""),
            xml_scaffolds=report.get("xml_scaffolds", ""), listed_components=len(parts),
            tax_id=assembly["tax_id"], xml_tax_id=report.get("xml_tax_id", ""),
            observed_component=found, component_bp=observed.get("base_count", ""),
            component_md5=observed.get("sequence_md5", ""), organelle=observed.get("organelle", ""),
            observed_taxon=observed.get("tax_id", ""), observed_assembly=observed.get("assembly_accession", ""),
            link_check=check, assembly_xml=XML + version, component_query=metadata_url([stem]) if stem else "",
        ))
    complete = (
        bool(parts) and report["xml_tax_id"] == assembly["tax_id"]
        and report["xml_bp"] == assembly["base_count"] == str(total)
        and report["xml_scaffolds"] == str(len(parts)) and not report["wgs"] and not assembly["wgs_set"]
        and all(r["observed_component"] == r["component_version"] for r in matches)
    )
    mitochondrial = complete and all(
        r["component_type"].lower() == "mitochondrion" and r["organelle"].lower() == "mitochondrion"
        for r in matches
    )
    label = re.search(r"mitochondri|mitogenome", assembly["assembly_name"], re.I)
    if mitochondrial:
        outcome = "mitochondrial_only"
        result = "Every scaffold has mitochondrial annotations in both indexes. Exclude from nuclear genome counts."
    elif not complete:
        outcome = "incomplete_inventory"
        result = "The version, taxon, counts or lengths do not establish full component coverage."
    elif label:
        outcome = "mitochondrial_label_only"
        result = "The assembly name suggests mitochondrial data. Inspect the publication and product scope."
    else:
        outcome = "check_small_assembly"
        result = "The inventory is accounted for. Check the biological scope before counting a nuclear genome."
    for r in matches:
        r.update(
            check_performed="Compared the versioned ENA assembly XML with the taxon, total span, scaffold count and versioned component metadata. Checked the parent pointer and organelle annotations.",
            inventory_check="complete" if complete else "review",
            total_component_bp=total, outcome=outcome,
            result=result + (" Inspect the component link discrepancy." if r["link_check"] != "consistent" else ""),
        )
    return matches


def collect(client, assemblies):
    targets = sorted(
        k for k, r in assemblies.items()
        if 0 < int(r["base_count"] or 0) <= 1_000_000 and r["genome_representation"] == "full"
        and r["assembly_level"] in {"complete genome", "chromosome"}
    )
    if len(targets) > MAX_ASSEMBLIES:
        raise ValueError("Unusually many small ENA assembly checks")
    reports = {}
    for i in range(0, len(targets), XML_BATCH):
        batch = targets[i:i + XML_BATCH]
        raw = client.read(xml_url(batch), limit=XML_LIMIT)
        reports.update(parse_xml(raw, batch))
    keys = sorted({key.split(".")[0] for r in reports.values() for key, _ in r["components"]})
    if len(keys) > MAX_COMPONENTS:
        raise ValueError("Unusually many component metadata lookups")
    observations = {}
    for i in range(0, len(keys), COMPONENT_BATCH):
        batch = keys[i:i + COMPONENT_BATCH]
        raw = client.read(metadata_url(batch), limit=TSV_LIMIT)
        try:
            observations.update(parse_metadata(raw, batch))
        except csv.Error as exc:
            raise ValueError("Invalid ENA component table") from exc
    return {k: assess(k, assemblies[k], reports.get(k, {}), observations) for k in targets}
