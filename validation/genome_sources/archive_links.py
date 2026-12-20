"""Print public report URLs or join saved NCBI JSON to the survey. No network access."""

import argparse
import csv
import json
from pathlib import Path
import re
import sys

ROOT = Path(__file__).resolve().parent
ACCESSION = re.compile(r"\bGC[AF]_[0-9]{9}\.[0-9]+\b")
BATCH_SIZE = 75
BASE = "https://api.ncbi.nlm.nih.gov/datasets/v2/genome/accession/"
OPTIONS = "/dataset_report?filters.assembly_version=all_assemblies&page_size=1000"

# Leads from public species reports. Never add these to insdc_mentions by inference.
# Recheck ambiguous local aliases in the portal before treating releases as identical.
LEADS = {
    "Echinobase:Acanthaster_planci_Aplan1.0": "GCF_001949145.1",
    "Echinobase:Amphiura_filiformis_Afil1.0": "GCF_039555335.1",
    "Echinobase:Anneissia_japonica_Ajap1.0": "GCF_011630105.1",
    "Echinobase:Asterias_rubens_Arub1.3": "GCF_902459465.1",
    "Echinobase:Lytechinus_pictus_Lpic2.1": "GCF_015342785.2",
    "Echinobase:Lytechinus_pictus_Lpic3.0": "GCF_037042905.1",
    "Echinobase:Lytechinus_variegatus_Lvar3.0": "GCF_018143015.1",
    "Echinobase:Patiria_miniata_Pmin3.0": "GCF_015706575.1",
    "Echinobase:Ptychodera_flava_Pfla2.0": "GCF_041260155.1",
    "Echinobase:Strongylocentrotus_purpuratus_Spur3.1": "GCF_000002235.3",
    "Echinobase:Strongylocentrotus_purpuratus_Spur4.2": "GCA_000002235.3",
    "Echinobase:Strongylocentrotus_purpuratus_Spur5.0": "GCF_000002235.5",
    "SIMRbase:Entosphenus_tridentatus_ETRf_v1": "GCA_014621495.2",
    "SIMRbase:Entosphenus_tridentatus_ETRm_v1": "GCA_014656915.2",
    "SIMRbase:Nematostella_vectensis_Nvec200": "GCA_033964005.1",
    "SIMRbase:Scolanthus_callimorphus_Scal100": "GCA_033964015.1",
}


def requests_for(rows):
    for row in rows:
        mentioned = set(ACCESSION.findall(row["insdc_mentions"]))
        if mentioned:
            for accession in sorted(mentioned):
                yield row, accession, "cited"
        elif row["catalog_id"] in LEADS:
            yield row, LEADS[row["catalog_id"]], "candidate"


def batches(requests):
    ids = sorted({accession for _, accession, _ in requests})
    for offset in range(0, len(ids), BATCH_SIZE):
        yield ids[offset:offset + BATCH_SIZE]


def urls(requests):
    for batch in batches(requests):
        yield BASE + ",".join(batch) + OPTIONS


def compare(source, archive):
    """Literal comparisons only. A strain and its species can have different IDs."""
    if not source or not archive:
        return ""
    return "same" if source == archive else "different"


def records(requests, pages):
    requests = list(requests)
    # Each accession is queried once. Match pages by their IDs so input order
    # is immaterial. A missing batch must not look like 75 missing records.
    pending = [set(batch) for batch in batches(requests)]
    archive = {}
    for page in pages:
        if "error" in page or "reports" not in page or page.get("next_page_token"):
            raise ValueError("Expected a complete NCBI dataset_report response")
        ids = {record["accession"] for record in page["reports"]}
        if not ids or len(ids) != len(page["reports"]) or len(ids) != int(page["total_count"]):
            raise ValueError("Empty, repeated or incomplete NCBI report")
        batch = next((b for b in pending if ids <= b), None)
        if batch is None:
            raise ValueError("Unexpected or repeated batch of accessions")
        pending.remove(batch)
        for report in page["reports"]:
            if not report.get("assembly_info", {}).get("assembly_status"):
                raise ValueError("Missing assembly status")
            archive[report["accession"]] = report
    if pending:
        raise ValueError("Missing NCBI report batch")
    for row, acc, basis in requests:
        match = archive.get(acc, {})
        info = match.get("assembly_info", {})
        organism = match.get("organism", {}).get("organism_name", "")
        taxid = str(match.get("organism", {}).get("tax_id", ""))
        length = str(match.get("assembly_stats", {}).get("total_sequence_length", ""))
        if (basis == "candidate" and organism == row["organism_name"]
                and info.get("assembly_name") == row["assembly_name"]):
            basis = "same label"
        yield {
            "source": row["source"], "catalog_id": row["catalog_id"], "basis": basis,
            "accession": acc, "organism_name": row["organism_name"],
            "archive_organism": organism, "name_check": compare(row["organism_name"], organism),
            "source_taxid": row["source_taxid"], "archive_taxid": taxid,
            "taxid_check": compare(row["source_taxid"], taxid),
            "archive_assembly": info.get("assembly_name", ""),
            "archive_level": info.get("assembly_level", ""),
            "archive_bp": length, "length_check": compare(row["total_length"], length),
            "archive_chromosomes": match.get("assembly_stats", {}).get("total_number_of_chromosomes", ""),
            "archive_status": info.get("assembly_status", "not returned"),
            "paired_accession": match.get("paired_accession", ""),
            "bioproject": info.get("bioproject_accession", ""),
            "biosample": info.get("biosample", {}).get("accession", ""),
            "release_date": info.get("release_date", ""),
            "entry_url": BASE + acc + OPTIONS,
        }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--urls", action="store_true", help=f"Print query URLs in batches of {BATCH_SIZE}")
    parser.add_argument("reports", type=Path, nargs="*", help="Local public dataset_report JSON pages")
    args = parser.parse_args()
    requests = []
    for name in ("portal_records.tsv", "assembly_files.tsv"):
        with (ROOT / name).open(encoding="utf-8", newline="") as handle:
            requests.extend(requests_for(csv.DictReader(handle, delimiter="\t")))
    if args.urls:
        print(*urls(requests), sep="\n")
        return
    if not args.reports:
        parser.error("Pass --urls or the downloaded report pages")
    pages = (json.loads(path.read_text(encoding="utf-8")) for path in args.reports)
    rows = list(records(requests, pages))
    missing = sum(row["archive_status"] == "not returned" for row in rows)
    print(f"{len(rows)} links, {missing} without a returned report", file=sys.stderr)
    writer = csv.DictWriter(sys.stdout, fieldnames=rows[0], delimiter="\t", lineterminator="\n")
    writer.writeheader()
    writer.writerows(rows)


if __name__ == "__main__":
    main()
