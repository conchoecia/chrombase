"""Classify deposited NCBI sequence records before selection and download."""
import re

LEVELS = {"Chromosome", "Complete Genome"}
ORGANELLE = re.compile(r"mitochond|chloroplast|plastid|apicoplast|kinetoplast|chromatophore|hydrogenosome", re.I)


def exclusion(row):
    """Return a reason or the empty string for a retained nuclear molecule."""
    name = str(row.get("chr_name", "")).strip()
    location = str(row.get("assigned_molecule_location_type", ""))
    fields = (location, name, row.get("sequence_name", ""), row.get("assembly_unit", ""))
    if any(ORGANELLE.search(str(value)) for value in fields) or name.upper() in {"MT", "CHRM", "PT"}:
        return "organelle"
    if row.get("role") != "assembled-molecule":
        return "not an assembled molecule"
    if str(row.get("assembly_unit", "")).lower() == "non-nuclear" or location.lower() in {"plasmid", "extrachromosomal"}:
        return "non-nuclear molecule"
    if name.lower() in {"un", "unknown", "na", "nan", "n/a", "none", "<na>", ""}:
        return "no assigned chromosome"
    return ""


def screen_reports(rows):
    status = {}
    for row in rows:
        acc = row["assembly_accession"]
        reason = exclusion(row)
        if acc not in status:
            status[acc] = set()
        status[acc].add(reason)
    return {acc: ("nuclear" if "" in reasons else ", ".join(sorted(reasons)))
            for acc, reasons in status.items()}
