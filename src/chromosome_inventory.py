"""Nuclear coverage and chromosome membership from the deposited sequence report."""

import re
from collections import defaultdict

from nuclear import exclusion

PART = re.compile(r"(.+)\.part(\d+)$", re.IGNORECASE)


def inventory(accession, rows, reported_bp):
    buckets = defaultdict(int)
    parts, seen = [], set()
    for row in rows:
        if row["assembly_accession"] != accession:
            raise ValueError("Mixed assemblies in sequence report")
        refseq = row.get("refseq_accession")
        record = (
            refseq
            if accession.startswith("GCF_") and refseq
            else row.get("genbank_accession") or refseq
        )
        if not record or record in seen:
            raise ValueError(
                f"Missing or repeated sequence accession for {accession}: {record}"
            )
        seen.add(record)
        reason = exclusion(row)
        unit = row.get("assembly_unit") or ""
        if row.get("length") in (None, ""):
            # NCBI omits the length of some unplaced scaffolds (all 597,817 of
            # GCA_000233375.4). Their bases cannot be counted; a retained
            # molecule without a length cannot be checked against the FASTA.
            if not reason:
                raise ValueError(f"No reported length for retained sequence {record}")
            buckets[unit, row.get("role", ""), reason + "; length not reported"] += 0
            continue
        size = int(row["length"])
        if size <= 0:
            raise ValueError(f"Invalid sequence length for {record}")
        buckets[unit, row.get("role", ""), reason or "retained"] += size
        if reason:
            continue
        name = str(row.get("chr_name") or "")
        match = PART.fullmatch(name)
        # Membership follows the deposited chromosome field. Part numbering
        # alone does not document orientation, intervening gaps or coordinates.
        chromosome = match[1] if match else name
        parts.append(
            {
                "accession": accession,
                "assembly_unit": unit,
                "record": record,
                "genbank_accession": row.get("genbank_accession") or "",
                "refseq_accession": refseq or "",
                "chromosome": chromosome,
                "deposited_name": name,
                "length_bp": size,
                "membership_source": "NCBI sequence report chr_name",
                "coordinate_status": "split layout unresolved"
                if match
                else "deposited record",
            }
        )
    chroms = {(p["assembly_unit"], p["chromosome"]) for p in parts}
    groups = [
        {
            "accession": accession,
            "assembly_unit": u,
            "role": r,
            "disposition": k,
            "bases": v,
        }
        for (u, r, k), v in sorted(buckets.items())
    ]
    retained = sum(p["length_bp"] for p in parts)
    total = sum(buckets.values())
    # Membership of duplicate ordinary labels within a unit is unresolved.
    names = defaultdict(list)
    for row in parts:
        names[row["assembly_unit"], row["chromosome"]].append(row["deposited_name"])
    ambiguous = any(n.lower() in {"unknown", "na", "nan", ""} for _, n in names) or any(
        len(g) > 1 and (len(set(g)) != len(g) or not all(PART.fullmatch(n) for n in g))
        for g in names.values()
    )
    for row in parts:
        group = names[row["assembly_unit"], row["chromosome"]]
        if len(group) > 1 and not all(PART.fullmatch(label) for label in group):
            row["coordinate_status"] = "chromosome layout unresolved"
    summary = {
        "accession": accession,
        "retained_bp": retained,
        "excluded_bp": total - retained,
        "sequence_report_bp": total,
        "retained_fasta_records": len(parts),
        "assembly_supported_chromosomes": None if ambiguous else len(chroms),
    }
    return with_denominator(summary, reported_bp), groups, parts


def with_denominator(summary, reported_bp):
    """Add the coverage of the assembly length NCBI reports in its metadata.

    Kept apart from the sequence report itself, so a cached inventory can be
    measured against the length given in a later intake table.
    """
    retained = summary["retained_bp"]
    fraction = retained / reported_bp if reported_bp and reported_bp > 0 else None
    status = ("unknown denominator" if fraction is None
              else "exceeds denominator" if retained > reported_bp else "ok")
    return {**summary, "denominator": "NCBI Assembly Stats Total Sequence Length",
            "denominator_bp": reported_bp, "retained_fraction": fraction, "coverage_status": status}
