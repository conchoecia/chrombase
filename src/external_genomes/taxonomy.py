"""Species names to NCBI taxids, from the NCBI taxonomy dump (names.dmp, nodes.dmp, merged.dmp).

Taxids reported by a source are used only when they exist in NCBI and their
scientific name matches; GWH, for example, gives its own taxids (1000001703)
to species that NCBI does not have.
"""
from pathlib import Path

METAZOA = 33208
_NAME_CLASSES = {"scientific name", "synonym", "equivalent name", "genbank synonym", "includes", "misspelling"}


class Taxonomy:
    def __init__(self, taxdump_dir):
        d = Path(taxdump_dir)
        self.parent, self.rank, self.scientific = {}, {}, {}
        self.names = {}
        with open(d / "nodes.dmp") as fh:
            for line in fh:
                f = line.split("\t|\t", 3)
                self.parent[int(f[0])] = int(f[1])
                self.rank[int(f[0])] = f[2]
        with open(d / "names.dmp") as fh:
            for line in fh:
                f = line.rstrip("\t|\n").split("\t|\t")
                taxid, name, cls = int(f[0]), f[1], f[3]
                if cls == "scientific name":
                    self.scientific[taxid] = name
                if cls in _NAME_CLASSES:
                    self.names.setdefault(name.lower(), {}).setdefault(taxid, cls)
        self.merged = {}
        if (d / "merged.dmp").exists():
            with open(d / "merged.dmp") as fh:
                for line in fh:
                    f = line.rstrip("\t|\n").split("\t|\t")
                    self.merged[int(f[0])] = int(f[1])

    def lineage(self, taxid):
        seen = []
        while taxid in self.parent and taxid not in seen:
            seen.append(taxid)
            if self.parent[taxid] == taxid:
                break
            taxid = self.parent[taxid]
        return seen

    def is_metazoan(self, taxid):
        return METAZOA in self.lineage(taxid)

    def species_of(self, taxid):
        """The species-rank ancestor (or the taxid itself), so subspecies and strains compare as one species."""
        for t in self.lineage(taxid):
            if self.rank.get(t) == "species":
                return t
        return taxid

    def above_species(self, taxid):
        """The rank of taxid when no species is at or above it in its lineage (a genus or family), else ''."""
        if any(self.rank.get(t) == "species" for t in self.lineage(taxid)):
            return ""
        return self.rank.get(taxid) or "no rank"

    def resolve(self, name, source_taxid=None):
        """(taxid, method) for a name, or (None, reason)."""
        name = " ".join(str(name or "").replace("_", " ").split())
        try:
            tid = int(source_taxid)
            tid = self.merged.get(tid, tid)
        except (TypeError, ValueError):
            tid = None
        if tid in self.scientific and (not name or self.scientific[tid].lower() == name.lower()):
            return tid, "source taxid"
        for candidate, how in ((name, ""), (" ".join(name.split()[:2]), " (first two words)")):
            hits = self.names.get(candidate.lower(), {})
            sci = [t for t, cls in hits.items() if cls == "scientific name"]
            other = [t for t, cls in hits.items() if cls != "scientific name"]
            if len(sci) == 1:
                return sci[0], "scientific name" + how
            if len(sci) > 1:
                animal = [t for t in sci if self.is_metazoan(t)]
                if len(animal) == 1:
                    return animal[0], "scientific name, the only animal homonym" + how
                return None, "ambiguous name"
            if len(set(other)) == 1:
                return other[0], "synonym" + how
        genus = name.split()[0] if name else ""
        hits = [t for t, cls in self.names.get(genus.lower(), {}).items()
                if cls == "scientific name" and self.rank.get(t) == "genus"]
        if len(hits) == 1:
            return hits[0], "genus only"
        return None, "name not in NCBI taxonomy"


def annotate(rows, taxonomy):
    """Fill ncbi_taxid, taxid_method and lineage_metazoa in catalog rows, trying each candidate name."""
    for row in rows:
        names = [row.get("organism_name", "")]
        names += [n.strip() for n in row.get("notes", "").split("species candidates:")[-1].split(";")[0].split(",")
                  if "species candidates:" in row.get("notes", "")]
        best = (None, "no name")
        for name in dict.fromkeys(n for n in names if n):
            taxid, method = taxonomy.resolve(name, row.get("source_taxid"))
            if taxid and method != "genus only":
                best = (taxid, method)
                row["organism_name"] = name if method != "source taxid" else row["organism_name"]
                break
            if taxid and best[0] is None:
                best = (taxid, method)
        taxid, method = best
        rank = taxonomy.above_species(taxid) if taxid else ""
        if rank and method != "genus only":
            method = f"{rank} only ({method})"       # e.g. a source taxid that names a genus
        row["ncbi_taxid"] = taxid or ""
        row["taxid_method"] = method
        row["lineage_metazoa"] = "" if taxid is None else str(taxonomy.is_metazoan(taxid))
    return rows
