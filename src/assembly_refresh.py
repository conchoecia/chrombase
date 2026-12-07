"""Compare assembly membership and apply explicitly approved changes to a new selection."""

import csv
import hashlib
import io
import json
import re
from collections import Counter, defaultdict
from contextlib import contextmanager
from pathlib import Path
from tempfile import TemporaryDirectory

from selection_snapshot import entry, read_snapshot

ROUTES = ("annotated_chr", "unannotated_chr")
ACCESSION = "Assembly Accession"
PAIRED = "Assembly Paired Assembly Accession"
VERSION = re.compile(r"GC[AF]_\d+\.\d+")
FIELDS = (
    "apply",
    "change",
    "old_accession",
    "new_accession",
    "old_route",
    "new_route",
    "organism",
    "old_assembly_bp",
    "new_assembly_bp",
)


def membership(accessions):
    return hashlib.sha256("\n".join(sorted(accessions)).encode()).hexdigest()


@contextmanager
def new_directory(destination):
    destination = Path(destination)
    if destination.exists():
        raise ValueError(f"Choose a new output directory: {destination}")
    destination.parent.mkdir(parents=True, exist_ok=True)
    with TemporaryDirectory(dir=destination.parent) as stage:
        pending = Path(stage, "new")
        pending.mkdir()
        yield pending
        pending.rename(destination)


def source_spec(snapshot, tables, ignore=None):
    if snapshot:
        spec = {"snapshot": str(Path(snapshot).resolve())}
    else:
        spec = {"tables": {r: str(Path(p).resolve()) for r, p in zip(ROUTES, tables)}}
    if ignore:
        spec["ignore"] = str(Path(ignore).resolve())
    return spec


def load_source(spec):
    snapshot = None
    if "snapshot" in spec:
        files, snapshot = read_snapshot(spec["snapshot"])
    else:
        files = spec["tables"]
    info = {"tables_sha256": {}}
    if snapshot:
        info["snapshot_sha256"] = snapshot["snapshot_sha256"]
        for field in ("scrape_date", "embargo_as_of", "genbargo_revision"):
            info[field] = snapshot.get(field)
    ignored = set()
    if spec.get("ignore"):
        data = Path(spec["ignore"]).read_bytes()
        ignored = {
            line.strip()
            for line in data.decode().splitlines()
            if line.strip() and not line.lstrip().startswith("#")
        }
        info["ignore_sha256"] = hashlib.sha256(data).hexdigest()
    rows, columns = {}, {}
    for route in ROUTES:
        data = Path(files[route]).read_bytes()
        checksum = hashlib.sha256(data).hexdigest()
        if snapshot and checksum != snapshot["selection"][route]["sha256"]:
            raise ValueError(f"Selection changed while opening {files[route]}")
        info["tables_sha256"][route] = checksum
        reader = csv.DictReader(io.StringIO(data.decode("utf-8-sig"), newline=""), delimiter="\t")
        columns[route] = reader.fieldnames
        if not reader.fieldnames or ACCESSION not in reader.fieldnames:
            raise ValueError(f"Missing {ACCESSION} in {files[route]}")
        seen = set()
        for row in reader:
            acc = row[ACCESSION]
            if not VERSION.fullmatch(acc or "") or acc in seen or None in row or None in row.values():
                raise ValueError(f"Invalid or duplicate accession or malformed row in {files[route]}: {acc}")
            seen.add(acc)
            if route == "annotated_chr" or acc not in ignored:
                rows[route, acc] = row
    return rows, columns, info


def changes(old, new):
    removed, added = old.keys() - new.keys(), new.keys() - old.keys()
    actions = []

    def add(action, before=None, after=None):
        row = new[after] if after else old[before]
        old_route, old_id = before or ("", "")
        new_route, new_id = after or ("", "")
        actions.append(
            {
                "apply": "no",
                "change": action,
                "old_accession": old_id,
                "new_accession": new_id,
                "old_route": old_route,
                "new_route": new_route,
                "organism": row.get("Organism Name", ""),
                "old_assembly_bp": old.get(before, {}).get("Assembly Stats Total Sequence Length", ""),
                "new_assembly_bp": new.get(after, {}).get("Assembly Stats Total Sequence Length", ""),
            }
        )

    # First match the same accession across routes, then versions of the same assembly,
    # then explicit GenBank/RefSeq pairs. Multiple candidates stay separate for review.
    def match(pairs, kind):
        forward, reverse = defaultdict(set), defaultdict(set)
        for before, after in pairs:
            forward[before].add(after)
            reverse[after].add(before)
        for before, targets in forward.items():
            if len(targets) != 1:
                continue
            after = next(iter(targets))
            if len(reverse[after]) != 1:
                continue
            label = kind
            if kind == "version update" and int(after[1].rsplit(".", 1)[1]) < int(before[1].rsplit(".", 1)[1]):
                label = "version rollback"
            add(label, before, after)
            removed.remove(before)
            added.remove(after)

    for kind, key in (("route change", lambda acc: acc), ("version update", lambda acc: acc.rsplit(".", 1)[0])):
        index = defaultdict(list)
        for after in added:
            index[key(after[1])].append(after)
        match([(before, after) for before in removed for after in index[key(before[1])]], kind)
    by_id, by_pair = defaultdict(set), defaultdict(set)
    for after in added:
        by_id[after[1]].add(after)
        by_pair[new[after].get(PAIRED)].add(after)
    match(
        [
            (before, after)
            for before in removed
            for after in by_id[old[before].get(PAIRED)] | by_pair[before[1]]
        ],
        "paired representative",
    )
    for before in removed:
        add("leave selection", before=before)
    for after in added:
        add("add", after=after)
    return sorted(
        actions,
        key=lambda row: (
            row["organism"],
            row["old_accession"],
            row["new_accession"],
            row["old_route"],
            row["new_route"],
        ),
    )


def write_table(path, fields, rows):
    with path.open("w", newline="") as stream:
        writer = csv.DictWriter(stream, fields, delimiter="\t", lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


def json_file(path, value):
    path.write_text(json.dumps(value, indent=2, sort_keys=True) + "\n")


def preview(current, candidate, directory):
    old, _, old_info = load_source(current)
    new, _, new_info = load_source(candidate)
    actions = changes(old, new)
    with new_directory(directory) as path:
        write_table(path / "changes.tsv", FIELDS, actions)
        json_file(
            path / "plan.json",
            {
                "version": 1,
                "current": current,
                "candidate": candidate,
                "current_inputs": old_info,
                "candidate_inputs": new_info,
            },
        )
    return actions


def decisions(path, expected):
    with path.open(newline="") as stream:
        reader = csv.DictReader(stream, delimiter="\t")
        if tuple(reader.fieldnames or ()) != FIELDS:
            raise ValueError("The review table header changed. Regenerate the plan.")
        actual = list(reader)

    def identity(row):
        return tuple(row[f] for f in FIELDS[1:])

    if Counter(map(identity, actual)) != Counter(map(identity, expected)):
        raise ValueError("The review no longer describes these changes. Regenerate the plan.")
    for row in actual:
        if None not in row and row["apply"] == "both" and row["change"] in ("version update", "version rollback", "paired representative"):
            continue
        if row["apply"] not in ("yes", "no") or None in row:
            raise ValueError("Use yes or no, or both for a version or paired-accession replacement.")
    return actual


def confirm(plan_dir, output, accept_all=False):
    plan_dir = Path(plan_dir)
    plan = json.loads((plan_dir / "plan.json").read_text())
    if plan["version"] != 1:
        raise ValueError("Unknown plan version")
    old, old_cols, old_info = load_source(plan["current"])
    new, new_cols, new_info = load_source(plan["candidate"])
    if (old_info, new_info) != (plan["current_inputs"], plan["candidate_inputs"]):
        raise ValueError("A reviewed input changed. Regenerate the plan.")
    choices = decisions(plan_dir / "changes.tsv", changes(old, new))
    selected = old.copy()
    for row in choices:
        if accept_all and row["apply"] != "both":
            row["apply"] = "yes"
        if row["apply"] in ("yes", "both"):
            if row["old_accession"] and row["apply"] == "yes":
                del selected[row["old_route"], row["old_accession"]]
            if row["new_accession"]:
                key = row["new_route"], row["new_accession"]
                selected[key] = new[key]
    with new_directory(output) as path:
        selection, baseline, approved = {}, {}, {}
        for route in ROUTES:
            table = path / (route + ".tsv")
            fields = list(dict.fromkeys(old_cols[route] + new_cols[route]))
            rows = [selected[k] for k in sorted(selected) if k[0] == route]
            write_table(table, fields, rows)
            selection[route] = entry(table, path)
            baseline[route] = membership(acc for r, acc in old if r == route)
            approved[route] = membership(row[ACCESSION] for row in rows)
        review_path = path / "decisions.tsv"
        write_table(review_path, FIELDS, choices)
        review = {
            "baseline_membership": baseline,
            "approved_membership": approved,
            "current_inputs": old_info,
            "candidate_inputs": new_info,
            "decisions": entry(review_path, path),
        }
        json_file(path / "selection.json", {"version": 1, "selection": selection, "refresh_review": review})
    return sum(row["apply"] != "no" for row in choices), len(choices)


def installed_accessions(path):
    import yaml

    with path.open() as stream:
        doc = yaml.load(stream, Loader=getattr(yaml, "CSafeLoader", yaml.SafeLoader))
    if not isinstance(doc, dict) or not isinstance(doc.get("species"), dict):
        raise TypeError(f"Expected a species mapping in the assembly manifest {path}")
    result = set()
    for sample, record in doc["species"].items():
        acc = record.get("assembly_accession") if isinstance(record, dict) else None
        if not acc and isinstance(record, dict):
            # Some older ODP manifests stored only a path to the versioned FASTA.
            name = Path(record.get("genome") or "").name
            match = re.fullmatch(r"(GC[AF]_\d+\.\d+)\.chr\.fasta(?:\.gz)?", name)
            acc = match[1] if match else sample
        if not isinstance(acc, str) or not VERSION.fullmatch(acc) or acc in result:
            raise ValueError(f"Missing, ambiguous or duplicate assembly for {sample} in {path}")
        result.add(acc)
    return result


def check_refresh(config, manifests):
    """Check published membership under the Snakemake controller lock, before jobs start."""
    route = config["selection_route"]
    desired = membership(config["assemAnn"])
    review = (config["verified_snapshot"] or {}).get("refresh_review")
    if review and review["approved_membership"][route] != desired:
        raise ValueError(
            "The requested membership differs from the confirmed selection. Check temporary exclusions and review again."
        )
    present = [p for p in map(Path, manifests) if p.is_file()]
    if not present and route == "unannotated_chr":
        # Covers switching marker references in an existing projection build.
        present = sorted(Path.cwd().glob("NCBI_odp_db.unannotated.*.yaml"))
    allowed = {desired}
    if review:
        allowed.add(review["baseline_membership"][route])
    for path in present:
        installed = installed_accessions(path)
        if membership(installed) not in allowed:
            candidate = set(config["assemAnn"])
            raise ValueError(
                f"Refresh requires confirmation for {route}: {len(candidate - installed)} accessions entering, "
                f"{len(installed - candidate)} leaving {path}. "
                "Run scripts/review_refresh.py plan with the installed and proposed selections, "
                "confirm your choices, and set selection_snapshot to the confirmed selection.json."
            )
    if not present:
        # A previous receipt may survive an interrupted or older build. Never treat
        # that evidence of a populated build as a clean first installation.
        receipt = Path(config["tool"], "output", route + ".selection.json")
        if receipt.exists():
            last = json.loads(receipt.read_text())
            saved = last.get("effective_membership_sha256")
            if saved is None:
                source = Path(last["selection_file"])
                data = source.read_bytes()
                if hashlib.sha256(data).hexdigest() != last["selection_sha256"]:
                    raise ValueError(
                        f"Cannot verify the previous build selection from {receipt}. Restore its original selection or manifest."
                    )
                ignored = set((last.get("temporary_ignore") or {}).get("excluded_accessions", []))
                ids = (r[ACCESSION] for r in csv.DictReader(io.StringIO(data.decode()), delimiter="\t"))
                saved = membership(acc for acc in ids if acc not in ignored)
            if saved not in allowed:
                raise ValueError(
                    f"Refresh requires confirmation against the previous selection in {receipt}. Run scripts/review_refresh.py plan."
                )
