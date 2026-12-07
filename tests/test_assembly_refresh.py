import json
import sys
from pathlib import Path

import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))
from assembly_refresh import (
    ACCESSION,
    FIELDS,
    PAIRED,
    ROUTES,
    changes,
    check_refresh,
    confirm,
    load_source,
    preview,
    source_spec,
    write_table,
)
from selection_snapshot import read_snapshot

A, U = ROUTES


def tables(root, name, records):
    paths = [root / f"{name}-{r}.tsv" for r in ROUTES]
    for route, path in zip(ROUTES, paths):
        write_table(
            path,
            (ACCESSION, PAIRED, "Organism Name", "Assembly Stats Total Ungapped Length"),
            [
                {
                    ACCESSION: acc,
                    PAIRED: paired,
                    "Organism Name": "Species one",
                    "Assembly Stats Total Ungapped Length": "100",
                }
                for r, acc, paired in records
                if r == route
            ],
        )
    return source_spec(None, paths)


def test_partial_confirmation_and_changed_inputs(tmp_path):
    old = tables(
        tmp_path,
        "before",
        [
            (A, "GCA_1.1", ""),
            (U, "GCA_2.1", "GCF_2.1"),
            (A, "GCA_3.1", ""),
            (A, "GCA_4.5", ""),
            (U, "GCA_5.1", ""),
            (U, "GCA_7.1", ""),
        ],
    )
    new = tables(
        tmp_path,
        "after",
        [
            (A, "GCA_1.2", ""),
            (A, "GCF_2.1", ""),
            (A, "GCA_4.2", ""),
            (A, "GCA_5.1", ""),
            (A, "GCA_6.1", ""),
            (U, "GCA_7.1", ""),
        ],
    )
    plan = tmp_path / "plan"
    rows = preview(old, new, plan)
    assert {row["change"] for row in rows} == {
        "version update",
        "version rollback",
        "route change",
        "leave selection",
        "paired representative",
        "add",
    }
    assert all(row["apply"] == "no" for row in rows)
    for row in rows:
        if row["change"] in {"version update", "paired representative"}:
            row["apply"] = "yes"
    write_table(plan / "changes.tsv", FIELDS, reversed(rows))
    approved = tmp_path / "approved"
    assert confirm(plan, approved) == (2, 6)
    snap = approved / "selection.json"
    selected, _, _ = load_source(source_spec(snap, None))
    assert set(selected) == {
        (A, "GCA_1.2"),
        (A, "GCF_2.1"),
        (A, "GCA_3.1"),
        (A, "GCA_4.5"),
        (U, "GCA_5.1"),
        (U, "GCA_7.1"),
    }
    with pytest.raises(ValueError, match="new output directory"):
        confirm(plan, approved)
    _, info = read_snapshot(snap)
    config = {
        "selection_route": A,
        "assemAnn": [acc for r, acc in selected if r == A],
        "verified_snapshot": info,
    }
    manifest = tmp_path / "active.yaml"
    manifest.write_text("species:\n  Sample:\n    genome: /old/GCA_999.1.chr.fasta.gz\n")
    with pytest.raises(ValueError, match="confirmation"):
        check_refresh(config, [manifest])
    raw = (approved / "decisions.tsv").read_text()
    (approved / "decisions.tsv").write_text(raw.replace("yes", "no"))
    with pytest.raises(ValueError, match="decisions changed"):
        read_snapshot(snap)
    with Path(new["tables"][A]).open("a") as f:
        f.write("GCA_17.1\t\tSample\t75\n")
    with pytest.raises(ValueError, match="input changed"):
        confirm(plan, tmp_path / "stale", True)
    assert not (tmp_path / "stale").exists()


def test_ambiguous_or_unrelated_same_species_is_never_an_automatic_exchange(tmp_path):
    old = tables(tmp_path, "old", [(A, "GCA_1.1", ""), (A, "GCA_1.2", ""), (U, "GCA_3.2", "")])
    new = tables(tmp_path, "new", [(A, "GCA_1.3", ""), (A, "GCA_8.3", "")])
    assert sorted(row["change"] for row in changes(load_source(old)[0], load_source(new)[0])) == [
        "add",
        "add",
        "leave selection",
        "leave selection",
        "leave selection",
    ]
    plan = tmp_path / "plan"
    rows = preview(old, new, plan)
    rows[0]["new_accession"] = "GCA_999.1"
    write_table(plan / "changes.tsv", FIELDS, rows)
    with pytest.raises(ValueError, match="no longer describes"):
        confirm(plan, tmp_path / "invalid", True)


def test_legacy_receipt_missing_manifest_and_invalid_ignore(tmp_path):
    from selection_snapshot import digest

    spec = tables(tmp_path, "legacy", [(A, "GCA_1.2", ""), (U, "GCA_22.1", "")])
    source = Path(spec["tables"][U])
    route_dir = tmp_path / "db" / "output"
    route_dir.mkdir(parents=True)
    receipt = route_dir / (U + ".selection.json")
    receipt.write_text(
        json.dumps(
            {
                "selection_file": str(source),
                "selection_sha256": digest(source),
                "temporary_ignore": {"excluded_accessions": []},
            }
        )
    )
    cfg = {"tool": str(route_dir.parent), "selection_route": U, "assemAnn": [], "verified_snapshot": None}
    with pytest.raises(ValueError, match="confirmation"):
        check_refresh(cfg, [])
    cfg["assemAnn"] = ["GCA_22.1"]
    check_refresh(cfg, [])
