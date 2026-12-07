"""Replay the September 6 animal cohort with accession-specific screening evidence."""
import argparse
import hashlib
import json
from pathlib import Path
import subprocess
import sys
import tempfile

import pandas as pd

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
sys.path.insert(0, str(ROOT / "src"))
from cohort import ACC, TAX, differences, ledger, per_taxon
from InferDB import filter_raw_genome_df, load_and_cleanup_NCBI_datasets_tsv_df
from nuclear import LEVELS


def read(path):
    return pd.read_csv(path, sep="\t", low_memory=False)


def downloadable(candidates):
    human = candidates[TAX].eq(9606) | candidates["Organism Name"].eq("Homo sapiens")
    return set(candidates.loc[candidates.Embargo.eq("Not Embargoed") & ~(human & ~candidates.annotated), ACC])


def historical_baseline(args, manifest):
    for path in [args.intake, args.archived_catalog, *args.archived_policy, *args.archived_selection]:
        if hashlib.sha256(path.read_bytes()).hexdigest() != manifest["historical_inputs_sha256"][path.name]:
            raise ValueError(f"Unexpected contents for September archive {path.name}")
    old = pd.concat([read(path) for path in args.archived_policy], ignore_index=True)
    catalog = read(args.archived_catalog)
    old_routes = old.set_index(ACC, verify_integrity=True).annotated.sort_index()
    candidate_routes = catalog.loc[catalog.chrscale].set_index(ACC, verify_integrity=True).annotated.sort_index()
    if not old_routes.equals(candidate_routes):
        raise ValueError("Historical selector and embargo candidate lists disagree")
    published = pd.concat([read(path) for path in args.archived_selection], ignore_index=True)
    prior = set(published[ACC])
    digest = hashlib.sha256(("\n".join(sorted(prior)) + "\n").encode()).hexdigest()
    if len(published) != len(prior) or digest != manifest["published_accession_set_sha256"]:
        raise ValueError("Historical download cohort disagrees with published Table S1")
    if downloadable(old) != prior:
        raise ValueError("Historical embargo and human policy did not reproduce the published cohort")
    return old, prior


def replay(args):
    manifest = json.loads((HERE / "inputs.json").read_text())
    for name, digest in manifest["genbargo_files_sha256"].items():
        if hashlib.sha256((args.genbargo.parent / name).read_bytes()).hexdigest() != digest:
            raise ValueError(f"Unexpected policy file for the dated Genbargo replay: {name}")
    old, old_final = historical_baseline(args, manifest)
    raw = read(args.intake)
    screen_rows = read(args.screen).set_index(ACC, verify_integrity=True)
    screen = screen_rows["nuclear_screen"]
    expected = set(raw.loc[raw["Assembly Level"].isin(LEVELS), ACC])
    if set(screen.index) != expected or screen.isna().any():
        raise ValueError("Screen must classify every eligible accession.version in the historical intake")
    ignored = {line.split()[0] for line in (HERE / "assembly_ignore_list.txt").read_text().splitlines()
               if line.strip() and not line.lstrip().startswith("#")}
    ignored.update(("GCA_900186335.3", "GCA_000002165.1", "GCF_000002265.2"))
    clean = load_and_cleanup_NCBI_datasets_tsv_df(args.intake, ignored)
    clean["nuclear_screen"] = clean[ACC].map(screen)
    selected = filter_raw_genome_df(clean, [], suppress_text=True)
    chr_rows = selected[selected.chrscale].copy()
    new = chr_rows.loc[~chr_rows[ACC].isin(old[ACC])].copy()
    lineage_by_taxid = old.drop_duplicates(TAX).set_index(TAX).Lineage
    new["Lineage"] = new[TAX].map(lineage_by_taxid).fillna("")
    with tempfile.TemporaryDirectory() as directory:
        tmp = Path(directory)
        decisions = [old[old[ACC].isin(chr_rows[ACC])]]
        if len(new):
            new.to_csv(tmp / "new.tsv", sep="\t", index=False)
            subprocess.run([sys.executable, str(args.genbargo), "-c", "--as-of", manifest["snapshot_date"],
                            "--no-dashboard", "-p", "added", "-d", directory, "-t", str(tmp / "new.tsv")], check=True)
            decisions.append(read(tmp / "added_all_20250906.tsv"))
        policy = pd.concat(decisions, ignore_index=True)
    result = ledger([raw], screen, [selected], [policy], downloadable(policy), ignored)
    old_status = old.set_index(ACC).Embargo
    result["historical_embargo_status"] = result.accession.map(old_status)
    result["policy_evidence"] = ""
    reused = result.accession.isin(old[ACC]) & result.embargo_status.notna()
    result.loc[reused, "policy_evidence"] = "archived September decision"
    result.loc[result.accession.isin(new[ACC]), "policy_evidence"] = "dated replay on September metadata"
    result["sequence_evidence"] = result.accession.map(screen_rows.source).fillna("")
    result["previously_included"] = result.accession.isin(old_final)

    prior = result[["accession"]].assign(included=result.previously_included)
    changes = differences(prior, result)
    audit = result.set_index("accession")
    for row in changes.loc[changes.change.eq("added")].itertuples():
        candidate = audit.loc[row.accession]
        if candidate.assembly_level == "Complete Genome":
            reason = "Complete Genome with a retained nuclear molecule"
        elif candidate.annotation_date_package_disagree:
            reason = "annotation package availability disagrees with release date"
        else:
            raise ValueError(f"Unexplained addition to the September cohort: {row.accession}")
        changes.loc[row.Index, "reason"] = reason
    out = args.output
    out.mkdir(parents=True, exist_ok=True)
    for name, table in (("intake", result), ("one_per_taxon", per_taxon(result)),
                        ("candidate_decisions", result[result.eligible_assembly_level])):
        table.to_csv(out / f"{name}.tsv.gz", sep="\t", index=False, compression={"method": "gzip", "mtime": 0})
    changes.to_csv(out / "changes.tsv", sep="\t", index=False)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    for arg in ("intake", "screen", "genbargo", "output"):
        p.add_argument(arg, type=Path)
    p.add_argument("--archived-catalog", type=Path, required=True)
    p.add_argument("--archived-policy", type=Path, nargs=2, required=True)
    p.add_argument("--archived-selection", type=Path, nargs=2, required=True)
    replay(p.parse_args())
