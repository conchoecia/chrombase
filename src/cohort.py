"""Accession-level evidence for a chromosome-scale download cohort."""
import json

import pandas as pd
from nuclear import LEVELS

ACC = "Assembly Accession"
TAX = "Organism Taxonomic ID"
META = {ACC: "accession", TAX: "taxid", "Assembly BioSample Accession": "biosample",
        "Assembly Paired Assembly Accession": "paired_accession", "Assembly Linked Assembly Accession": "linked_accession",
        "Assembly Linked Assembly Type": "linked_type", "Organism Name": "organism", "Assembly Level": "assembly_level"}


def ledger(intakes, screens, selected, embargoes, downloads, ignored):
    all_rows = pd.concat(intakes, ignore_index=True)
    # Datasets flattens one-to-many linked assemblies onto separate rows.
    # An accession can have two distinct partner/type pairs in the same report.
    linked_cols = ["Assembly Linked Assembly Accession", "Assembly Linked Assembly Type"]
    links = all_rows[[ACC, *linked_cols]].dropna(subset=linked_cols, how="all").drop_duplicates()
    links = links.fillna("").sort_values([ACC, *linked_cols])
    relationships = {
        accession: json.dumps([{"accession": partner, "type": kind}
                               for partner, kind in group[linked_cols].itertuples(index=False, name=None)])
        for accession, group in links.groupby(ACC, sort=False)
    }
    invariant = [TAX, "Assembly Level", "is_annotated", "Organism Name", "Assembly BioSample Accession",
                 "Assembly Paired Assembly Accession", "Annotation Release Date"]
    package_fields = {"has_GFF": "package_has_gff", "has_protein": "package_has_protein"}
    invariant.extend(name for name in package_fields if name in all_rows)
    if (all_rows.groupby(ACC)[invariant].nunique(dropna=False) > 1).any().any():
        raise ValueError("Conflicting metadata for the same accession.version in the intake")
    raw = all_rows.drop_duplicates(ACC).set_index(ACC, drop=False)
    out = raw[list(META)].rename(columns=META).copy()
    out["linked_assemblies"] = out.accession.map(relationships).fillna("[]")
    multiple = links[ACC].duplicated(keep=False)
    out.loc[out.accession.isin(links.loc[multiple, ACC]), ["linked_accession", "linked_type"]] = pd.NA
    out["nuclear_screen"] = out.accession.map(screens)
    eligible_level = out.assembly_level.isin(LEVELS)
    out["eligible_assembly_level"] = eligible_level
    if out.loc[eligible_level, "nuclear_screen"].isna().any():
        raise ValueError("Eligible accessions lack a sequence-screen decision")
    out["package_has_gff_and_protein"] = raw["is_annotated"].eq(1)
    for original, field in package_fields.items():
        if original in raw:
            if not raw[original].isin([0, 1]).all():
                raise ValueError(f"Missing or ambiguous package evidence in {original}")
            out[field] = raw[original].eq(1)
    if all(field in out for field in package_fields.values()):
        if (out.package_has_gff & out.package_has_protein).ne(out.package_has_gff_and_protein).any():
            raise ValueError("GFF/protein flags disagree with the annotation package flag")
    out["annotation_release_date"] = raw["Annotation Release Date"]
    out["annotation_date_package_disagree"] = (
        out.annotation_release_date.notna() != out.package_has_gff_and_protein
    )
    catalog = pd.concat(selected, ignore_index=True)
    catalog = catalog.loc[catalog.chrscale, [ACC, "annotated", "Assembly Paired Assembly Accession"]].drop_duplicates()
    chr_rows = catalog.set_index(ACC, verify_integrity=True)
    out["annotation_route"] = out.accession.map(chr_rows["annotated"].map({True: "downloaded", False: "projected"}))
    policy = pd.concat(embargoes, ignore_index=True)[[ACC, "Embargo", "EmbargoReason"]].drop_duplicates()
    policy = policy.set_index(ACC, verify_integrity=True)
    if set(chr_rows.index) != set(policy.index) or policy.Embargo.isna().any():
        raise ValueError("The embargo report must classify each selected chromosome-scale candidate")
    out["embargo_status"] = out.accession.map(policy["Embargo"])
    out["embargo_reason"] = out.accession.map(policy["EmbargoReason"])
    out["included"] = out.accession.isin(downloads)
    human = out.taxid.eq(9606) | out.organism.eq("Homo sapiens")
    human_excluded = human & out.annotation_route.eq("projected") & out.embargo_status.eq("Not Embargoed")
    allowed = out.embargo_status.eq("Not Embargoed") & ~human_excluded
    if set(downloads) != set(out.index[allowed]) or set(chr_rows.index) - set(raw.index):
        raise ValueError("Download cohort disagrees with intake, embargo, or human decisions")

    reason = pd.Series("excluded during representative selection", index=raw.index)
    reason.loc[~eligible_level] = "outside chromosome-scale assembly levels"
    nonnuclear = eligible_level & out.nuclear_screen.ne("nuclear")
    reason.loc[nonnuclear] = out.loc[nonnuclear, "nuclear_screen"]
    annotated = chr_rows.loc[chr_rows.annotated]
    paired = (out.accession.isin(annotated["Assembly Paired Assembly Accession"].dropna())
              | out.paired_accession.isin(annotated.index))
    reason.loc[paired & out.annotation_route.isna() & ~out.package_has_gff_and_protein
               & out.nuclear_screen.eq("nuclear")] = "annotated paired assembly selected"
    reason.loc[out.accession.isin(ignored)] = "explicit assembly ignore list"
    out["candidate_decision"] = reason.mask(out.annotation_route.notna(), "passed to embargo screen")
    out["human_filter_decision"] = "not evaluated"
    out.loc[out.embargo_status.eq("Not Embargoed"), "human_filter_decision"] = "retained"
    out.loc[human_excluded, "human_filter_decision"] = "excluded unannotated human"
    reason.loc[out.embargo_status.notna() & out.embargo_status.ne("Not Embargoed")] = "held by embargo screen"
    reason.loc[human_excluded] = "unannotated human"
    reason.loc[out.included] = "selected for download"
    out["selection_reason"] = reason
    return out.reset_index(drop=True).sort_values("accession")


def per_taxon(frame):
    subset = frame[frame.included].copy()
    subset["selection_rule"] = "downloaded annotation first, then RefSeq, then lexical accession.version"
    subset["projected"] = subset.annotation_route.eq("projected")
    subset["genbank"] = ~subset.accession.str.startswith("GCF_")
    return subset.sort_values(["taxid", "projected", "genbank", "accession"]).drop_duplicates("taxid").drop(columns=["projected","genbank"])


def differences(old, new):
    previous = old.set_index("accession")
    current = new.set_index("accession")
    added = set(current.index[current.included]) - set(previous.index[previous.included])
    removed = set(previous.index[previous.included]) - set(current.index[current.included])
    paired_replacements = {}
    if "paired_accession" in current:
        # Explicit NCBI GCA/GCF pairs can switch representatives without
        # sharing an accession root. Links between haplotypes are separate.
        for candidate in added:
            paired = current.at[candidate, "paired_accession"]
            if pd.notna(paired):
                paired_replacements.setdefault(paired, set()).add(candidate)
        for retired in removed:
            for frame in (previous, current):
                if retired in frame.index and "paired_accession" in frame:
                    paired = frame.at[retired, "paired_accession"]
                    if paired in added:
                        paired_replacements.setdefault(retired, set()).add(paired)
    replacements = {}
    for acc in added:
        replacements.setdefault(acc.rsplit(".", 1)[0], []).append(acc)
    rows = []
    newly_excluded = (set(current.index) - set(previous.index)) - set(current.index[current.included])
    reason_changed = set()
    if "selection_reason" in previous:
        shared = previous.index.intersection(current.index)
        changed = previous.loc[shared, "selection_reason"].fillna("").ne(current.loc[shared, "selection_reason"].fillna(""))
        reason_changed = set(shared[changed])
    for acc in sorted(added | removed | newly_excluded | reason_changed):
        reason = current.at[acc, "selection_reason"] if acc in current.index else "absent from new intake"
        newer = (set(replacements.get(acc.rsplit(".", 1)[0], ()))
                 | paired_replacements.get(acc, set())) if acc in removed else set()
        change = ("added" if acc in added else "replaced" if newer else
                  "excluded" if acc in removed or acc in newly_excluded else "decision changed")
        rows.append((acc, change, ",".join(sorted(newer)), reason))
    return pd.DataFrame(rows, columns=["accession","change","replacement","reason"])
