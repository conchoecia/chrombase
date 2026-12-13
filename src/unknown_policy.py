"""Treat assemblies that no public-use policy covers as public, as Chrombase did before Genbargo's review default."""
import pandas as pd

OPEN = "Not Embargoed"
REVIEW = "Embargo Ambiguous"
BASIS = "no_matching_policy"
NOTE = " Chrombase treats an assembly that no policy covers as public."


def clear_unknown(everything, held, cleared):
    """Move held assemblies whose only finding is that no policy matches into the cleared table.

    Genbargo sends them to review. Assemblies held for any other reason, such as
    a notice in the record or affiliate terms, stay held. Returns the three tables
    and the accessions moved.
    """
    unknown = everything["Embargo"].eq(REVIEW) & everything["EmbargoBasis"].eq(BASIS)
    moved = set(everything.loc[unknown, "Assembly Accession"])
    everything = everything.copy()
    everything.loc[unknown, "Embargo"] = OPEN
    everything.loc[unknown, "EmbargoReason"] = everything.loc[unknown, "EmbargoReason"].fillna("") + NOTE
    leaving = held["Assembly Accession"].isin(moved)
    if leaving.sum() != len(moved) or cleared["Assembly Accession"].isin(moved).any():
        raise ValueError("Genbargo's split tables disagree with its full table")
    cleared = pd.concat([cleared, everything.loc[unknown, cleared.columns]], ignore_index=True)
    return everything, held.loc[~leaving], cleared, moved
