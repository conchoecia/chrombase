from pathlib import Path
import sys

import pandas as pd
import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))
from unknown_policy import clear_unknown


def tables():
    everything = pd.DataFrame({
        "Assembly Accession": ["GCA_1.1", "GCA_2.1", "GCA_3.1", "GCA_4.1"],
        "Embargo": ["Embargo Ambiguous", "Embargo Ambiguous", "Embargoed", "Not Embargoed"],
        "EmbargoBasis": ["no_matching_policy", "archive_notice_review", "policy_clock", "open_deposition"],
        "EmbargoReason": ["No project-specific public-use policy has been established for this build.",
                          "Check the archive notice.", "Hold until 2027.", "Open."],
    })
    held = everything[everything.Embargo.ne("Not Embargoed")]
    cleared = everything[everything.Embargo.eq("Not Embargoed")]
    return everything, held, cleared


def test_only_assemblies_without_a_matching_policy_are_cleared():
    everything, held, cleared, moved = clear_unknown(*tables())
    assert moved == {"GCA_1.1"}
    assert list(cleared["Assembly Accession"]) == ["GCA_4.1", "GCA_1.1"]
    assert list(held["Assembly Accession"]) == ["GCA_2.1", "GCA_3.1"]
    row = everything.set_index("Assembly Accession").loc["GCA_1.1"]
    assert row.Embargo == "Not Embargoed" and row.EmbargoBasis == "no_matching_policy"
    assert row.EmbargoReason.endswith("Chrombase treats an assembly that no policy covers as public.")
    # A notice in the record or a dated hold keeps the assembly out.
    assert set(everything.loc[everything.Embargo.ne("Not Embargoed"), "Assembly Accession"]) == {"GCA_2.1", "GCA_3.1"}


def test_split_tables_must_agree_with_the_full_table():
    everything, held, cleared = tables()
    with pytest.raises(ValueError, match="disagree"):
        clear_unknown(everything, held.iloc[1:], cleared)
