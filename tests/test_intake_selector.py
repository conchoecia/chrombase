from pathlib import Path
import sys

import pandas as pd
import pytest

sys.path.insert(0,str(Path(__file__).resolve().parents[1]/"src"))
from InferDB import filter_raw_genome_df
from cohort import ledger


def test_complete_pair_organellar_chromosome_haplotypes_and_human():
    records = []
    def add(acc,tax,level,annotation,status,pair=None):
        records.append({"Assembly Accession":acc,"Organism Taxonomic ID":tax,"Assembly Level":level,
            "is_annotated":int(annotation),"Annotation Release Date":"2024-05-01" if annotation else None,
            "Assembly Paired Assembly Accession":pair,"nuclear_screen":status,
            "Assembly Stats Contig L50":2,"Assembly Stats Contig N50":6,
            "Assembly Stats Number of Contigs":3,"Assembly Stats Total Sequence Length":12,
            "Assembly BioSample Accession":"SAM1","Assembly Linked Assembly Accession":None,
            "Assembly Linked Assembly Type":None,"Organism Name":"Homo sapiens" if tax==9606 else "test"})
    add("GCF_032362555.1",680683,"Complete Genome",True,"nuclear","GCA_032362555.1")
    add("GCA_032362555.1",680683,"Complete Genome",False,"nuclear","GCF_032362555.1")
    add("mitochondrial",2,"Chromosome",False,"organelle")
    add("haplotype1",3,"Chromosome",False,"nuclear")
    add("haplotype2",3,"Complete Genome",False,"nuclear")
    add("human",9606,"Complete Genome",False,"nuclear")
    raw = pd.DataFrame(records)
    selected = filter_raw_genome_df(raw,[],suppress_text=True)
    accessions = set(selected["Assembly Accession"])
    assert accessions == {"GCF_032362555.1","haplotype1","haplotype2","human"}
    policy = selected.assign(Embargo="Not Embargoed",EmbargoReason="test")
    statuses=dict(zip(raw["Assembly Accession"],raw.nuclear_screen))
    audit=ledger([raw],statuses,[selected],[policy],accessions-{"human"},set()).set_index("accession")
    assert audit.loc["human","selection_reason"]=="unannotated human"
    assert audit.loc["mitochondrial","selection_reason"]=="organelle"
    assert audit.loc["GCA_032362555.1","selection_reason"]=="annotated paired assembly selected"


def test_multiple_haplotype_relationships_and_discordant_annotation_date():
    import json
    records = []
    for acc, has_files, release, accession_pair in [
        ("GCF_1.1", 1, None, None), ("GCA_2.1", 0, "2025-01-01", "GCF_1.1"),
        ("GCA_3.1", 0, "2025-01-01", None),
    ]:
        records.append({"Assembly Accession": acc, "Organism Taxonomic ID": 1, "Assembly Level": "Complete Genome",
                        "is_annotated": has_files, "Annotation Release Date": release, "nuclear_screen": "nuclear",
                        "Assembly Stats Contig L50":1, "Assembly Stats Number of Contigs":2,
                        "Assembly Stats Total Sequence Length":20,"Assembly Stats Contig N50":10,
                        "Assembly Paired Assembly Accession":accession_pair, "Assembly BioSample Accession":"SAM1",
                        "Assembly Linked Assembly Accession":None, "Assembly Linked Assembly Type":None,
                        "Assembly BioSample Sample Identifiers Database":"SRA","Organism Name":"test"})
    multiple = dict(records[0])
    records[0].update({"Assembly Linked Assembly Accession":"GCA_5.1","Assembly Linked Assembly Type":"haplotype_1"})
    multiple.update({"Assembly Linked Assembly Accession":"GCA_6.1","Assembly Linked Assembly Type":"haplotype_2"})
    frame = pd.DataFrame(records + [multiple])
    selected = filter_raw_genome_df(frame, [], suppress_text=True)
    routes = selected.set_index("Assembly Accession").annotated.to_dict()
    assert routes == {"GCF_1.1":True,"GCA_3.1":False}
    policy = selected.assign(Embargo="Not Embargoed", EmbargoReason="test")
    screen = dict.fromkeys(frame["Assembly Accession"],"nuclear")
    audit = ledger([frame], screen, [selected], [policy], set(routes), set()).set_index("accession")
    links = json.loads(audit.loc["GCF_1.1","linked_assemblies"])
    assert [entry["accession"] for entry in links] == ["GCA_5.1","GCA_6.1"]
    assert audit.annotation_date_package_disagree.all()
    with pytest.raises(ValueError,match="embargo report"):
        ledger([frame], screen, [selected], [policy.iloc[0:0]], set(routes), set())


def test_refresh_pairs_use_accession_not_haplotype_relationships():
    from cohort import differences
    old = pd.DataFrame([
        {"accession": "GCA_1.1", "included": True, "paired_accession": "GCF_1.1"},
        {"accession": "GCA_2.1", "included": True, "linked_accession": "GCA_9.1"},
    ])
    new = pd.DataFrame([
        {"accession": "GCF_1.1", "included": True, "selection_reason": "selected", "paired_accession": None},
        {"accession": "GCA_9.1", "included": True, "selection_reason": "selected", "linked_accession": "GCA_2.1"},
    ])
    changes = differences(old, new).set_index("accession")
    assert changes.at["GCA_1.1", "replacement"] == "GCF_1.1"
    assert changes.at["GCA_2.1", "change"] == "excluded"
