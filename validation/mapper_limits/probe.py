"""Index synthetic references and report retrieval of a known terminal locus."""

import csv
import gzip
import random
import subprocess
import sys
import tempfile
from pathlib import Path

CODONS = [
    "GCT",
    "TGT",
    "GAT",
    "GAA",
    "TTT",
    "GGT",
    "CAT",
    "ATT",
    "AAA",
    "CTT",
    "ATG",
    "AAT",
    "CCT",
    "CAA",
    "CGT",
    "TCT",
    "ACT",
    "GTT",
    "TGG",
    "TAT",
]
AAS = "ACDEFGHIKLMNPQRSTVWY"


def main(lengths):
    rng = random.Random(19)
    indices = [rng.randrange(20) for _ in range(250)]
    dna = "".join(CODONS[i] for i in indices)
    protein = "".join(AAS[i] for i in indices)
    writer = csv.writer(sys.stdout, delimiter="\t", lineterminator="\n")
    writer.writerow(
        (
            "mapper",
            "version",
            "reference_bp",
            "index_exit",
            "mapping_exit",
            "matched_target_length",
            "start0",
            "end0",
        )
    )
    for total in lengths:
        with tempfile.TemporaryDirectory() as work:
            w = Path(work)
            ref = w / "target.fa.gz"
            with gzip.open(ref, "wb", compresslevel=1) as f:
                f.write(b">control\n" + b"A" * 100 + b"\n>long\n")
                n = total - len(dna)
                while n:
                    size = min(n, 65536)
                    f.write(b"N" * size + b"\n")
                    n -= size
                f.write(dna.encode() + b"\n")
            for tool, query in (("miniprot", protein), ("minimap2", dna)):
                ver = subprocess.check_output([tool, "--version"], text=True).strip()
                q, index = w / "query.fa", w / (tool + ".idx")
                q.write_text(">probe\n" + query + "\n")
                make = subprocess.run(
                    [tool, "-t", "2", "-d", str(index), str(ref)],
                    stdout=sys.stderr,
                    check=False,
                )
                fields = [tool, ver, total, make.returncode, "NA", "NA", "NA", "NA"]
                if make.returncode == 0:
                    hit = subprocess.run(
                        [tool, "-t", "2", str(index), str(q)],
                        capture_output=True,
                        check=False,
                        text=True,
                    )
                    fields[4] = hit.returncode
                    for line in hit.stdout.splitlines():
                        cols = line.split("\t")
                        if len(cols) >= 12 and cols[5] == "long":
                            fields[5:] = [cols[6], cols[7], cols[8]]
                            break
                writer.writerow(fields)
                sys.stdout.flush()


if __name__ == "__main__":
    main([int(n) for n in sys.argv[1:]])
