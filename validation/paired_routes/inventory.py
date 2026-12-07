"""Write the marker family sets and retained sequence IDs used by both routes."""
import argparse
import gzip
from pathlib import Path


def fasta_ids(path):
    opener = gzip.open if path.suffix == ".gz" else open
    with opener(path, "rb") as handle:
        for line in handle:
            if line.startswith(b">"):
                yield line[1:].split()[0].decode("utf-8")


def write_ids(path, ids):
    with path.open("w") as out:
        for name in sorted(set(ids)):
            out.write(name + "\n")


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("hmm", type=Path)
    p.add_argument("protein_reference", type=Path)
    p.add_argument("retained_fasta", type=Path)
    p.add_argument("outdir", type=Path)
    args = p.parse_args()
    with args.hmm.open("rb") as handle:
        hmm_ids = [line.split()[1].decode().removesuffix(".aligned") for line in handle
                   if line.startswith(b"NAME ")]
    write_ids(args.outdir/"hmm_families.txt", hmm_ids)
    write_ids(args.outdir/"projected_families.txt",
              (name.rsplit("_", 1)[0] for name in fasta_ids(args.protein_reference)))
    write_ids(args.outdir/"retained_records.txt", fasta_ids(args.retained_fasta))


if __name__ == "__main__":
    main()
