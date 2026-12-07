"""Compare two Chrombase intake ledgers."""
import argparse
from pathlib import Path
import sys
import pandas as pd
sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))
from cohort import differences

if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for arg in ("old", "new", "output"):
        parser.add_argument(arg)
    args = parser.parse_args()
    frames = [pd.read_csv(path, sep="\t", dtype={"accession":str}) for path in (args.old,args.new)]
    differences(*frames).to_csv(args.output, sep="\t", index=False)
