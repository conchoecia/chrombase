"""Check indexing and BAM round trips on mapped positions across known boundaries."""

import csv
import subprocess
import sys
import tempfile
from pathlib import Path


def probe(position):
    with tempfile.TemporaryDirectory() as tmp:
        w = Path(tmp)
        # LN is also a signed 32-bit BAM header field. Test it independently
        # from BAI indexing by round-tripping the actual stored position.
        length = max(position, 2000000000)
        sam = f"@HD\tVN:1.6\tSO:coordinate\n@SQ\tSN:x\tLN:{length}\nr\t0\tx\t{position}\t60\t1M\t*\t0\t0\tA\tI\n"
        bam = w / "x.bam"
        write = subprocess.run(
            ["samtools", "view", "-b", "-o", bam],
            input=sam,
            text=True,
            capture_output=True,
            check=False,
        )
        row = [position, write.returncode, "NA", "NA", "NA"]
        if write.returncode == 0:
            read = subprocess.run(
                ["samtools", "view", bam], text=True, capture_output=True, check=False
            )
            if read.returncode == 0 and read.stdout:
                row[2] = read.stdout.split("\t")[3]
            for i, flag in enumerate(["-b", "-c"], 3):
                row[i] = subprocess.run(
                    ["samtools", "index", flag, bam], capture_output=True, check=False
                ).returncode
        return row


if __name__ == "__main__":
    out = csv.writer(sys.stdout, delimiter="\t", lineterminator="\n")
    out.writerow(
        ["position1", "write_exit", "observed_position1", "BAI_exit", "CSI_exit"]
    )
    for pos in (2**29, 2**29 + 1, 2**31 - 1, 2**31, 2**31 + 1):
        out.writerow(probe(pos))
