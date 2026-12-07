"""Install or explicitly update the Genbargo revision tested by Chrombase."""

import argparse
import subprocess
from pathlib import Path


def install(root, update):
    revision = (root / "data/genbargo-revision.txt").read_text().strip()
    path = root / "dependencies/genbargo"
    if not path.exists():
        path.parent.mkdir(exist_ok=True)
        subprocess.run(
            [
                "git",
                "clone",
                "--no-checkout",
                "https://github.com/conchoecia/genbargo",
                str(path),
            ],
            check=True,
        )
    else:
        head = subprocess.check_output(
            ["git", "-C", path, "rev-parse", "HEAD"], text=True
        ).strip()
        if head == revision:
            return
        if not update:
            raise SystemExit(
                "Use make update-genbargo to move the existing checkout to the pinned revision"
            )
        if subprocess.check_output(
            ["git", "-C", path, "status", "--porcelain"]
        ).strip():
            raise SystemExit(
                "Genbargo checkout has local changes. Preserve them before updating."
            )
    subprocess.run(["git", "-C", path, "fetch", "origin", revision], check=True)
    subprocess.run(["git", "-C", path, "checkout", "--detach", revision], check=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--update", action="store_true")
    install(Path(__file__).resolve().parents[1], parser.parse_args().update)
