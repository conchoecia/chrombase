"""Install or explicitly update the Genbargo revision tested by Chrombase."""

import argparse
import os
import re
import subprocess
import tempfile
from pathlib import Path


def install(root, update):
    revision = (root / "data/genbargo-revision.txt").read_text().strip()
    if not re.fullmatch(r"[0-9a-f]{40}", revision):
        raise ValueError(
            "Expected a full Genbargo commit ID in data/genbargo-revision.txt."
        )
    environment = os.environ.copy()
    if environment.get("GIT_SSL_NO_VERIFY") or environment.get("NCBI_CLI_SKIP_SSL"):
        raise ValueError(
            "Certificate verification is required. Use SSL_CERT_FILE for a trusted CA bundle."
        )
    if environment.get("SSL_CERT_FILE"):
        environment["GIT_SSL_CAINFO"] = environment["SSL_CERT_FILE"]

    source = "https://github.com/conchoecia/genbargo"
    environment["GIT_ALLOW_PROTOCOL"] = "https"

    def git(*args):
        return subprocess.check_output(
            [
                "git",
                "-c",
                f"http.{source}.sslVerify=true",
                "-c",
                "http.followRedirects=false",
                *args,
            ],
            env=environment,
            text=True,
        ).strip()

    path = root / "dependencies/genbargo"
    if not path.exists():
        path.parent.mkdir(mode=0o755, exist_ok=True)
        with tempfile.TemporaryDirectory(dir=path.parent) as tmp:
            stage = Path(tmp) / "genbargo"
            git("clone", "--no-checkout", source, stage)
            git("-C", stage, "checkout", "--detach", revision)
            stage.rename(path)
        return
    if git("-C", path, "status", "--porcelain", "--untracked-files=all"):
        raise SystemExit(
            "Genbargo checkout has local changes. Preserve them before installing or updating."
        )
    if git("-C", path, "rev-parse", "HEAD") == revision:
        return
    if not update:
        raise SystemExit(
            "Use make update-genbargo to move the existing checkout to the pinned revision"
        )
    git("-C", path, "fetch", source, revision)
    git("-C", path, "checkout", "--detach", revision)


if __name__ == "__main__":
    # Git inherits the caller's mask plus a prohibition on shared write access.
    caller_mask = os.umask(0o077)
    os.umask(caller_mask | 0o022)
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--update",
        action="store_true",
        help="move an existing clean checkout to the pinned commit",
    )
    args = parser.parse_args()
    try:
        install(Path(__file__).resolve().parents[1], args.update)
    except (OSError, ValueError, subprocess.CalledProcessError) as exc:
        parser.exit(1, f"Installation failed: {exc}\n")
