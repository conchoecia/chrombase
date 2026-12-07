"""Install the NCBI CLI or FASTA parser from the repository's reviewed dependency lock."""

import argparse
import hashlib
import json
import os
import platform
import shutil
import ssl
import tempfile
import urllib.request
import zipfile
from pathlib import Path
from urllib.parse import urlsplit

ROOT = Path(__file__).resolve().parents[1]


class HTTPSRedirect(urllib.request.HTTPRedirectHandler):
    def redirect_request(self, req, fp, code, msg, headers, newurl):
        if urlsplit(newurl).scheme != "https":
            raise ValueError("Dependency download redirected outside HTTPS.")
        return super().redirect_request(req, fp, code, msg, headers, newurl)


def download(url, checksum, destination):
    if os.environ.get("NCBI_CLI_SKIP_SSL"):
        raise ValueError(
            "Certificate verification is required. Use SSL_CERT_FILE for a trusted CA bundle."
        )
    if urlsplit(url).scheme != "https":
        raise ValueError("Dependency downloads require HTTPS.")
    context = ssl.create_default_context(cafile=os.environ.get("SSL_CERT_FILE") or None)
    opener = urllib.request.build_opener(
        HTTPSRedirect(), urllib.request.HTTPSHandler(context=context)
    )
    digest = hashlib.sha256()
    with opener.open(url, timeout=90) as response, destination.open("xb") as output:
        for chunk in iter(lambda: response.read(1024 * 1024), b""):
            digest.update(chunk)
            output.write(chunk)
    if digest.hexdigest() != checksum:
        raise ValueError(f"SHA-256 mismatch for {url}")


def install_ncbi(root, lock):
    system = {"linux": "linux", "darwin": "darwin", "windows": "windows"}.get(
        platform.system().lower()
    )
    arch = {
        "x86_64": "amd64",
        "amd64": "amd64",
        "aarch64": "arm64",
        "arm64": "arm64",
        "armv7l": "arm",
        "armv6l": "arm",
    }.get(platform.machine().lower(), platform.machine().lower())
    target = f"{system}-{arch}"
    if target not in lock["packages"]:
        raise ValueError(
            f"No pinned NCBI package for {platform.system()} {platform.machine()}."
        )
    url = f"https://github.com/ncbi/datasets/releases/download/{lock['release']}/{target}.cli.package.zip"
    bindir = root / "bin"
    bindir.mkdir(mode=0o755, exist_ok=True)
    names = [
        tool + (".exe" if system == "windows" else "")
        for tool in ("datasets", "dataformat")
    ]
    with tempfile.TemporaryDirectory(dir=bindir) as tmp:
        stage = Path(tmp)
        archive = stage / "package.zip"
        download(url, lock["packages"][target], archive)
        with zipfile.ZipFile(archive) as package:
            for name in names:
                if (
                    package.namelist().count(name) != 1
                    or not package.getinfo(name).file_size
                ):
                    raise ValueError(
                        f"Expected one nonempty {name} in the pinned NCBI package."
                    )
                with package.open(name) as src, (stage / name).open("xb") as dst:
                    shutil.copyfileobj(src, dst)
                (stage / name).chmod(0o755)
        # Stage both verified executables before replacing either installed version.
        replaced = []
        for name in names:
            path = bindir / name
            if path.exists() or path.is_symlink():
                shutil.copy2(path, stage / (name + ".previous"), follow_symlinks=False)
        try:
            for name in names:
                os.replace(stage / name, bindir / name)
                replaced.append(name)
        except OSError:
            for name in reversed(replaced):
                backup = stage / (name + ".previous")
                if backup.exists() or backup.is_symlink():
                    os.replace(backup, bindir / name)
                else:
                    (bindir / name).unlink()
            raise


def install_tools(component="ncbi", root=ROOT):
    lock = json.loads((root / "data/install-lock.json").read_text())
    if component == "ncbi":
        install_ncbi(root, lock["ncbi"])
    else:
        dependency = lock["fastapy"]
        url = f"https://raw.githubusercontent.com/aziele/fastapy/{dependency['commit']}/fastapy.py"
        dest = root / "dependencies"
        dest.mkdir(mode=0o755, exist_ok=True)
        with tempfile.TemporaryDirectory(dir=dest) as tmp:
            staged = Path(tmp) / "fasta.py"
            download(url, dependency["sha256"], staged)
            staged.chmod(staged.stat().st_mode & 0o644)
            os.replace(staged, dest / "fasta.py")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "component", choices=("ncbi", "fastapy"), default="ncbi", nargs="?"
    )
    args = parser.parse_args()
    try:
        install_tools(args.component)
    except (ValueError, OSError, zipfile.BadZipFile) as exc:
        parser.exit(1, f"Installation failed: {exc}\n")
