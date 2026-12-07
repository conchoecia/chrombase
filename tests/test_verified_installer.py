import hashlib
import io
import json
import os
import subprocess
import sys
import zipfile
from pathlib import Path
from unittest.mock import Mock

import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "scripts"))
import install_genbargo as genbargo
import install_ncbi_cli as installer


def package(members=("datasets", "dataformat")):
    out = io.BytesIO()
    with zipfile.ZipFile(out, "w") as archive:
        for item in members:
            archive.writestr(item, item.encode())
    return out.getvalue()


def setup_install(root, monkeypatch, payload, response):
    lock = {
        "ncbi": {
            "release": "v1",
            "packages": {"linux-amd64": hashlib.sha256(payload).hexdigest()},
        },
        "fastapy": {"commit": "a" * 40, "sha256": hashlib.sha256(payload).hexdigest()},
    }
    (root / "data").mkdir()
    (root / "data/install-lock.json").write_text(json.dumps(lock))
    for directory, names in [
        ("bin", ["datasets", "dataformat"]),
        ("dependencies", ["fasta.py"]),
    ]:
        (root / directory).mkdir()
        for name in names:
            (root / directory / name).write_bytes(b"old")
    monkeypatch.setattr(installer.platform, "system", lambda: "Linux")
    monkeypatch.setattr(installer.platform, "machine", lambda: "x86_64")
    opener = Mock()
    opener.open.return_value = response
    monkeypatch.setattr(installer.urllib.request, "build_opener", lambda *args: opener)


@pytest.mark.parametrize("component", ["ncbi", "fastapy"])
@pytest.mark.parametrize("failure", ["truncated", "disconnected"])
def test_download_failure_preserves_install(tmp_path, monkeypatch, component, failure):
    payload = package()

    class Interrupted(io.BytesIO):
        def read(self, size):
            if self.tell():
                raise ConnectionResetError("connection closed")
            return super().read(5)

    stream = (
        Interrupted(payload) if failure == "disconnected" else io.BytesIO(payload[:-1])
    )
    setup_install(tmp_path, monkeypatch, payload, stream)
    with pytest.raises((ValueError, ConnectionResetError)):
        installer.install_tools(component, tmp_path)
    for rel in ("bin/datasets", "bin/dataformat", "dependencies/fasta.py"):
        assert (tmp_path / rel).read_bytes() == b"old"


def test_incomplete_package_preserves_both_tools(tmp_path, monkeypatch):
    payload = package(["datasets"])
    setup_install(tmp_path, monkeypatch, payload, io.BytesIO(payload))
    with pytest.raises(ValueError, match="dataformat"):
        installer.install_tools("ncbi", tmp_path)
    assert [
        (tmp_path / "bin" / n).read_bytes() for n in ("datasets", "dataformat")
    ] == [b"old", b"old"]


def test_failed_second_replace_restores_pair(tmp_path, monkeypatch):
    payload = package()
    setup_install(tmp_path, monkeypatch, payload, io.BytesIO(payload))
    replace = os.replace

    def fail_second(src, dest):
        if dest.name == "dataformat":
            raise OSError("cannot replace file")
        replace(src, dest)

    monkeypatch.setattr(installer.os, "replace", fail_second)
    with pytest.raises(OSError):
        installer.install_tools("ncbi", tmp_path)
    assert [
        (tmp_path / "bin" / n).read_bytes() for n in ("datasets", "dataformat")
    ] == [b"old", b"old"]


def test_tls_verification_and_ca_bundle(tmp_path, monkeypatch):
    dest = tmp_path / "new"
    monkeypatch.setenv("NCBI_CLI_SKIP_SSL", "1")
    with pytest.raises(ValueError, match="Certificate verification"):
        installer.download("https://example.org", "", dest)
    monkeypatch.delenv("NCBI_CLI_SKIP_SSL")
    monkeypatch.setenv("SSL_CERT_FILE", str(tmp_path / "missing-ca"))
    with pytest.raises(FileNotFoundError):
        installer.download("https://example.org", "", dest)
    for url in ("http://example.org", "file:///package"):
        with pytest.raises(ValueError, match="HTTPS"):
            installer.download(url, "", dest)
        with pytest.raises(ValueError, match="HTTPS"):
            installer.HTTPSRedirect().redirect_request(None, None, 302, "", {}, url)
    assert not dest.exists()


def test_genbargo_rejects_dirty_pinned_checkout(tmp_path):
    path = tmp_path / "dependencies/genbargo"
    path.mkdir(parents=True)
    subprocess.run(["git", "init", "-q", str(path)], check=True)
    source = path / "tool.py"
    source.write_text("pass\n")
    subprocess.run(["git", "-C", str(path), "add", "tool.py"], check=True)
    subprocess.run(
        [
            "git",
            "-C",
            str(path),
            "-c",
            "user.name=test",
            "-c",
            "user.email=test@example.org",
            "-c",
            "commit.gpgSign=false",
            "commit",
            "-qm",
            "fixture",
        ],
        check=True,
    )
    revision = subprocess.check_output(["git", "-C", str(path), "rev-parse", "HEAD"])
    (tmp_path / "data").mkdir()
    (tmp_path / "data/genbargo-revision.txt").write_bytes(revision)
    genbargo.install(tmp_path, update=False)
    source.write_text("pass # local edit\n")
    with pytest.raises(SystemExit, match="local changes"):
        genbargo.install(tmp_path, update=False)
    assert source.read_text() == "pass # local edit\n"
