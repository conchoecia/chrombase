from contextlib import contextmanager
import gzip
import hashlib
import json
import os
from pathlib import Path
import resource
import shutil
import signal
import subprocess
import sys
import tempfile
import unittest
from unittest.mock import patch
import zipfile

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
import GenDB

ACC = "GCA_999999999.1"
PREFIX = f"ncbi_dataset/data/{ACC}/"
REPORT_NAME = PREFIX + "sequence_report.jsonl"
MEMBER = PREFIX + "fixture_genomic.fna"
RAW = b">chr1 description\r\n" + b"A" * 78 + b"\r\nCCC\r\n>other\r\nGG"
FILTERED = b">chr1 description\n" + b"A" * 78 + b"CC\nC\n"
REPORT = {"assembly_accession": ACC, "genbank_accession": "chr1", "length": 81,
          "chr_name": "1", "role": "assembled-molecule"}


class DownloadIntegrity(unittest.TestCase):
    def setUp(self):
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.tmp = Path(tmp.name)
        self.out = self.tmp / "database"
        self.out.mkdir()
        self.datasets = self.tmp / "datasets"
        self.datasets.write_text(
            f"#!{sys.executable}\n"
            "import sys, shutil\nfrom pathlib import Path\n"
            "base = Path(__file__).resolve().parent\n"
            "if sys.argv[1] == 'summary':\n"
            "    print((base / 'report').read_text(), end='')\n"
            "else:\n"
            "    shutil.copyfile(base / 'package.zip', sys.argv[sys.argv.index('--filename')+1])\n"
            "sys.exit(11 if (base / (sys.argv[1]+'.fail')).exists() else 0)\n"
        )
        self.datasets.chmod(0o755)
        (self.tmp / "report").write_text(json.dumps(REPORT) + "\n")
        self.zip = self.tmp / "package.zip"
        self.fasta = self.out / (ACC + ".chr.fasta.gz")
        self.members()
        env = patch.dict(os.environ, CHROMBASE_MAX_SLEEP="0")
        env.start()
        self.addCleanup(env.stop)

    def members(self, files=None, manifest=None):
        files = {MEMBER: RAW} if files is None else files
        files = files.copy()
        if MEMBER in files and REPORT_NAME not in files:
            report = {"assemblyAccession": ACC, "genbankAccession": "chr1", "length": 81,
                      "chrName": "1", "role": "assembled-molecule"}
            files[REPORT_NAME] = (json.dumps(report) + "\n").encode()
            if manifest is not None:
                manifest += f"\n{hashlib.md5(files[REPORT_NAME]).hexdigest()}  {REPORT_NAME}\n"
        if manifest is None:
            manifest = "".join(f"{hashlib.md5(data).hexdigest()}  {name}\n"
                               for name, data in files.items())
        with zipfile.ZipFile(self.zip, "w", compression=zipfile.ZIP_STORED) as z:
            for name, data in files.items():
                z.writestr(name, data)
            z.writestr("md5sum.txt", manifest)

    def download(self):
        GenDB.download_unzip_genome(ACC, self.out, str(self.datasets))

    def snapshot(self):
        return {f.name: f.read_bytes() for f in self.out.iterdir()}

    def test_compressors_and_wrapping(self):
        for compressor in [None, shutil.which("pigz")]:
            with self.subTest(compressor=compressor), patch.object(shutil, "which", return_value=compressor):
                self.download()
                self.assertEqual(gzip.decompress(self.fasta.read_bytes()), FILTERED)
                self.assertEqual(len(self.snapshot()), 3)

    def test_cds_and_rna_fastas_beside_the_genome_are_ignored(self):
        extras = {PREFIX + "fixture_cds_from_genomic.fna": b">cds\nATG\n",
                  PREFIX + "fixture_rna_from_genomic.fna": b">rna\nAUG\n"}
        self.members({MEMBER: RAW, **extras})
        self.download()
        self.assertEqual(gzip.decompress(self.fasta.read_bytes()), FILTERED)

    def test_failed_downloads_preserve_all_three_files(self):
        self.download()
        original = self.snapshot()
        digest = hashlib.md5(RAW).hexdigest()
        manifest = f"{digest}  {MEMBER}\n"
        cases = [
            ("same-length chromosome substitution", {MEMBER: RAW.replace(b"CCC", b"CGC")}, manifest),
            ("substitution in excluded scaffold", {MEMBER: RAW[:-1] + b"C"}, manifest),
            ("manifest for different path", {MEMBER: RAW}, manifest.replace(PREFIX, "")),
            ("duplicate checksum", {MEMBER: RAW}, manifest * 2),
            ("malformed checksum", {MEMBER: RAW}, manifest.replace(digest, "bad")),
            ("short chromosome", {MEMBER: RAW.replace(b"CCC", b"CC")}, None),
            ("missing chromosome", {MEMBER: b">other\nGG"}, None),
            ("duplicate chromosome", {MEMBER: RAW + b"\n" + RAW}, None),
            ("multiple genomic FASTAs", {MEMBER: RAW, PREFIX + "two_genomic.fna": RAW}, None),
        ]
        for label, files, manifest in cases:
            with self.subTest(label=label):
                self.members(files, manifest)
                with self.assertRaises(ValueError):
                    self.download()
                self.assertEqual(self.snapshot(), original)
        self.members()
        valid = self.zip.read_bytes()
        for broken in [valid[:len(valid)//2], valid.replace(b"CCC\r\n", b"GCC\r\n", 1)]:
            self.zip.write_bytes(broken)
            with self.assertRaises(zipfile.BadZipFile):
                self.download()
            self.assertEqual(self.snapshot(), original)

    def test_incomplete_or_mixed_report_and_failed_cli(self):
        self.download()
        original = self.snapshot()
        flag = self.tmp / "download.fail"
        flag.touch()
        with self.assertRaisesRegex(OSError, "download"):
            self.download()
        flag.unlink()
        # A partial standalone summary followed by a CLI error must also fail.
        (self.tmp / "summary.fail").touch()
        with self.assertRaisesRegex(OSError, "summary"):
            GenDB.download_assembly_scaffold_df(ACC, str(self.datasets))
        report = json.dumps(REPORT) + "\n" + json.dumps(dict(REPORT, assembly_accession="wrong"))
        self.members({MEMBER: RAW, REPORT_NAME: report.encode()})
        with self.assertRaisesRegex(ValueError, "Unexpected assembly"):
            self.download()
        report = (json.dumps(REPORT) + "\n").encode()
        self.members({MEMBER: RAW, REPORT_NAME: report},
                     f"{hashlib.md5(RAW).hexdigest()}  {MEMBER}\n{'0'*32}  {REPORT_NAME}")
        with self.assertRaisesRegex(ValueError, "MD5 mismatch.*sequence_report"):
            self.download()
        self.assertEqual(self.snapshot(), original)

    def test_staged_gzip_readback_and_compressor_failure(self):
        self.download()
        original = self.snapshot()
        verify = GenDB._verify_filtered_gzip
        for bad in (gzip.compress(FILTERED[:-2] + b"G\n"), gzip.compress(FILTERED)[:-3]):
            def damage(path, expected):
                path.write_bytes(bad)
                verify(path, expected)
            with patch.object(GenDB, "_verify_filtered_gzip", side_effect=damage):
                with self.assertRaises((ValueError, EOFError)):
                    self.download()
            self.assertEqual(self.snapshot(), original)
        with patch.object(shutil, "which", return_value="/bin/false"), self.assertRaises(OSError):
            self.download()
        self.assertEqual(self.snapshot(), original)

    def test_kernel_rejects_partial_gzip_write(self):
        writer = GenDB._gzip_writer

        @contextmanager
        def limited_writer(path, threads):
            limit = resource.getrlimit(resource.RLIMIT_FSIZE)
            handler = signal.signal(signal.SIGXFSZ, signal.SIG_IGN)
            try:
                resource.setrlimit(resource.RLIMIT_FSIZE, (16, limit[1]))
                with writer(path, threads) as out:
                    yield out
            finally:
                resource.setrlimit(resource.RLIMIT_FSIZE, limit)
                signal.signal(signal.SIGXFSZ, handler)

        for existing in (False, True):
            if existing:
                self.download()
            original = self.snapshot()
            with patch.object(GenDB, "_gzip_writer", limited_writer), self.assertRaises(OSError):
                self.download()
            self.assertEqual(self.snapshot(), original)

    def test_aliases_cannot_hide_a_missing_or_duplicate_chromosome(self):
        rows = [dict(REPORT, refseq_accession="ref1"),
                dict(REPORT, genbank_accession="chr2", refseq_accession=None, length="2")]
        report = "\n".join(map(json.dumps, rows)).encode()
        raw = RAW.replace(b">chr1", b">ref1") + b"\n>chr2\nTT"
        self.members({MEMBER: raw, REPORT_NAME: report})
        self.download()
        self.assertIn(b">ref1 description\n", gzip.decompress(self.fasta.read_bytes()))
        original = self.snapshot()
        self.members({MEMBER: raw + b"\n" + RAW, REPORT_NAME: report})
        with self.assertRaisesRegex(ValueError, "Duplicate chromosome"):
            self.download()
        self.assertEqual(self.snapshot(), original)

    def test_publish_failure_rolls_back_and_retry_works(self):
        outputs = [self.out / ("file" + str(i)) for i in range(3)]
        stage = self.tmp / "verified"
        stage.mkdir()
        outputs[0].write_bytes(b"original")
        for output in outputs:
            (stage / output.name).write_bytes(b"replacement")
        original = self.snapshot()
        replace = os.replace
        def fail_last(src, dst):
            if dst == outputs[-1]:
                raise OSError("simulated failed rename")
            replace(src, dst)
        with patch.object(os, "replace", side_effect=fail_last), self.assertRaises(OSError):
            GenDB.publish_download(stage, outputs)
        self.assertEqual(self.snapshot(), original)
        GenDB.publish_download(stage, outputs)
        self.assertEqual([f.read_bytes() for f in outputs], [b"replacement"] * 3)

    def test_annotations_are_verified_together(self):
        filenames = [PREFIX + "protein.faa", PREFIX + "genomic.gff"]
        outputs = [self.out / "proteins", self.out / "features"]
        files = dict(zip(filenames, (b">sample\nM\n", b"##gff-version 3\n")))
        self.members(files)
        GenDB.download_annotations(ACC, str(self.datasets), *outputs)
        original = self.snapshot()
        for incomplete in ({filenames[0]: b"new"}, {filenames[0]: b"new", filenames[1]: b""}):
            self.members(incomplete)
            with self.assertRaises(ValueError):
                GenDB.download_annotations(ACC, str(self.datasets), *outputs)
            self.assertEqual(self.snapshot(), original)
        self.members(files, f"{'0' * 32}  {filenames[0]}\n")
        with self.assertRaisesRegex(ValueError, "MD5 mismatch"):
            GenDB.download_annotations(ACC, str(self.datasets), *outputs)
        self.assertEqual(self.snapshot(), original)

    def test_protein_scaffold_lookup(self):
        df = GenDB.pd.DataFrame({"genbank_accession": ["a", "b"], "refseq_accession": ["c", "d"],
                                 "length": [3500, 1700]})
        self.assertEqual(GenDB.shortest_protein_scaffold(df, {"a", "d"}), 1700)
        with self.assertRaisesRegex(ValueError, "missing"):
            GenDB.shortest_protein_scaffold(df, {"a", "missing"})

    @unittest.skipUnless(shutil.which("snakemake"), "requires Snakemake on PATH")
    def test_workflows_preserve_published_files_on_failed_refresh(self):
        repo = self.tmp / "checkout"
        repo.mkdir()
        for name in ("scripts", "src", "dependencies", "data"):
            (repo / name).symlink_to(ROOT / name)
        (repo / "bin").mkdir()
        (repo / "bin/datasets").symlink_to(self.datasets)
        lists = self.tmp / "lists"
        lists.mkdir()
        (self.tmp / "config.yaml").write_text("directory: lists\nLG_db_directories: []\n")
        for kind in ("annotated", "unannotated"):
            listing = lists / f"{kind}_genomes_chr_20261206.tsv"
            listing.write_text(f"Assembly Accession\tAssembly Stats Total Ungapped Length\n{ACC}\t81\n")
            snakefile = repo / f"chrombase_build_db_{kind}_chr.snakefile"
            shutil.copyfile(ROOT / snakefile.name, snakefile)
            folder = Path(f"odp_ncbi_genome_db/output/source_data/{kind}_genomes/{ACC}")
            target = folder / (ACC + ".chr.fasta.gz")
            cmd = ["snakemake", "-s", str(snakefile), "--cores", "1", "--drop-metadata", str(target)]
            env = dict(os.environ, XDG_CACHE_HOME=str(self.tmp / "cache"))
            def run(*args):
                return subprocess.run(cmd + list(args), cwd=self.tmp, env=env, text=True,
                                      stdout=subprocess.PIPE, stderr=subprocess.STDOUT)
            for attempt in ("first", "damaged", "retry"):
                self.members(manifest="0" * 32 + "  " + MEMBER if attempt == "damaged" else None)
                job = run("--force")
                paths = sorted((self.tmp / folder).glob(ACC + ".*"))
                snapshot = {p.name: p.read_bytes() for p in paths}
                if attempt == "damaged":
                    self.assertNotEqual(job.returncode, 0)
                    self.assertIn("MD5 mismatch", job.stdout)
                    self.assertEqual(snapshot, original)
                else:
                    self.assertEqual(job.returncode, 0, job.stdout)
                    self.assertEqual(len(snapshot), 3)
                    self.assertEqual(gzip.decompress((self.tmp / target).read_bytes()), FILTERED)
                    original = snapshot
            dry = run("--dry-run", "--rerun-triggers", "mtime")
            self.assertEqual(dry.returncode, 0, dry.stdout)
            self.assertIn("Nothing to be done", dry.stdout)
