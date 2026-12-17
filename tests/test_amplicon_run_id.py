#!/usr/bin/env python3
"""Regression for runIdFromReads in illumina_amplicon/main.nf.

The sequencing run (instrument:run:flowcell:lane) keys the error-model and
truncation groups. SRA keeps the original Illumina read name in field 2 of the
header; raw bcl2fastq reads carry it as the identifier, with the comment
`1:N:0:<index>` in field 2. That comment must not be taken for a run id: each
index is one sample, so every sample would become a group of its own.

The function is lifted out of main.nf and run in a minimal Nextflow workflow,
as tests/test_live_and_illumina_highs.py does for discoverReads.
"""
import gzip
import os
import re
import shutil
import subprocess
import tempfile
import unittest
from pathlib import Path

REPO_ROOT = Path(__file__).resolve().parents[1]
NXF_PKG = Path("/opt/miniforge3/pkgs/nextflow-25.10.4-h2a3209d_0")


def _java_major(path: Path) -> int:
    m = re.match(r"openjdk-(\d+)", path.parent.name)
    return int(m.group(1)) if m else 0


# Nextflow 25.10 runs on Java 17 to 25; take the newest JDK in that range.
JAVA_PKGS = sorted((p for p in Path("/opt/miniforge3/pkgs").glob("openjdk-*/bin")
                    if 17 <= _java_major(p) <= 25), key=_java_major)

HEADERS = {
    # raw bcl2fastq (NovaSeq), two samples on one lane with different indexes
    "raw_a": "@A01426:955:HJWTHDRX5:2:2101:22471:1329 1:N:0:GTCCTTGA+ACTCTCCA",
    "raw_b": "@A01426:955:HJWTHDRX5:2:2101:6135:1344 1:N:0:AGGTAGGA+ACCGAATG",
    # raw MiSeq, the read name alone
    "raw_miseq": "@M04437:232:000000000-BNWCH:1:1101:16513:1933",
    # SRA with the submitter's original name kept in field 2
    "sra_named": "@SRR38958117.1 M04437:232:000000000-BNWCH:1:1101:16513:1933 length=251",
    # SRA without original names: nothing to recover
    "sra_bare": "@SRR38958117.1 1 length=251",
    # pre-1.8 Illumina names carry no run or flowcell
    "old_illumina": "@HWUSI-EAS100R:6:73:941:1973#0/1",
}

EXPECTED = {
    "raw_a": "A01426_955_HJWTHDRX5_2",
    "raw_b": "A01426_955_HJWTHDRX5_2",
    "raw_miseq": "M04437_232_000000000-BNWCH_1",
    "sra_named": "M04437_232_000000000-BNWCH_1",
    "sra_bare": "null",
    "old_illumina": "null",
}


def _nextflow(dest: Path):
    which = shutil.which("nextflow")
    if which:
        return which
    if not NXF_PKG.exists():
        return None
    dist = NXF_PKG / "share" / "nextflow" / "dist"
    src = (NXF_PKG / "bin" / "nextflow").read_text().splitlines()
    dest.write_text("\n".join(f"NXF_DIST={dist}" if ln.startswith("NXF_DIST=") else ln
                              for ln in src) + "\n")
    dest.chmod(0o755)
    return str(dest)


def _env(nxf_home: Path) -> dict:
    env = dict(os.environ)
    if JAVA_PKGS:
        env["PATH"] = f"{JAVA_PKGS[-1]}:{env.get('PATH', '')}"
        env["JAVA_HOME"] = str(JAVA_PKGS[-1].parent)
    env.update(NXF_HOME=str(nxf_home), NXF_OFFLINE="true", NXF_ANSI_LOG="false",
               NXF_DISABLE_CHECK_LATEST="true")
    return env


class RunIdFromReads(unittest.TestCase):
    def test_run_id_from_raw_and_sra_headers(self):
        nf_text = (REPO_ROOT / "illumina_amplicon" / "main.nf").read_text()
        m = re.search(r"(def runIdFromReads\([^\)]*\)\s*\{.*?^\})", nf_text, flags=re.S | re.M)
        self.assertIsNotNone(m, "runIdFromReads not found in illumina_amplicon/main.nf")

        with tempfile.TemporaryDirectory(prefix="runid-") as tmp:
            root = Path(tmp)
            nf_bin = _nextflow(root / "nextflow")
            if nf_bin is None:
                self.skipTest("nextflow not available")
            for name, header in HEADERS.items():
                with gzip.open(root / f"{name}_R1.fastq.gz", "wt") as gz:
                    gz.write(f"{header}\nACGT\n+\nIIII\n")
            names = ", ".join(f"'{n}'" for n in HEADERS)
            (root / "harness.nf").write_text(
                m.group(1)
                + "\n\nworkflow {\n"
                + f"    for (n in [{names}]) {{\n"
                + f"        def p = java.nio.file.Paths.get('{root}', n + '_R1.fastq.gz')\n"
                + '        println("RUNID " + n + " " + runIdFromReads(p))\n'
                + "    }\n}\n")
            res = subprocess.run([nf_bin, "run", str(root / "harness.nf")], cwd=root,
                                 env=_env(root / "nxf_home"), capture_output=True,
                                 text=True, timeout=120)
            self.assertEqual(res.returncode, 0, res.stdout + "\n" + res.stderr)
            got = dict(line.split()[1:3] for line in res.stdout.splitlines()
                       if line.startswith("RUNID "))
            self.assertEqual(got, EXPECTED)


if __name__ == "__main__":
    unittest.main()
