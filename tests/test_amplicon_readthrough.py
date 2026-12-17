#!/usr/bin/env python3
"""Regressions for primer read-through in illumina_amplicon.

When the amplicon is shorter than the reads (18S V9, ~128 bp, on 2x250), each
read runs on through the opposite primer, the adapter, the index and poly-G.
REMOVE_PRIMERS trims that tail with a second cutadapt pass whose adapters come
from bin/readthrough_adapters.py, and AUTO_TRIM leaves an end untruncated when
most of its reads were trimmed that way (bin/auto_trim.py).

Needs numpy; the cutadapt test is skipped when cutadapt is not on PATH.
"""
import gzip
import random
import shutil
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path

BIN = Path(__file__).resolve().parents[1] / "illumina_amplicon/bin"
sys.path.insert(0, str(BIN))

import auto_trim  # noqa: E402
import readthrough_adapters as rta  # noqa: E402

FWD = "GTACACACCGCCCGTC"            # Euk1391F
REV = "TGATCCTTCTGCAGGTTCACCTAC"    # EukBr
ADAPTER = "AGATCGGAAGAGCACACGTCTGAACTCCAGTCAC"


def write_fastq(path, seqs):
    with gzip.open(path, "wt") as fh:
        for i, s in enumerate(seqs):
            fh.write(f"@r{i}\n{s}\n+\n{'F' * len(s)}\n")


def read_fastq(path):
    with gzip.open(path, "rt") as fh:
        lines = fh.read().splitlines()
    return lines[1::4]


class ReadthroughAdapters(unittest.TestCase):
    def test_reverse_complement_with_iupac(self):
        self.assertEqual(rta.revcomp("ACGTRYKMBDHVN"), "NBDHVKMRYACGT")

    def test_adapter_per_primer_with_capped_overlap(self):
        text = f">EukBr\n{REV}\n>short\nACGTACG\n"
        out = rta.adapters(text, 10)
        self.assertEqual(out, (f">rc_EukBr\n{rta.revcomp(REV)};min_overlap=10\n"
                               ">rc_short\nCGTACGT;min_overlap=7\n"))

    def test_existing_parameters_and_anchors_are_dropped(self):
        out = rta.adapters(">p\n^ACGTAC;min_overlap=3\n", 10)
        self.assertEqual(out, ">rc_p\nGTACGT;min_overlap=6\n")

    def test_empty_file_gives_no_adapters(self):
        self.assertEqual(rta.adapters("", 10), "")


@unittest.skipUnless(shutil.which("cutadapt"), "cutadapt not on PATH")
class CutadaptThreePrimePass(unittest.TestCase):
    """The second pass as REMOVE_PRIMERS runs it, on reads already 5'-trimmed."""

    def run_pass(self, r1s, r2s, tmp):
        tmp = Path(tmp)
        (tmp / "fwd.fa").write_text(f">Euk1391F\n{FWD}\n")
        (tmp / "rev.fa").write_text(f">EukBr\n{REV}\n")
        for src, dst in (("rev.fa", "r1_3prime.fa"), ("fwd.fa", "r2_3prime.fa")):
            subprocess.run([sys.executable, str(BIN / "readthrough_adapters.py"),
                            str(tmp / src), str(tmp / dst), "--min-overlap", "10"],
                           check=True)
        write_fastq(tmp / "in_R1.fq.gz", r1s)
        write_fastq(tmp / "in_R2.fq.gz", r2s)
        subprocess.run(["cutadapt", "-a", f"file:{tmp / 'r1_3prime.fa'}",
                        "-A", f"file:{tmp / 'r2_3prime.fa'}", "--minimum-length", "1",
                        "-e", "0.12", "-o", str(tmp / "out_R1.fq.gz"),
                        "-p", str(tmp / "out_R2.fq.gz"),
                        str(tmp / "in_R1.fq.gz"), str(tmp / "in_R2.fq.gz")],
                       check=True, capture_output=True)
        return read_fastq(tmp / "out_R1.fq.gz"), read_fastq(tmp / "out_R2.fq.gz")

    def test_read_through_is_cut_at_the_opposite_primer(self):
        random.seed(1)
        amplicon = "".join(random.choice("ACGT") for _ in range(128))
        tail = "GGGGGGGGGGGGGGGGGGGGGGGGGGGGGG"
        r1 = amplicon + rta.revcomp(REV) + ADAPTER + tail
        r2 = rta.revcomp(amplicon) + rta.revcomp(FWD) + ADAPTER + tail
        with tempfile.TemporaryDirectory() as tmp:
            o1, o2 = self.run_pass([r1[:226]], [r2[:226]], tmp)
        self.assertEqual(o1, [amplicon])
        self.assertEqual(o2, [rta.revcomp(amplicon)])

    def test_reads_that_stop_inside_the_amplicon_are_untouched(self):
        # A 253 bp amplicon on 2x250: the read never reaches the other primer.
        # Its last bases happen to match the start of the primer's reverse
        # complement, which cutadapt's default 3-base overlap would clip.
        random.seed(2)
        body = "".join(random.choice("ACGT") for _ in range(220))
        r1 = body + rta.revcomp(REV)[:5]
        r2 = body[::-1] + rta.revcomp(FWD)[:5]
        with tempfile.TemporaryDirectory() as tmp:
            o1, o2 = self.run_pass([r1], [r2], tmp)
        self.assertEqual(o1, [r1])
        self.assertEqual(o2, [r2])

    def test_primer_dimers_are_dropped_not_left_empty(self):
        r1 = rta.revcomp(REV) + ADAPTER
        r2 = rta.revcomp(FWD) + ADAPTER
        with tempfile.TemporaryDirectory() as tmp:
            o1, o2 = self.run_pass([r1], [r2], tmp)
        self.assertEqual((o1, o2), ([], []))


class AutoTrimReadthrough(unittest.TestCase):
    """An end whose reads were mostly trimmed at the primer is not truncated."""

    def library(self, tmp):
        random.seed(3)
        # Ragged amplicon-length reads, as the 3' pass leaves them.
        lengths = [random.choice([103, 105, 125, 128, 132]) for _ in range(400)]
        seqs = ["".join(random.choice("ACGT") for _ in range(n)) for n in lengths]
        write_fastq(Path(tmp) / "s_R1.fastq.gz", seqs)
        write_fastq(Path(tmp) / "s_R2.fastq.gz", seqs)

    def test_read_through_ends_are_not_truncated(self):
        with tempfile.TemporaryDirectory() as tmp:
            self.library(tmp)
            r = auto_trim.auto_trim(tmp, readthrough_fwd=0.996, readthrough_rev=0.989)
        self.assertEqual((r["trunc_len_fwd"], r["trunc_len_rev"]), (0, 0))

    def test_each_end_is_decided_on_its_own(self):
        with tempfile.TemporaryDirectory() as tmp:
            self.library(tmp)
            r = auto_trim.auto_trim(tmp, readthrough_fwd=0.02, readthrough_rev=0.99)
        self.assertGreater(r["trunc_len_fwd"], 0)
        self.assertEqual(r["trunc_len_rev"], 0)

    def test_unknown_read_through_keeps_quality_truncation(self):
        with tempfile.TemporaryDirectory() as tmp:
            self.library(tmp)
            r = auto_trim.auto_trim(tmp)
        self.assertGreater(r["trunc_len_fwd"], 0)
        self.assertGreater(r["trunc_len_rev"], 0)


if __name__ == "__main__":
    unittest.main()
