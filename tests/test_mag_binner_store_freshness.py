"""Stored binner and CheckM2 results are reused only while their inputs are unchanged.

Full main.nf runs under real Nextflow with stub tools (the fixture of
test_mag_vamb_tax_and_gtdbtk_gate), all sharing one --store_dir:
  unchanged inputs                                 -> stored result reused
  assembly bytes changed, size and mtime kept      -> MetaBAT2 reruns, new bins stored
  depth table changed / --metabat_min_cls changed  -> MetaBAT2 reruns
  inputs changed and then changed back             -> reruns both times
  invalidated twice                                -> latest old result in .stale, earlier one discarded (logged)
  SemiBin2 writes partial bins then fails          -> nothing stored, no store_key.txt
  MetaBAT2 succeeds with zero bins                 -> empty table stored with its key, reused
  -preview, or a run stopped by a preflight error  -> store untouched
  key matches but a named bin's FASTA is missing   -> moved aside as incomplete, reruns
  store without store_key.txt (older or seeded)    -> moved to <store>.stale, reruns
  store seeded as symlinks                         -> links moved aside, their targets untouched
  COMEBin store, no GPU: same BAMs -> reused; BAM changed -> moved aside and skipped
  taxVAMB: SendSketch taxonomy changed -> reruns
  CheckM2: unchanged -> reused; a bin's content changed -> reruns
"""
import os
import sys
import unittest
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import test_mag_vamb_tax_and_gtdbtk_gate as gate  # noqa: E402
from test_mag_vamb_tax_and_gtdbtk_gate import write_executable  # noqa: E402


def same_size_edit(path: Path, old: bytes, new: bytes):
    """Replace bytes in place, keeping the file's size and mtime."""
    assert len(old) == len(new)
    st = path.stat()
    data = path.read_bytes()
    assert old in data
    path.write_bytes(data.replace(old, new, 1))
    os.utime(path, ns=(st.st_atime_ns, st.st_mtime_ns))


class BinnerStoreFreshnessTest(unittest.TestCase):
    def setUp(self):
        self.fx = gate.BinnersOnlyGtdbtkGateTests("test_requested_binners_report_missing_prerequisites")
        self.fx.setUp()
        self.addCleanup(self.fx.tearDown)
        self.d = self.fx.d
        self.store = self.d / "store"
        self.n = 0
        # MetaBAT2 stub: one bin holding the whole assembly, so stored bins show which
        # assembly they came from.
        write_executable(
            self.fx.bin_dir / "metabat2",
            "#!/usr/bin/env bash\nset -euo pipefail\nout=''; asm=''\n"
            "while [[ $# -gt 0 ]]; do\n"
            '  case "$1" in -o) out="$2"; shift 2 ;; -i) asm="$2"; shift 2 ;; *) shift ;; esac\n'
            "done\n"
            'mkdir -p "$(dirname "$out")"\ncat "$asm" > "${out}.1.fa"\n',
        )

    def run_mag(self, *args, binners_only=True):
        self.n += 1
        r = self.fx._run_mag(f"run{self.n}", binners_only, self.store, "--run_gtdbtk", "false", *args)
        log = r.stdout + r.stderr
        self.assertEqual(r.returncode, 0, log)
        return log

    def metabat_state(self, log):
        if "Stored process > BIN_METABAT2" in log:
            return "stored"
        self.assertIn("Submitted process > BIN_METABAT2", log)
        return "ran"

    def stored_bin(self):
        return (self.store / "binning/metabat/bins/metabat_001.fa").read_text()

    def test_unchanged_inputs_reuse_store(self):
        self.assertEqual(self.metabat_state(self.run_mag()), "ran")
        self.assertTrue((self.store / "binning/metabat/store_key.txt").is_file())
        self.assertEqual(self.metabat_state(self.run_mag()), "stored")
        self.assertFalse((self.store / "binning/metabat.stale").exists())

    def test_assembly_bytes_same_size_mtime_rerun(self):
        self.run_mag()
        same_size_edit(self.fx.asm, b">c2\nACGTACGTACGT", b">c2\nTTTTACGTACGT")
        log = self.run_mag()
        self.assertEqual(self.metabat_state(log), "ran")
        self.assertIn("Stored binning/metabat was built from other inputs", log)
        self.assertIn("TTTTACGTACGT", self.stored_bin())
        self.assertNotIn("TTTT", (self.store / "binning/metabat.stale/bins/metabat_001.fa").read_text())
        self.assertEqual(self.metabat_state(self.run_mag()), "stored")

    def test_depth_table_change_reruns(self):
        self.run_mag()
        same_size_edit(self.fx.depths, b"c2\t12\t10.0\t10.0", b"c2\t12\t20.0\t20.0")
        self.assertEqual(self.metabat_state(self.run_mag()), "ran")

    def test_parameter_change_reruns(self):
        self.run_mag()
        self.assertEqual(self.metabat_state(self.run_mag("--metabat_min_cls", "20000")), "ran")
        self.assertEqual(self.metabat_state(self.run_mag("--metabat_min_cls", "20000")), "stored")

    def test_change_and_change_back_reruns_both_times(self):
        original = self.fx.asm.read_bytes()
        self.run_mag()
        same_size_edit(self.fx.asm, b">c2\nACGTACGTACGT", b">c2\nTTTTACGTACGT")
        self.assertEqual(self.metabat_state(self.run_mag()), "ran")
        self.fx.asm.write_bytes(original)
        self.assertEqual(self.metabat_state(self.run_mag()), "ran")
        self.assertNotIn("TTTT", self.stored_bin())

    def test_store_without_key_is_moved_aside(self):
        legacy = self.store / "binning/metabat"
        (legacy / "bins").mkdir(parents=True)
        (legacy / "bins/metabat_001.fa").write_text(">old\nAAAA\n")
        (legacy / "metabat_bins.tsv").write_text("old\tmetabat_001\n")
        log = self.run_mag()
        self.assertIn("Stored binning/metabat has no input key", log)
        self.assertEqual(self.metabat_state(log), "ran")
        self.assertIn(">c1", self.stored_bin())
        self.assertEqual((self.store / "binning/metabat.stale/metabat_bins.tsv").read_text(), "old\tmetabat_001\n")

    def test_second_invalidation_replaces_earlier_stale_copy(self):
        self.run_mag()                                              # result A
        same_size_edit(self.fx.asm, b">c2\nACGTACGTACGT", b">c2\nTTTTACGTACGT")
        log = self.run_mag()                                        # result B; A -> .stale
        self.assertNotIn("Discarding", log)
        stale = self.store / "binning/metabat.stale/bins/metabat_001.fa"
        self.assertNotIn("TTTT", stale.read_text())
        same_size_edit(self.fx.asm, b">c2\nTTTTACGTACGT", b">c2\nGGGGACGTACGT")
        log = self.run_mag()                                        # result C; B -> .stale, A discarded
        self.assertEqual(self.metabat_state(log), "ran")
        self.assertIn(f"Discarding {self.store / 'binning/metabat.stale'}", log)
        self.assertIn("TTTTACGTACGT", stale.read_text())
        self.assertIn("GGGGACGTACGT", self.stored_bin())
        self.assertEqual(sorted(p.name for p in (self.store / "binning").iterdir()),
                         ["metabat", "metabat.stale"])

    def test_failed_binner_with_partial_bins_stores_nothing(self):
        bams = self.d / "bams"
        bams.mkdir()
        (bams / "s.sorted.bam").write_bytes(b"BAM\x01")
        (bams / "s.sorted.bam.bai").touch()
        write_executable(self.fx.bin_dir / "SemiBin2",
                         "#!/bin/sh\nmkdir -p semibin_out/output_bins\n"
                         "printf '>c1\\nACGT\\n' | gzip > semibin_out/output_bins/SemiBin2_0.fa.gz\nexit 3\n")
        log = self.run_mag("--run_semibin", "true", "--bam_dir", str(bams))
        self.assertIn("`BIN_SEMIBIN2 (semibin2)` terminated with an error exit status (3) -- Error is ignored", log)
        semibin = self.store / "binning/semibin"
        self.assertFalse(semibin.exists(), list(semibin.rglob("*")) if semibin.exists() else "")
        self.assertFalse((self.store / "binning/semibin.stale").exists())

    def test_zero_bin_success_is_stored_with_key_and_reused(self):
        write_executable(self.fx.bin_dir / "metabat2",
                         "#!/bin/sh\nwhile [ $# -gt 0 ]; do [ \"$1\" = -o ] && mkdir -p \"$(dirname \"$2\")\"; shift; done\n")
        self.assertEqual(self.metabat_state(self.run_mag()), "ran")
        stored = self.store / "binning/metabat"
        self.assertEqual((stored / "metabat_bins.tsv").read_text(), "")
        self.assertRegex((stored / "store_key.txt").read_text(), r"^[0-9a-f]{64}\n$")
        self.assertEqual(self.metabat_state(self.run_mag()), "stored")
        self.assertFalse((self.store / "binning/metabat.stale").exists())

    def store_snapshot(self):
        return sorted((str(p.relative_to(self.store)), p.read_bytes() if p.is_file() else b"")
                      for p in (self.store / "binning").rglob("*"))

    def test_preview_leaves_store_unchanged(self):
        self.run_mag()
        same_size_edit(self.fx.asm, b">c2\nACGTACGTACGT", b">c2\nTTTTACGTACGT")
        before = self.store_snapshot()
        log = self.run_mag("-preview")
        self.assertNotIn("Submitted process", log)
        self.assertEqual(self.store_snapshot(), before)

    def test_preflight_failure_leaves_store_unchanged(self):
        self.run_mag()
        # A first input change and successful run leave a .stale copy beside the store, so
        # the failures below are checked against both the current store and that copy.
        same_size_edit(self.fx.asm, b">c2\nACGTACGTACGT", b">c2\nTTTTACGTACGT")
        self.assertEqual(self.metabat_state(self.run_mag()), "ran")
        same_size_edit(self.fx.asm, b">c2\nTTTTACGTACGT", b">c2\nGGGGACGTACGT")
        before = self.store_snapshot()
        self.assertTrue(any(name.startswith("binning/metabat.stale") for name, _ in before))
        self.n += 1
        r = self.fx._run_mag(f"run{self.n}", True, self.store, "--run_gtdbtk", "false",
                             "--run_mge_annotate", "true")
        self.assertNotEqual(r.returncode, 0, r.stdout + r.stderr)
        self.assertIn("--run_mge_annotate needs --run_genomad and --genomad_db", r.stdout + r.stderr)
        self.assertEqual(self.store_snapshot(), before)
        # Missing input files are reported by Channel.fromPath only once the dataflow starts;
        # they must also leave the store untouched.
        for flag in ("--tnf", "--assembly", "--depths"):
            self.n += 1
            r = self.fx._run_mag(f"run{self.n}", True, self.store, "--run_gtdbtk", "false",
                                 flag, str(self.d / "no_such_input"))
            self.assertNotEqual(r.returncode, 0, r.stdout + r.stderr)
            self.assertEqual(self.store_snapshot(), before, flag)
        self.assertEqual(self.metabat_state(self.run_mag()), "ran")

    def test_matching_key_with_missing_bin_fasta_is_stale(self):
        self.run_mag()
        tsv = self.store / "binning/metabat/metabat_bins.tsv"
        # Two bins named, only metabat_001.fa present (as after a copy cut short).
        tsv.write_text(tsv.read_text() + "c3\tmetabat_002\n")
        log = self.run_mag()
        self.assertIn("Stored binning/metabat is incomplete", log)
        self.assertEqual(self.metabat_state(log), "ran")
        self.assertNotIn("metabat_002", tsv.read_text())

    def test_symlinked_store_targets_untouched(self):
        results = self.d / "old_results/binning/metabat"
        (results / "bins").mkdir(parents=True)
        (results / "bins/metabat_001.fa").write_text(">old\nAAAA\n")
        (results / "metabat_bins.tsv").write_text("old\tmetabat_001\n")
        seeded = self.store / "binning/metabat"
        seeded.mkdir(parents=True)
        (seeded / "bins").symlink_to(results / "bins", target_is_directory=True)
        (seeded / "metabat_bins.tsv").symlink_to(results / "metabat_bins.tsv")
        self.assertEqual(self.metabat_state(self.run_mag()), "ran")
        # A second mismatch replaces the earlier .stale copy: its links go, the results stay.
        same_size_edit(self.fx.asm, b">c2\nACGTACGTACGT", b">c2\nTTTTACGTACGT")
        self.assertEqual(self.metabat_state(self.run_mag()), "ran")
        self.assertEqual((results / "bins/metabat_001.fa").read_text(), ">old\nAAAA\n")
        self.assertEqual((results / "metabat_bins.tsv").read_text(), "old\tmetabat_001\n")

    def test_comebin_store_reused_without_gpu_only_for_same_bams(self):
        bams = self.d / "bams"
        bams.mkdir()
        (bams / "s.sorted.bam").write_bytes(b"BAM\x01" + b"A" * 64)
        (bams / "s.sorted.bam.bai").touch()
        write_executable(self.fx.bin_dir / "run_comebin.sh",
                         '#!/bin/sh\nmkdir -p comebin_out/comebin_res/comebin_res_bins\n'
                         'printf ">c1\\nACGT\\n" > comebin_out/comebin_res/comebin_res_bins/1.fa\n')
        args = ("--run_comebin", "true", "--bam_dir", str(bams))
        self.assertIn("Submitted process > BIN_COMEBIN", self.run_mag(*args, "--comebin_on_cpu", "true"))
        write_executable(self.fx.bin_dir / "run_comebin.sh", "#!/bin/sh\nexit 91\n")
        self.assertIn("Stored process > BIN_COMEBIN", self.run_mag(*args))
        same_size_edit(bams / "s.sorted.bam", b"AAAA", b"AAAB")
        log = self.run_mag(*args)
        self.assertIn("Stored binning/comebin was built from other inputs", log)
        self.assertIn("COMEBin skipped: no GPU visible", log)
        self.assertNotIn("BIN_COMEBIN", log.replace("COMEBin skipped", ""))

    def test_taxvamb_reruns_when_taxonomy_changes(self):
        # SendSketch's table comes from the store (sendsketch.sh would fail), as in the gate tests.
        write_executable(self.fx.bin_dir / "sendsketch.sh", "#!/bin/sh\nexit 91\n")
        tax = self.store / "taxonomy/sendsketch/sendsketch_contigs.tsv"
        tax.parent.mkdir(parents=True)
        tax.write_text("contig_id\tstatus\tANI\tref_name\tlineage\nc1\tC\t99\tRef\td__Bacteria\n")
        write_executable(self.fx.bin_dir / "vamb",
                         '#!/bin/sh\nmkdir -p vamb_out\n'
                         'printf "clustername\\tcontigname\\n7\\tc2\\n" > vamb_out/vaevae_clusters_unsplit.tsv\n')
        args = ("--run_vamb_tax", "true", "--run_sendsketch", "true", "--sendsketch_address", "unused.invalid")
        self.assertIn("Submitted process > BIN_VAMB_TAX", self.run_mag(*args))
        self.assertIn("Stored process > BIN_VAMB_TAX", self.run_mag(*args))
        same_size_edit(tax, b"d__Bacteria", b"d__Archaeal")
        log = self.run_mag(*args)
        self.assertIn("Stored binning/vamb_tax was built from other inputs", log)
        self.assertIn("Submitted process > BIN_VAMB_TAX", log)

    def test_checkm2_reruns_when_bin_content_changes(self):
        db = self.d / "checkm2_db"
        db.mkdir()
        (db / "uniref100.KO.1.dmnd").write_text("dmnd\n")
        write_executable(
            self.fx.bin_dir / "checkm2",
            "#!/usr/bin/env bash\nset -euo pipefail\nin=''; out=''\n"
            "while [[ $# -gt 0 ]]; do\n"
            '  case "$1" in --input) in="$2"; shift 2 ;; --output-directory) out="$2"; shift 2 ;; *) shift ;; esac\n'
            "done\n"
            'mkdir -p "$out"\nprintf "Name\\tCompleteness\\tContamination\\tSeq\\n" > "$out/quality_report.tsv"\n'
            'for f in "$in"/*.fa; do printf "%s\\t100\\t0\\t%s\\n" "$(basename "$f" .fa)" "$(tail -n1 "$f")"; done'
            ' >> "$out/quality_report.tsv"\n',
        )
        args = ("--checkm2_db", str(db))
        log = self.run_mag(*args, binners_only=False)
        self.assertIn("Submitted process > CHECKM2", log)
        log = self.run_mag(*args, binners_only=False)
        self.assertIn("Stored process > CHECKM2", log)
        same_size_edit(self.fx.asm, b">c2\nACGTACGTACGT", b">c2\nTTTTACGTACGT")
        log = self.run_mag(*args, binners_only=False)
        self.assertIn("Stored binning/checkm2 was built from other inputs", log)
        self.assertIn("Submitted process > CHECKM2", log)
        self.assertIn("TTTTACGTACGT", (self.store / "binning/checkm2/quality_report.tsv").read_text())


if __name__ == "__main__":
    unittest.main()
