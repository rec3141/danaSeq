#!/usr/bin/env python3
"""Write the 3' adapters that remove primer read-through from the other end.

When the amplicon is shorter than the reads, each read runs on through the
opposite primer, the Illumina adapter, the index and into poly-G. The opposite
primer is the first thing the read reaches after the amplicon, so trimming its
reverse complement as a 3' adapter removes the whole tail. R1 ends in the
reverse complement of the reverse primer, and R2 in that of the forward primer.

The tail must go before denoising, not after merging. DADA2 dereplicates whole
reads, so a noisy tail makes nearly every read unique, and the sample collapses
to its few most abundant sequences: 18S V9 (128 bp) on 2x250 reads gave 10-26
ASVs in some samples, and 351 once the tail was trimmed.

Each adapter carries its own minimum overlap. cutadapt's default of 3 bases
would trim a few bases off the end of any read that happens to end in three
bases of the primer, and a read shortened that way is discarded later if it
falls under the truncation length.

Usage:
    readthrough_adapters.py PRIMERS.fa OUT.fa --min-overlap N
"""
import argparse
import sys

COMPLEMENT = str.maketrans("ACGTRYMKSWBDHVNacgtrymkswbdhvn",
                           "TGCAYRKMWSVHDBNtgcayrkmwsvhdbn")


def revcomp(seq: str) -> str:
    return seq.translate(COMPLEMENT)[::-1]


def records(text: str):
    """(name, sequence) per FASTA record; multi-line sequences are joined."""
    name, seq = None, []
    for line in text.splitlines():
        line = line.strip()
        if line.startswith(">"):
            if name is not None:
                yield name, "".join(seq)
            fields = line[1:].split()
            name = fields[0] if fields else "primer"
            seq = []
        elif line and name is not None:
            seq.append(line)
    if name is not None:
        yield name, "".join(seq)


def adapters(text: str, min_overlap: int) -> str:
    out = []
    for name, seq in records(text):
        # A primer file may already carry cutadapt parameters after a ';'.
        seq = seq.split(";")[0].lstrip("^").rstrip("$").upper()
        if not seq:
            continue
        overlap = min(min_overlap, len(seq))
        out.append(f">rc_{name}\n{revcomp(seq)};min_overlap={overlap}\n")
    return "".join(out)


def main(argv=None) -> int:
    p = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    p.add_argument("primers")
    p.add_argument("out")
    p.add_argument("--min-overlap", type=int, default=10)
    args = p.parse_args(argv)
    with open(args.primers) as fh:
        text = fh.read()
    with open(args.out, "w") as fh:
        fh.write(adapters(text, args.min_overlap))
    return 0


if __name__ == "__main__":
    sys.exit(main())
