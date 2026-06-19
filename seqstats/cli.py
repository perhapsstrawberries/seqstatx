"""Command-line interface for seqstats."""

from __future__ import annotations

import argparse
import sys
from pathlib import Path

from seqstats.core import SeqStats, parse_file
from seqstats import __version__

_COLS = ["file", "seqs", "total_bp", "gc%", "mean_len", "min_len", "max_len", "N50", "N90"]
_COL_W = [30, 8, 12, 7, 10, 8, 8, 10, 10]


def _fmt(stats: SeqStats) -> list[str]:
    return [
        stats.name[:29],
        str(stats.n_seqs),
        str(stats.total_bases),
        f"{stats.gc_pct:.2f}",
        f"{stats.mean_len:.1f}",
        str(stats.min_len),
        str(stats.max_len),
        str(stats.n50),
        str(stats.n90),
    ]


def _header() -> str:
    return "  ".join(c.ljust(w) for c, w in zip(_COLS, _COL_W))


def _row(stats: SeqStats) -> str:
    return "  ".join(v.ljust(w) for v, w in zip(_fmt(stats), _COL_W))


def _tsv_header() -> str:
    return "\t".join(_COLS)


def _tsv_row(stats: SeqStats) -> str:
    return "\t".join(_fmt(stats))


def main(argv: list[str] | None = None) -> None:
    parser = argparse.ArgumentParser(
        prog="seqstatx",
        description="Compute sequence statistics for FASTA/FASTQ files.",
        formatter_class=argparse.RawDescriptionHelpFormatter,
        epilog="""examples:
  seqstatx genome.fa
  seqstatx *.fastq.gz
  seqstatx --tsv reads.fq.gz > stats.tsv
  seqstatx --tsv sample1.fa sample2.fa | column -t""",
    )
    parser.add_argument("files", nargs="+", type=Path, metavar="FILE")
    parser.add_argument("--tsv", action="store_true", help="output tab-separated values")
    parser.add_argument("--version", action="version", version=f"seqstatx {__version__}")

    args = parser.parse_args(argv)

    missing = [f for f in args.files if not f.exists()]
    if missing:
        for f in missing:
            print(f"[seqstats] file not found: {f}", file=sys.stderr)
        sys.exit(1)

    if args.tsv:
        print(_tsv_header())
    else:
        print(_header())
        print("-" * sum(_COL_W) + "-" * (2 * (len(_COL_W) - 1)))

    for path in args.files:
        stats = parse_file(path)
        if args.tsv:
            print(_tsv_row(stats))
        else:
            print(_row(stats))


if __name__ == "__main__":
    main()
