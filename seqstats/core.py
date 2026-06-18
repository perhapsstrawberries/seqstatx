"""Core sequence statistics logic."""

from __future__ import annotations

import gzip
import sys
from dataclasses import dataclass, field
from pathlib import Path


@dataclass
class SeqStats:
    name: str
    n_seqs: int = 0
    total_bases: int = 0
    gc_count: int = 0
    _lengths: list[int] = field(default_factory=list, repr=False)

    def add(self, seq: str) -> None:
        n = len(seq)
        self.n_seqs += 1
        self.total_bases += n
        self.gc_count += seq.count("G") + seq.count("C") + seq.count("g") + seq.count("c")
        self._lengths.append(n)

    @property
    def gc_pct(self) -> float:
        return 100.0 * self.gc_count / self.total_bases if self.total_bases else 0.0

    @property
    def mean_len(self) -> float:
        return self.total_bases / self.n_seqs if self.n_seqs else 0.0

    @property
    def min_len(self) -> int:
        return min(self._lengths) if self._lengths else 0

    @property
    def max_len(self) -> int:
        return max(self._lengths) if self._lengths else 0

    @property
    def n50(self) -> int:
        if not self._lengths:
            return 0
        sorted_lens = sorted(self._lengths, reverse=True)
        threshold = self.total_bases / 2
        cumsum = 0
        for length in sorted_lens:
            cumsum += length
            if cumsum >= threshold:
                return length
        return 0

    @property
    def n90(self) -> int:
        if not self._lengths:
            return 0
        sorted_lens = sorted(self._lengths, reverse=True)
        threshold = self.total_bases * 0.9
        cumsum = 0
        for length in sorted_lens:
            cumsum += length
            if cumsum >= threshold:
                return length
        return 0


def _open(path: Path):
    """Open plain or gzipped file."""
    if path.suffix in (".gz", ".gzip"):
        return gzip.open(path, "rt")
    return open(path, "r")


def parse_fasta(path: Path) -> SeqStats:
    stats = SeqStats(name=path.name)
    current: list[str] = []

    def flush():
        if current:
            stats.add("".join(current))
            current.clear()

    with _open(path) as fh:
        for line in fh:
            line = line.rstrip()
            if not line:
                continue
            if line.startswith(">"):
                flush()
            else:
                current.append(line)
    flush()
    return stats


def parse_fastq(path: Path) -> SeqStats:
    stats = SeqStats(name=path.name)
    with _open(path) as fh:
        while True:
            header = fh.readline()
            if not header:
                break
            seq = fh.readline().rstrip()
            fh.readline()  # +
            fh.readline()  # quality
            if seq:
                stats.add(seq)
    return stats


def parse_file(path: Path) -> SeqStats:
    """Detect format by extension and parse."""
    name = path.name.lower()
    if any(name.endswith(ext) for ext in (".fa", ".fna", ".fasta", ".fa.gz", ".fna.gz", ".fasta.gz")):
        return parse_fasta(path)
    if any(name.endswith(ext) for ext in (".fq", ".fastq", ".fq.gz", ".fastq.gz")):
        return parse_fastq(path)
    # fallback: try FASTA
    try:
        return parse_fasta(path)
    except Exception:
        print(f"[seqstats] could not detect format for {path.name}", file=sys.stderr)
        sys.exit(1)
