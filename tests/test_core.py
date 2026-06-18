"""Tests for seqstats.core — values hand-verified."""

import gzip
from pathlib import Path

import pytest

from seqstats.core import SeqStats, parse_fasta, parse_fastq, parse_file


# ---------------------------------------------------------------------------
# SeqStats unit tests
# ---------------------------------------------------------------------------

def test_empty_stats():
    s = SeqStats(name="empty")
    assert s.n_seqs == 0
    assert s.total_bases == 0
    assert s.gc_pct == 0.0
    assert s.mean_len == 0.0
    assert s.min_len == 0
    assert s.max_len == 0
    assert s.n50 == 0
    assert s.n90 == 0


def test_single_sequence():
    s = SeqStats(name="one")
    s.add("ACGTACGTGG")  # 10 bp, GC = C,G,C,G,G,G -> 2 C + 4 G... let's compute
    # A C G T A C G T G G -> C:2, G:4 -> GC = 6
    assert s.n_seqs == 1
    assert s.total_bases == 10
    assert s.gc_count == 6
    assert s.gc_pct == pytest.approx(60.0)
    assert s.mean_len == 10.0
    assert s.min_len == s.max_len == 10
    assert s.n50 == 10
    assert s.n90 == 10


def test_gc_case_insensitive():
    s = SeqStats(name="mixed")
    s.add("acgtACGT")  # a c g t A C G T -> c,g,C,G = 4 GC of 8
    assert s.gc_count == 4
    assert s.gc_pct == pytest.approx(50.0)


def test_n50_n90():
    # lengths 16, 10, 4 ; total = 30
    s = SeqStats(name="n50")
    s.add("G" * 16)
    s.add("G" * 10)
    s.add("G" * 4)
    # N50: sorted desc [16,10,4], half=15 -> 16 reaches 16>=15 -> 16
    assert s.n50 == 16
    # N90: 0.9*30 = 27 -> 16 (16), +10 (26), +4 (30>=27) -> 4
    assert s.n90 == 4


def test_n50_classic_example():
    # Classic: [2,3,4,5,6,7,8,9,10], total=54, half=27
    s = SeqStats(name="classic")
    for n in [2, 3, 4, 5, 6, 7, 8, 9, 10]:
        s.add("A" * n)
    # sorted desc: 10,9,8,7,6... cumsum: 10,19,27 -> 8 reaches 27>=27 -> 8
    assert s.n50 == 8


# ---------------------------------------------------------------------------
# Parser tests
# ---------------------------------------------------------------------------

FASTA_TEXT = ">seq1\nACGTACGTGG\n>seq2\nGGGGCCCCAAAATTTT\n>seq3\nATAT\n"
FASTQ_TEXT = "@read1\nACGTACGTGC\n+\nIIIIIIIIII\n@read2\nGGCCGGCCAA\n+\nIIIIIIIIII\n"


def test_parse_fasta(tmp_path):
    p = tmp_path / "test.fa"
    p.write_text(FASTA_TEXT)
    s = parse_fasta(p)
    assert s.n_seqs == 3
    assert s.total_bases == 30  # 10 + 16 + 4
    assert s.min_len == 4
    assert s.max_len == 16
    assert s.gc_pct == pytest.approx(46.666, abs=0.01)


def test_parse_fasta_multiline(tmp_path):
    # Sequence wrapped across multiple lines must be joined
    p = tmp_path / "wrapped.fa"
    p.write_text(">seq1\nACGT\nACGT\nGG\n")
    s = parse_fasta(p)
    assert s.n_seqs == 1
    assert s.total_bases == 10


def test_parse_fastq(tmp_path):
    p = tmp_path / "test.fq"
    p.write_text(FASTQ_TEXT)
    s = parse_fastq(p)
    assert s.n_seqs == 2
    assert s.total_bases == 20
    assert s.gc_pct == pytest.approx(70.0)


def test_parse_gzipped_fastq(tmp_path):
    p = tmp_path / "test.fq.gz"
    with gzip.open(p, "wt") as fh:
        fh.write(FASTQ_TEXT)
    s = parse_fastq(p)
    assert s.n_seqs == 2
    assert s.total_bases == 20


def test_parse_file_detects_fasta(tmp_path):
    p = tmp_path / "genome.fasta"
    p.write_text(FASTA_TEXT)
    s = parse_file(p)
    assert s.n_seqs == 3


def test_parse_file_detects_fastq_gz(tmp_path):
    p = tmp_path / "reads.fastq.gz"
    with gzip.open(p, "wt") as fh:
        fh.write(FASTQ_TEXT)
    s = parse_file(p)
    assert s.n_seqs == 2


def test_parse_fasta_blank_lines(tmp_path):
    p = tmp_path / "blanks.fa"
    p.write_text(">seq1\nACGT\n\n>seq2\nGGGG\n\n")
    s = parse_fasta(p)
    assert s.n_seqs == 2
    assert s.total_bases == 8
