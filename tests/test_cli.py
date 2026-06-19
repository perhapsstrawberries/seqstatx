"""Tests for the seqstats CLI."""

import subprocess
import sys

import pytest

from seqstats.cli import main

FASTA_TEXT = ">seq1\nACGTACGTGG\n>seq2\nGGGGCCCCAAAATTTT\n>seq3\nATAT\n"


def test_cli_default_output(tmp_path, capsys):
    p = tmp_path / "test.fa"
    p.write_text(FASTA_TEXT)
    main([str(p)])
    out = capsys.readouterr().out
    assert "test.fa" in out
    assert "N50" in out
    assert "gc%" in out


def test_cli_tsv_output(tmp_path, capsys):
    p = tmp_path / "test.fa"
    p.write_text(FASTA_TEXT)
    main(["--tsv", str(p)])
    out = capsys.readouterr().out
    lines = out.strip().split("\n")
    assert lines[0].startswith("file\tseqs")
    # data row has tab-separated fields matching header count
    assert len(lines[1].split("\t")) == len(lines[0].split("\t"))


def test_cli_missing_file_exits(tmp_path):
    with pytest.raises(SystemExit) as exc:
        main([str(tmp_path / "nope.fa")])
    assert exc.value.code == 1


def test_cli_multiple_files(tmp_path, capsys):
    p1 = tmp_path / "a.fa"
    p2 = tmp_path / "b.fa"
    p1.write_text(FASTA_TEXT)
    p2.write_text(FASTA_TEXT)
    main(["--tsv", str(p1), str(p2)])
    out = capsys.readouterr().out
    lines = out.strip().split("\n")
    assert len(lines) == 3  # header + 2 rows


def test_cli_version():
    result = subprocess.run(
        [sys.executable, "-m", "seqstats.cli", "--version"],
        capture_output=True,
        text=True,
    )
    assert "seqstatx" in result.stdout
