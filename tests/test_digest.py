"""Unit tests for the digestion module (run with: pytest -q)."""
from __future__ import annotations

import os
from pathlib import Path

import pytest

from pipeline import digest

ENZYMES = list(digest.ENZYMES)


@pytest.mark.parametrize("enzyme", ENZYMES)
def test_no_cut_before_proline_when_blocked(enzyme):
    rule = digest.ENZYMES[enzyme]
    if not rule["no_cut_before"]:
        pytest.skip("enzyme has no proline exclusion")
    site = rule["sites"][0]
    seq = "AAA" + site + "P" + "AAAAA"
    pieces = digest.digest(seq, enzyme, min_len=1, max_len=100)
    assert len(pieces) == 1, "must not cut before proline: %s" % pieces


def test_trypsin_basic():
    seq = "AAAKSSSCCCRDDDEE"          # K and R are sites
    pieces = digest.digest(seq, "Trypsin", min_len=1, max_len=100)
    assert pieces == ["AAAK", "SSSCCCR", "DDDEE"]


def test_lengc_cuts_only_after_e():
    pieces = digest.digest("AAAESSSSE", "GluC", min_len=1, max_len=100)
    assert pieces == ["AAAE", "SSSSE"]


def test_length_filter():
    seq = "K" + "A" * 3 + "K" + "A" * 120 + "K"
    pieces = digest.digest(seq, "LysC", min_len=5, max_len=100)
    assert all(5 <= len(p) <= 100 for p in pieces)
    assert "AAAA" not in pieces


def test_summary_math():
    frags = [digest.Fragment("p1", "ACDEF", 1, "Trypsin"),
             digest.Fragment("p1", "ACDEFG", 3, "Trypsin")]
    stats = digest.summary(frags)
    assert stats["fragment_count"] == 2
    assert stats["total_residues"] == 11
    assert stats["min_length"] == 5 and stats["max_length"] == 6


def test_reference_counts_are_consistent():
    assert sum(digest.REFERENCE_COUNTS.values()) == digest.REFERENCE_SUM_OF_ENZYMES


@pytest.mark.parametrize("enzyme", ENZYMES)
def test_boundary_conformance_on_released_fragments(enzyme):
    """If the released fragment FASTA is present, every fragment must end at a site."""
    path = Path(os.environ.get("DEEPTP_FRAGMENT_DIR", "data/reference")) / (
        "%s_fragments.fasta" % enzyme)
    if not path.exists():
        pytest.skip("released fragments not present: %s" % path)
    result = digest.boundary_conformance(str(path), enzyme)
    assert result["fraction"] > 0.90, result
