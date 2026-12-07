"""Dependency-free self test: python tests/selftest.py

Runs the core assertions of the pytest suite without requiring pytest, so the
repository can be smoke-tested on a bare interpreter that only has numpy.
"""
from __future__ import annotations

import os
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

from pipeline import digest, features                    # noqa: E402

FAILED = []


def check(name, fn):
    try:
        fn()
        print("  PASS  %s" % name)
    except AssertionError as exc:
        FAILED.append((name, str(exc)))
        print("  FAIL  %s -> %s" % (name, exc))


def t_trypsin():
    assert digest.digest("AAAKSSSCCCRDDDEE", "Trypsin", 1, 100) == \
        ["AAAK", "SSSCCCR", "DDDEE"]


def t_proline_block():
    assert digest.digest("AAAKPAAAAAA", "Trypsin", 1, 100) == ["AAAKPAAAAAA"]


def t_gluc():
    assert digest.digest("AAAESSSSE", "GluC", 1, 100) == ["AAAE", "SSSSE"]


def t_length_filter():
    pieces = digest.digest("K" + "A" * 3 + "K" + "A" * 120 + "K", "LysC", 5, 100)
    assert all(5 <= len(p) <= 100 for p in pieces)


def t_reference_sum():
    assert sum(digest.REFERENCE_COUNTS.values()) == digest.REFERENCE_SUM_OF_ENZYMES


def t_summary():
    frags = [digest.Fragment("p", "ACDEF", 1, "Trypsin"),
             digest.Fragment("p", "ACDEFG", 3, "Trypsin")]
    s = digest.summary(frags)
    assert s["fragment_count"] == 2 and s["total_residues"] == 11


def t_feature_dims():
    expected = {"AAC": 20, "DPC": 400, "CKSAAP": 1200, "CTD": 33, "GAAC": 25,
                "PAAC": 50, "APAAC": 80, "QSOrder": 50, "PhysChem": 8}
    seqs = ["ACDEFGHIKL", "MNPQRSTVWY", "GGGCCCAAAL", "KRKRKRKRKR"]
    for family, dim in expected.items():
        X = features.compute(family, seqs)
        assert X.shape == (4, dim), (family, X.shape)
        assert np.isfinite(X).all(), family


def t_composition_sums():
    seqs = ["ACDEFGHIKL", "MNPQRSTVWY"]
    assert np.allclose(features.aac(seqs).sum(axis=1), 1.0, atol=1e-5)
    assert np.allclose(features.dpc(seqs).sum(axis=1), 1.0, atol=1e-5)
    assert np.allclose(features.gaac(seqs)[:, :5].sum(axis=1), 1.0, atol=1e-5)


def t_physchem():
    X = features.physchem(["AAAAA", "CCCCC", "KKKKK", "EEEEE"])
    assert X[0, 0] == 5 and X[1, 7] == 5          # length, Cys count
    assert X[2, 2] > 0 > X[3, 2]                  # net charge K+ vs E-


def t_short_sequences():
    for family in features.FEATURES:
        X = features.compute(family, ["A", "K", "AC"])
        assert X.shape[0] == 3 and np.isfinite(X).all(), family


def t_boundary_if_available():
    base = Path(os.environ.get("DEEPTP_FRAGMENT_DIR", "data/reference"))
    checked = 0
    for enzyme in digest.ENZYMES:
        path = base / ("%s_fragments.fasta" % enzyme)
        if not path.exists():
            continue
        res = digest.boundary_conformance(str(path), enzyme)
        assert res["fraction"] > 0.90, res
        checked += 1
    if checked:
        print("        (%d reference FASTA files verified)" % checked)


def main():
    print("DeepTp reproduction self-test")
    for name, fn in [
        ("trypsin cleavage", t_trypsin),
        ("proline exclusion", t_proline_block),
        ("GluC cleavage", t_gluc),
        ("length filter 5-100", t_length_filter),
        ("reference totals", t_reference_sum),
        ("fragment summary", t_summary),
        ("feature dimensions", t_feature_dims),
        ("composition sums", t_composition_sums),
        ("physicochemical values", t_physchem),
        ("single-residue robustness", t_short_sequences),
        ("released fragments conformance", t_boundary_if_available),
    ]:
        check(name, fn)

    print()
    if FAILED:
        print("%d check(s) failed" % len(FAILED))
        return 1
    print("all checks passed")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
