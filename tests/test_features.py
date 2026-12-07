"""Unit tests for the descriptor families."""
from __future__ import annotations

import numpy as np
import pytest

from pipeline import features

SEQS = ["ACDEFGHIKL", "MNPQRSTVWY", "GGGCCCAAAL", "KRKRKRKRKR"]

EXPECTED_DIM = {
    "AAC": 20, "DPC": 400, "CKSAAP": 1200, "CTD": 33, "GAAC": 25,
    "PAAC": 50, "APAAC": 80, "QSOrder": 50, "PhysChem": 8,
}


@pytest.mark.parametrize("family,dim", EXPECTED_DIM.items())
def test_shape(family, dim):
    X = features.compute(family, SEQS)
    assert X.shape == (len(SEQS), dim), (family, X.shape)
    assert np.isfinite(X).all()


def test_aac_sums_to_one():
    X = features.aac(SEQS)
    assert np.allclose(X.sum(axis=1), 1.0, atol=1e-5)


def test_dpc_sums_to_one():
    X = features.dpc(SEQS)
    assert np.allclose(X.sum(axis=1), 1.0, atol=1e-5)


def test_gaac_composition_block_sums_to_one():
    X = features.gaac(SEQS)
    assert np.allclose(X[:, :5].sum(axis=1), 1.0, atol=1e-5)


def test_physchem_known_values():
    X = features.physchem(["AAAAA", "CCCCC", "KKKKK", "EEEEE"])
    assert X[0, 0] == 5 and X[1, 0] == 5          # length
    assert X[1, 7] == 5                            # Cys count
    assert X[2, 2] > 0 > X[3, 2]                   # Lys+ vs Glu- net charge


def test_single_residue_sequences_do_not_crash():
    for family in features.FEATURES:
        X = features.compute(family, ["A", "K", "AC"])
        assert X.shape[0] == 3
        assert np.isfinite(X).all(), family


def test_combine_concatenates():
    X = features.combine(["AAC", "PhysChem"], SEQS)
    assert X.shape == (len(SEQS), 28)
