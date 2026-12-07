"""The nine sequence descriptor families used for the 30 comparator models.

Each function takes a list of peptide sequences and returns a float32 matrix
(n_sequences x n_features). Definitions follow the original publications cited
in the manuscript (AAC, DPC, CKSAAP, CTD, GAAC, PAAC, APAAC, QSOrder,
PhysChem). The original benchmark used iFeature 2.0 / Pfeature; these are
independent implementations, so small numerical differences are possible and
the accompanying tests check shapes and closed-form identity relations only.
"""
from __future__ import annotations

import numpy as np

AA = "ACDEFGHIKLMNPQRSTVWY"
IDX = {a: i for i, a in enumerate(AA)}

# ---------------------------------------------------------------- groupings
GAAC_GROUPS = {
    "aliphatic": "GAVLIM",
    "aromatic": "FYW",
    "polar": "STCPNQ",
    "basic": "KRH",
    "acidic": "DE",
}

CTD_CLASSES = {
    "hydrophobicity": ["RKEQN", "GASTPHY", "CLVIMFW"],
    "vdw_volume": ["GASTCPD", "NVEQIL", "MHKFRYW"],
    "polarity": ["LIFWCMV", "PATGS", "HQRKNED"],
}

HYDROPATHY = dict(A=1.8, R=-4.5, N=-3.5, D=-3.5, C=2.5, Q=-3.5, E=-3.5, G=-0.4,
                  H=-3.2, I=4.5, L=3.8, K=-3.9, M=1.9, F=2.8, P=-1.6, S=-0.8,
                  T=-0.7, W=-0.9, Y=-1.3, V=4.2)
HYDROPHILICITY = dict(A=-0.5, R=3.0, N=0.2, D=3.0, C=-1.0, Q=0.2, E=3.0, G=0.0,
                      H=-0.5, I=-1.8, L=-1.8, K=3.0, M=-1.3, F=-2.5, P=0.0,
                      S=0.3, T=-0.4, W=-3.4, Y=-2.3, V=-1.5)
SIDE_CHAIN_MASS = dict(A=15.0, R=101.0, N=58.0, D=59.0, C=47.0, Q=72.0, E=73.0,
                       G=1.0, H=82.0, I=57.0, L=57.0, K=72.0, M=75.0, F=91.0,
                       P=42.0, S=31.0, T=45.0, W=130.0, Y=107.0, V=43.0)

# EMBOSS pKa set used for the isoelectric point
PKA = dict(Cterm=3.6, Nterm=8.6, D=3.9, E=4.1, C=8.5, Y=10.1, H=6.5, K=10.8, R=12.5)
CHARGE = dict(D=-1, E=-1, C=-1, Y=-1, H=0, K=1, R=1)
POSITIVE = set("KRH")


def _clean(seq: str) -> str:
    seq = str(seq).strip().upper()
    return "".join(a if a in IDX else "A" for a in seq)


# ---------------------------------------------------------------- AAC / DPC
def aac(sequences) -> np.ndarray:
    out = np.zeros((len(sequences), 20), dtype=np.float32)
    for r, seq in enumerate(sequences):
        seq = _clean(seq)
        for a in seq:
            out[r, IDX[a]] += 1
        out[r] /= max(len(seq), 1)
    return out


def dpc(sequences) -> np.ndarray:
    out = np.zeros((len(sequences), 400), dtype=np.float32)
    for r, seq in enumerate(sequences):
        seq = _clean(seq)
        if len(seq) < 2:
            continue
        for i in range(len(seq) - 1):
            out[r, IDX[seq[i]] * 20 + IDX[seq[i + 1]]] += 1
        out[r] /= (len(seq) - 1)
    return out


def cksaap(sequences, k: int = 3) -> np.ndarray:
    """Composition of k-space separated amino acid pairs (Chen et al. 2009)."""
    out = np.zeros((len(sequences), 400 * k), dtype=np.float32)
    for r, seq in enumerate(sequences):
        seq = _clean(seq)
        for gap in range(1, k + 1):
            start = (gap - 1) * 400
            n = len(seq) - gap
            if n <= 0:
                continue
            for i in range(n):
                out[r, start + IDX[seq[i]] * 20 + IDX[seq[i + gap]]] += 1
            out[r, start:start + 400] /= n
    return out


# ---------------------------------------------------------------- GAAC
def gaac(sequences) -> np.ndarray:
    """Grouped amino acid composition: 5 fractions + 15 transition rates."""
    groups = list(GAAC_GROUPS.values())
    out = np.zeros((len(sequences), 5 + 5 * (5 - 1)), dtype=np.float32)
    for r, seq in enumerate(sequences):
        seq = _clean(seq)
        member = {a: gi for gi, g in enumerate(groups) for a in g}
        for a in seq:
            out[r, member[a]] += 1
        out[r, :5] /= max(len(seq), 1)
        transition = np.zeros((5, 5), dtype=np.float32)
        for i in range(len(seq) - 1):
            a, b = member[seq[i]], member[seq[i + 1]]
            if a != b:
                transition[a, b] += 1
        total = transition.sum()
        if total:
            pairs = [transition[a, b] / total
                     for a in range(5) for b in range(5) if a != b]
            out[r, 5:] = pairs
    return out


# ---------------------------------------------------------------- CTD
def _distribution(flags, fraction):
    """Position (1-based, scaled) where `fraction` of the class has occurred."""
    total = flags.sum()
    if total == 0:
        return 0.0
    target, seen = total * fraction, 0
    for i, flag in enumerate(flags):
        seen += flag
        if seen >= target:
            return (i + 1) / len(flags)
    return 1.0


def ctd(sequences) -> np.ndarray:
    out = np.zeros((len(sequences), 3 * 11), dtype=np.float32)
    for r, seq in enumerate(sequences):
        seq = _clean(seq)
        col = 0
        for prop, classes in CTD_CLASSES.items():
            labels = np.zeros(len(seq), dtype=np.int8)
            for ci, members in enumerate(classes, start=1):
                for i, a in enumerate(seq):
                    if a in members:
                        labels[i] = ci
            counts = np.array([(labels == c).sum() for c in (1, 2, 3)], dtype=np.float32)
            out[r, col:col + 3] = counts / max(len(seq), 1)
            col += 3
            trans = np.zeros(3, dtype=np.float32)
            for i in range(len(seq) - 1):
                if labels[i] != labels[i + 1]:
                    trans[labels[i] - 1] += 1
            out[r, col:col + 3] = trans / max(len(seq) - 1, 1)
            col += 3
            for f in (0.25, 0.5, 0.75, 1.0):
                out[r, col] = _distribution((labels == 1).astype(np.int8), f)
                col += 1
            out[r, col] = _distribution((labels == 2).astype(np.int8), 1.0)
            col += 1
    return out


# ---------------------------------------------------------------- PAAC / APAAC
def _theta(seq: str, props, lag: int) -> list[float]:
    out = []
    for prop in props:
        total = 0.0
        for j in range(len(seq) - lag):
            total += (prop[seq[j]] - prop[seq[j + lag]]) ** 2
        out.append(total / max(len(seq) - lag, 1))
    return out


def paac(sequences, lam: int = 30, weight: float = 0.05) -> np.ndarray:
    props = [HYDROPATHY, HYDROPHILICITY, SIDE_CHAIN_MASS]
    out = np.zeros((len(sequences), 20 + lam), dtype=np.float32)
    for r, seq in enumerate(sequences):
        seq = _clean(seq)
        comp = np.zeros(20, dtype=np.float32)
        for a in seq:
            comp[IDX[a]] += 1
        comp /= max(len(seq), 1)
        theta = []
        for lag in range(1, lam + 1):
            if len(seq) <= lag:
                theta.append(0.0)
            else:
                theta.append(sum(_theta(seq, props, lag)) / 3)
        denom = 1 + weight * sum(theta)
        out[r, :20] = comp / denom
        out[r, 20:] = np.array(theta, dtype=np.float32) * weight / denom
    return out


def apaac(sequences, lam: int = 30, weight: float = 0.5) -> np.ndarray:
    props = [HYDROPHILICITY, SIDE_CHAIN_MASS]
    out = np.zeros((len(sequences), 20 + 2 * lam), dtype=np.float32)
    for r, seq in enumerate(sequences):
        seq = _clean(seq)
        comp = np.zeros(20, dtype=np.float32)
        for a in seq:
            comp[IDX[a]] += 1
        comp /= max(len(seq), 1)
        theta = []
        for prop in props:
            for lag in range(1, lam + 1):
                theta.append(0.0 if len(seq) <= lag else _theta(seq, [prop], lag)[0])
        denom = 1 + weight * sum(theta)
        out[r, :20] = comp / denom
        out[r, 20:] = np.array(theta, dtype=np.float32) * weight / denom
    return out


def qsorder(sequences, n: int = 30, weight: float = 0.1) -> np.ndarray:
    """Quasi-sequence-order descriptors (Chou 2000)."""
    out = np.zeros((len(sequences), 20 + n), dtype=np.float32)
    for r, seq in enumerate(sequences):
        seq = _clean(seq)
        comp = np.zeros(20, dtype=np.float32)
        for a in seq:
            comp[IDX[a]] += 1
        comp /= max(len(seq), 1)
        tau = []
        for d in range(1, n + 1):
            if d >= 20:                  # no amino-acid pairs remain
                tau.append(0.0)
                continue
            total = 0.0
            for j in range(20 - d):
                total += (comp[j] - comp[j + d]) ** 2
            tau.append(total / (20 - d))
        sq = sum(tau) ** 0.5
        denom = 1 + weight * sq
        out[r, :20] = comp / denom
        out[r, 20:] = np.array(tau[:n], dtype=np.float32) * weight / denom
    return out


# ---------------------------------------------------------------- PhysChem
def _net_charge(seq: str, ph: float = 7.4) -> float:
    charge = 0.0
    for a in seq:
        if a in CHARGE and a != "H":
            charge += CHARGE[a]
        if a in POSITIVE:
            charge += 1
    # N-terminus and C-terminus
    charge += 1 / (1 + 10 ** (ph - PKA["Nterm"]))
    charge -= 1 / (1 + 10 ** (PKA["Cterm"] - ph))
    return charge


def _isoelectric(seq: str) -> float:
    lo, hi = 0.0, 14.0
    for _ in range(60):
        mid = (lo + hi) / 2
        if _net_charge(seq, mid) > 0:
            lo = mid
        else:
            hi = mid
    return round((lo + hi) / 2, 3)


def physchem(sequences) -> np.ndarray:
    cols = ["length", "pI", "net_charge", "GRAVY", "hydrophobic_fraction",
            "polar_fraction", "charged_fraction", "Cys_count"]
    out = np.zeros((len(sequences), len(cols)), dtype=np.float32)
    hydrophobic = set("LIVMFWAC")
    polar = set("STNQY")
    charged = set("DEKRH")
    for r, seq in enumerate(sequences):
        seq = _clean(seq)
        n = max(len(seq), 1)
        out[r] = [len(seq), _isoelectric(seq), round(_net_charge(seq), 3),
                  round(sum(HYDROPATHY[a] for a in seq) / n, 3),
                  sum(a in hydrophobic for a in seq) / n,
                  sum(a in polar for a in seq) / n,
                  sum(a in charged for a in seq) / n,
                  seq.count("C")]
    return out


FEATURES = {
    "AAC": aac,
    "DPC": dpc,
    "CKSAAP": cksaap,
    "CTD": ctd,
    "GAAC": gaac,
    "PAAC": paac,
    "APAAC": apaac,
    "QSOrder": qsorder,
    "PhysChem": physchem,
}

FEATURE_NAMES = {
    "AAC": ["AAC_%s" % a for a in AA],
    "PhysChem": ["length", "pI", "net_charge", "GRAVY", "hydrophobic_fraction",
                 "polar_fraction", "charged_fraction", "Cys_count"],
}


def compute(family: str, sequences) -> np.ndarray:
    return FEATURES[family](list(sequences))


def combine(families, sequences) -> np.ndarray:
    return np.concatenate([compute(f, sequences) for f in families], axis=1)
