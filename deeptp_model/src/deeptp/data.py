from pathlib import Path

import numpy as np
import pandas as pd
import torch
from torch.utils.data import Dataset

from .constants import AMINO_ACIDS, MAX_LENGTH, MIN_LENGTH


def normalize_sequence(sequence: str) -> str:
    return str(sequence).strip().upper()


def sequence_error(
    sequence: str,
    min_length: int = MIN_LENGTH,
    max_length: int = MAX_LENGTH,
) -> str | None:
    sequence = normalize_sequence(sequence)
    if not sequence:
        return "empty sequence"
    invalid = sorted(set(sequence) - set(AMINO_ACIDS))
    if invalid:
        return f"non-standard residue(s): {''.join(invalid)}"
    if not min_length <= len(sequence) <= max_length:
        return f"length {len(sequence)} outside [{min_length}, {max_length}]"
    return None


def encode_sequence(sequence: str, max_length: int = MAX_LENGTH) -> np.ndarray:
    sequence = normalize_sequence(sequence)
    error = sequence_error(sequence, max_length=max_length)
    if error:
        raise ValueError(f"Invalid sequence: {error}")
    one_hot = np.zeros((max_length, 20), dtype=np.float32)
    lookup = {amino: index for index, amino in enumerate(AMINO_ACIDS)}
    for position, amino in enumerate(sequence):
        one_hot[position, lookup[amino]] = 1.0
    positions = (np.arange(max_length, dtype=np.float32) / max_length)[:, None]
    length = np.full((max_length, 1), len(sequence) / max_length, dtype=np.float32)
    return np.concatenate([one_hot, positions, length], axis=1)


def load_labeled_csv(path: str | Path) -> pd.DataFrame:
    frame = pd.read_csv(path, header=None, names=["sequence", "label"])
    frame["sequence"] = frame["sequence"].map(normalize_sequence)
    frame["label"] = pd.to_numeric(frame["label"], errors="raise").astype(int)
    if not frame["label"].isin([0, 1]).all():
        raise ValueError("Labels must be 0 or 1")
    errors = frame["sequence"].map(sequence_error)
    if errors.notna().any():
        examples = frame.loc[errors.notna(), "sequence"].head(5).tolist()
        raise ValueError(f"Invalid sequences: {errors.notna().sum()}; examples={examples}")
    frame.index.name = "row_index"
    return frame


def load_partition(
    data_path: str | Path,
    split_path: str | Path,
    partition: str,
) -> pd.DataFrame:
    data = load_labeled_csv(data_path)
    split = pd.read_csv(split_path)
    required = {"row_index", "split", "label"}
    if not required.issubset(split.columns):
        raise ValueError(f"Split file must contain {sorted(required)}")
    selected = split.loc[split["split"].astype(str).str.lower().eq(partition.lower())].copy()
    if selected.empty:
        raise ValueError(f"No rows for partition: {partition}")
    indices = selected["row_index"].astype(int).to_numpy()
    if indices.min() < 0 or indices.max() >= len(data):
        raise IndexError("Split row_index is outside the dataset")
    frame = data.iloc[indices].copy()
    if not np.array_equal(frame["label"].to_numpy(), selected["label"].astype(int).to_numpy()):
        raise ValueError("Split labels do not match the dataset")
    return frame


class ProteinDataset(Dataset):
    def __init__(self, frame: pd.DataFrame, max_length: int = MAX_LENGTH):
        self.frame = frame.reset_index(drop=True)
        self.max_length = max_length

    def __len__(self) -> int:
        return len(self.frame)

    def __getitem__(self, index: int):
        sequence = self.frame.loc[index, "sequence"]
        label = int(self.frame.loc[index, "label"])
        return torch.from_numpy(encode_sequence(sequence, self.max_length)), torch.tensor(label)

