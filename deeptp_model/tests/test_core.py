import numpy as np
import pandas as pd
import torch

from deeptp.data import ProteinDataset, encode_sequence, sequence_error
from deeptp.model import AMPClassifier


def test_encoding_shape_and_values():
    encoded = encode_sequence("ACDEFG")
    assert encoded.shape == (100, 22)
    assert encoded.dtype == np.float32
    assert np.allclose(encoded[:6, :20].sum(axis=1), 1.0)
    assert np.allclose(encoded[6:, :20], 0.0)


def test_invalid_residue_is_rejected():
    assert sequence_error("ACDXFG") is not None


def test_model_output_shape():
    model = AMPClassifier().eval()
    features = torch.from_numpy(np.stack([encode_sequence("ACDEFG"), encode_sequence("KLLKLLK")]))
    with torch.inference_mode():
        logits = model(features)
    assert logits.shape == (2, 2)


def test_dataset_contract():
    dataset = ProteinDataset(pd.DataFrame({"sequence": ["ACDEFG"], "label": [1]}))
    features, label = dataset[0]
    assert features.shape == (100, 22)
    assert int(label) == 1

