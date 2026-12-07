import csv
from pathlib import Path

import numpy as np
import torch
import torch.nn.functional as F
from Bio import SeqIO

from .constants import MAX_LENGTH
from .data import encode_sequence, normalize_sequence, sequence_error
from .model import AMPClassifier


def load_checkpoint(checkpoint_path, device):
    checkpoint = torch.load(checkpoint_path, map_location=device, weights_only=False)
    model_config = checkpoint.get("model_config", {})
    model = AMPClassifier(
        input_dim=int(model_config.get("input_dim", 22)),
        num_classes=int(model_config.get("num_classes", 2)),
    ).to(device)
    model.load_state_dict(checkpoint["model_state_dict"])
    model.eval()
    return model, float(checkpoint.get("threshold", 0.5))


def predict_fasta(checkpoint_path, fasta_path, output_path, batch_size=256, device_name="auto"):
    device = torch.device(
        "cuda" if device_name == "auto" and torch.cuda.is_available() else
        "cpu" if device_name == "auto" else device_name
    )
    model, threshold = load_checkpoint(checkpoint_path, device)
    valid_records, rejected_records = [], []
    for record in SeqIO.parse(str(fasta_path), "fasta"):
        sequence = normalize_sequence(record.seq)
        error = sequence_error(sequence)
        if error:
            rejected_records.append((record.id, sequence, error))
        else:
            valid_records.append((record.id, sequence))
    output_rows = []
    for start in range(0, len(valid_records), batch_size):
        batch = valid_records[start : start + batch_size]
        encoded = np.stack([encode_sequence(sequence, MAX_LENGTH) for _, sequence in batch])
        tensor = torch.from_numpy(encoded).to(device)
        with torch.inference_mode():
            probabilities = F.softmax(model(tensor), dim=1)[:, 1].cpu().numpy()
        for (sequence_id, sequence), probability in zip(batch, probabilities):
            output_rows.append(
                {
                    "id": sequence_id,
                    "prediction": int(probability >= threshold),
                    "toxin_probability": float(probability),
                    "threshold": threshold,
                    "sequence": sequence,
                }
            )
    output_path = Path(output_path)
    output_path.parent.mkdir(parents=True, exist_ok=True)
    with output_path.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=["id", "prediction", "toxin_probability", "threshold", "sequence"], delimiter="\t")
        writer.writeheader()
        writer.writerows(output_rows)
    rejected_path = output_path.with_name(output_path.stem + "_rejected.tsv")
    with rejected_path.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.writer(handle, delimiter="\t")
        writer.writerow(["id", "sequence", "reason"])
        writer.writerows(rejected_records)
    return len(output_rows), len(rejected_records), threshold

