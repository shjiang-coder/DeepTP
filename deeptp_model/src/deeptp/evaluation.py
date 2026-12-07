import json
from pathlib import Path

import numpy as np
import torch
import torch.nn as nn
import torch.nn.functional as F
from torch.utils.data import DataLoader

from .data import ProteinDataset, load_partition
from .inference import load_checkpoint
from .metrics import classification_metrics


def evaluate_checkpoint(data_path, split_path, checkpoint_path, partition, output_path, batch_size=128, device_name="auto"):
    device = torch.device(
        "cuda" if device_name == "auto" and torch.cuda.is_available() else
        "cpu" if device_name == "auto" else device_name
    )
    frame = load_partition(data_path, split_path, partition)
    loader = DataLoader(ProteinDataset(frame), batch_size=batch_size, shuffle=False)
    model, threshold = load_checkpoint(checkpoint_path, device)
    criterion = nn.CrossEntropyLoss()
    labels, probabilities, losses = [], [], []
    with torch.inference_mode():
        for features, target in loader:
            features, target = features.to(device), target.to(device)
            logits = model(features)
            losses.append(float(criterion(logits, target).item()))
            labels.extend(target.cpu().numpy().tolist())
            probabilities.extend(F.softmax(logits, dim=1)[:, 1].cpu().numpy().tolist())
    metrics = classification_metrics(np.asarray(labels), np.asarray(probabilities), threshold)
    report = {"partition": partition, "rows": len(frame), "loss": float(np.mean(losses)), **metrics}
    output_path = Path(output_path)
    output_path.parent.mkdir(parents=True, exist_ok=True)
    output_path.write_text(json.dumps(report, indent=2), encoding="utf-8")
    return report

