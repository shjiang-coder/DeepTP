import json
from pathlib import Path

import numpy as np
import pandas as pd
import torch
import torch.nn as nn
import torch.nn.functional as F
from sklearn.utils.class_weight import compute_class_weight
from torch.utils.data import DataLoader

from .constants import DEFAULT_SEED, INPUT_DIM, MAX_LENGTH, NUM_CLASSES
from .data import ProteinDataset, load_partition
from .metrics import choose_youden_threshold, classification_metrics
from .model import AMPClassifier
from .reproducibility import seed_everything


def evaluate_probabilities(model, loader, criterion, device):
    model.eval()
    labels, probabilities, losses = [], [], []
    with torch.inference_mode():
        for features, target in loader:
            features, target = features.to(device), target.to(device)
            logits = model(features)
            losses.append(float(criterion(logits, target).item()))
            labels.extend(target.cpu().numpy().tolist())
            probabilities.extend(F.softmax(logits, dim=1)[:, 1].cpu().numpy().tolist())
    return np.asarray(labels), np.asarray(probabilities), float(np.mean(losses))


def run_training(
    data_path,
    split_path,
    output_dir,
    epochs=50,
    batch_size=64,
    learning_rate=5e-4,
    seed=DEFAULT_SEED,
    num_workers=0,
    device_name="auto",
):
    seed_everything(seed)
    output_dir = Path(output_dir)
    output_dir.mkdir(parents=True, exist_ok=True)
    frames = {
        name: load_partition(data_path, split_path, name.lower())
        for name in ("Train", "Validation", "Test")
    }
    loaders = {
        name: DataLoader(
            ProteinDataset(frame),
            batch_size=batch_size,
            shuffle=name == "Train",
            num_workers=num_workers,
        )
        for name, frame in frames.items()
    }
    if device_name == "auto":
        device = torch.device("cuda" if torch.cuda.is_available() else "cpu")
    else:
        device = torch.device(device_name)
    model = AMPClassifier().to(device)
    class_weights = compute_class_weight(
        class_weight="balanced",
        classes=np.array([0, 1]),
        y=frames["Train"]["label"],
    )
    criterion = nn.CrossEntropyLoss(
        weight=torch.tensor(class_weights, dtype=torch.float32, device=device)
    )
    optimizer = torch.optim.AdamW(model.parameters(), lr=learning_rate, weight_decay=1e-4)
    scheduler = torch.optim.lr_scheduler.CosineAnnealingWarmRestarts(
        optimizer, T_0=10, eta_min=1e-6
    )
    history = []
    best_validation_auc = -1.0
    checkpoint_path = output_dir / "best_model.pth"
    for epoch in range(1, epochs + 1):
        model.train()
        losses, correct, seen = [], 0, 0
        for features, target in loaders["Train"]:
            features, target = features.to(device), target.to(device)
            optimizer.zero_grad(set_to_none=True)
            logits = model(features)
            loss = criterion(logits, target)
            loss.backward()
            nn.utils.clip_grad_norm_(model.parameters(), max_norm=0.5)
            optimizer.step()
            losses.append(float(loss.item()))
            correct += int((logits.argmax(dim=1) == target).sum().item())
            seen += len(target)
        validation_labels, validation_probs, validation_loss = evaluate_probabilities(
            model, loaders["Validation"], criterion, device
        )
        validation_metrics = classification_metrics(
            validation_labels, validation_probs, threshold=0.5
        )
        row = {
            "epoch": epoch,
            "train_loss": float(np.mean(losses)),
            "train_acc": correct / seen,
            "validation_loss": validation_loss,
            "validation_auc": validation_metrics["AUC"],
        }
        history.append(row)
        if validation_metrics["AUC"] > best_validation_auc:
            best_validation_auc = validation_metrics["AUC"]
            threshold = choose_youden_threshold(validation_labels, validation_probs)
            torch.save(
                {
                    "format_version": 1,
                    "model_state_dict": model.state_dict(),
                    "optimizer_state_dict": optimizer.state_dict(),
                    "best_epoch": epoch,
                    "validation_auc": best_validation_auc,
                    "threshold": threshold,
                    "seed": seed,
                    "model_config": {
                        "input_dim": INPUT_DIM,
                        "num_classes": NUM_CLASSES,
                        "max_length": MAX_LENGTH,
                    },
                },
                checkpoint_path,
            )
        scheduler.step()
        print(json.dumps(row), flush=True)
    pd.DataFrame(history).to_csv(output_dir / "training_history.csv", index=False)
    checkpoint = torch.load(checkpoint_path, map_location=device, weights_only=False)
    model.load_state_dict(checkpoint["model_state_dict"])
    threshold = float(checkpoint["threshold"])
    metric_rows = []
    prediction_rows = []
    for name in ("Train", "Validation", "Test"):
        labels, probabilities, loss = evaluate_probabilities(model, loaders[name], criterion, device)
        metric_rows.append(
            {"Dataset": name, "Loss": loss, **classification_metrics(labels, probabilities, threshold)}
        )
        if name == "Test":
            for row_index, label, probability in zip(
                frames[name].index, labels, probabilities
            ):
                prediction_rows.append(
                    {
                        "row_index": int(row_index),
                        "label": int(label),
                        "probability": float(probability),
                        "prediction": int(probability >= threshold),
                    }
                )
    pd.DataFrame(metric_rows).to_csv(output_dir / "evaluation_metrics.csv", index=False)
    pd.DataFrame(prediction_rows).to_csv(output_dir / "test_predictions.csv", index=False)
    run_config = {
        "data": str(Path(data_path).resolve()),
        "split": str(Path(split_path).resolve()),
        "epochs": epochs,
        "batch_size": batch_size,
        "learning_rate": learning_rate,
        "seed": seed,
        "device": str(device),
    }
    (output_dir / "run_config.json").write_text(
        json.dumps(run_config, indent=2), encoding="utf-8"
    )
    return metric_rows

