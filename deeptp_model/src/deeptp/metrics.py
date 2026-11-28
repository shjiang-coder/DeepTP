import numpy as np
from sklearn.metrics import confusion_matrix, matthews_corrcoef, roc_auc_score, roc_curve


def choose_youden_threshold(labels: np.ndarray, probabilities: np.ndarray) -> float:
    false_positive_rate, true_positive_rate, thresholds = roc_curve(labels, probabilities)
    finite = np.isfinite(thresholds)
    if not finite.any():
        return 0.5
    scores = true_positive_rate[finite] - false_positive_rate[finite]
    return float(thresholds[finite][np.argmax(scores)])


def classification_metrics(
    labels: np.ndarray,
    probabilities: np.ndarray,
    threshold: float,
) -> dict[str, float | int]:
    predicted = (probabilities >= threshold).astype(int)
    true_negative, false_positive, false_negative, true_positive = confusion_matrix(
        labels, predicted, labels=[0, 1]
    ).ravel()
    return {
        "Acc": float((true_positive + true_negative) / len(labels)),
        "Sp": float(true_negative / max(1, true_negative + false_positive)),
        "Sn": float(true_positive / max(1, true_positive + false_negative)),
        "MCC": float(matthews_corrcoef(labels, predicted)),
        "AUC": float(roc_auc_score(labels, probabilities)),
        "TP": int(true_positive),
        "TN": int(true_negative),
        "FP": int(false_positive),
        "FN": int(false_negative),
        "Threshold": float(threshold),
    }

