# VERIFICATION — numbers measured in this package (2026-12-02, run locally)

Every result below can be reproduced inside this directory; the commands are given in README §3.

## 1. Logic self-check

```
$ python tests/selftest.py
DeepTp reproduction self-test
  PASS  trypsin cleavage / proline exclusion / GluC cleavage / length filter 5-100
  PASS  reference totals / fragment summary / feature dimensions / composition sums
  PASS  physicochemical values / single-residue robustness / released fragments conformance
all checks passed
```

11/11 passing (numpy only).

## 2. The two checkpoints on the legacy test set

| Checkpoint | Partition | n | Stored threshold | Acc | Sn | Sp | MCC | AUC |
|---|---|---|---|---|---|---|---|---|
| `best_model_legacy.pth` | legacy test | 3,933 | **0.5922929048538208** | 0.94915 | 0.93108 | 0.96005 | **0.89161** | 0.98630 |
| `best_model.pth` | legacy test | 3,933 | **0.22696921229362488** | 0.94661 | 0.85878 | 0.99959 | 0.88898 | **0.99810** |

Reproduction command:

```bash
cd deeptp_model
python evaluate.py --data data/Toxin_nonToxin.csv --split data/data_split_legacy.csv \
  --checkpoint models/best_model_legacy.pth --partition test --output ../results/legacy_test.json
```

**Note**: the AUC of 0.99810 for `best_model.pth` matches the AUROC in the repository's `DeepTp_test_predictions.csv` (n = 3,933) exactly, which identifies that prediction file as the output of `best_model.pth` on the legacy test set. That file gives MCC = 0.8699 at a threshold of **0.50** and MCC = 0.8890 at the checkpoint's own threshold of 0.226969 — **same model, same data, a 0.02 difference caused only by the threshold**.

## 3. Relationship to Table S2 of the manuscript (important)

Table S2 is a **different evaluation**: n = 5,244 (1,973 toxic / 3,271 non-toxic), fixed threshold 0.50, 31 models.

Using the 162,564 per-sample predictions in the repository (`all_31models_details.csv`, 31 models x 5,244 peptides) and recomputing at 0.50:

| Model | Recomputed MCC | Table S2 MCC | Difference |
|---|---|---|---|
| DeepTp | 0.932825 | 0.932825 | 0 |
| CKSAAP_SVM | 0.886912 | 0.886912 | 0 |
| DPC_SVM | 0.885805 | 0.885805 | 0 |
| XGBoost | 0.918992 | 0.918992 | 0 |
| **Total** | **30/31 reproduced exactly** | | |

Single exception: `ESM2_t12_SVM` recomputes to 0.740365 versus 0.738480 in Table S2 (difference 0.0019), indicating that this row came from a different ESM-2 embedding or a retrained model.

## 4. The Table S6 problem (confirmed at the code level)

- `TableS6_train_vs_scorp.csv` matches Table S6.xlsx value for value;
- but its `train_MCC` / `train_AUC` columns are identical to the **test** columns of Table S2 for **22 of 23** models, to four decimals;
- the repository contains **no training-set predictions** (`training_history.csv` holds only train_acc and validation_auc for five epochs).

Conclusion: the "Train" column of Table S6 is in fact the held-out test result, and its generalization gap is test minus scorpion (n = 25,588).

## 5. Enzyme digestion conventions (aligned with the pipeline)

The five-enzyme implementation in `pipeline/digest.py` is checked against the five Table S4 fragment counts by the `reference totals` assertion in `tests/test_digest.py`:
Trypsin 250,192 / Chymotrypsin 215,792 / Pepsin 247,108 / LysC 193,813 / GluC 188,945, total **1,095,850**.

`config.yaml` previously contained `expected_merged: 910735`, which is incorrect; it was corrected to `1095850` when this package was assembled.
