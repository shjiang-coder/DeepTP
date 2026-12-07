# DeepTP — organised source code

This directory reorganises the original notebooks and one-off scripts into a reproducible training, evaluation and prediction project. Files in the original directories are never moved or overwritten.

## Conclusion about the existing test set

`new_project/data_split.csv` does define three separately named partitions:

| Partition | Records | Non-toxic (0) | Toxic (1) |
|---|---:|---:|---:|
| train | 18,351 | 11,446 | 6,905 |
| validation | 3,933 | 2,453 | 1,480 |
| test | 3,933 | 2,453 | 1,480 |

The revised training script selects the best epoch and the threshold on the validation partition and evaluates the test partition once; this is more rigorous than the old notebook.

However, the original `Toxin_nonToxin.csv` contains 17 sequences that appear twice with opposite labels. In the current `data_split.csv`, nine of the conflicting sequences straddle two partitions, and six of them appear in both train and test. The test partition therefore exists but still contains exact-sequence leakage and cannot be called a strictly independent test set.

The organised `prepare_split.py` deduplicates at the sequence level and rejects label conflicts by default. If you have decided to drop the conflicting sequences and continue, pass `--conflict-policy drop` explicitly.

## Directory layout

```text
DeepTP_source_clean/
├─ src/deeptp/              # model, encoding, metrics, splitting and runtime utilities
├─ tests/                   # core smoke tests
├─ data/                    # dataset, split files and prediction inputs
├─ models/                  # trained checkpoints
├─ results/                 # metrics, training history and predictions
├─ reports/                 # data audit reports
├─ audit_dataset.py         # check duplicates, conflicts and cross-partition leakage
├─ prepare_split.py         # generate a sequence-level leak-free train/validation/test split
├─ train.py                 # train DeepTP
├─ evaluate.py              # evaluate a checkpoint on a given partition
├─ predict.py               # batch prediction on a FASTA file
└─ requirements.txt
```

## Installation

Python 3.10–3.12 is recommended:

```powershell
cd DeepTp_release_v1\deeptp_model
python -m venv .venv
.\.venv\Scripts\Activate.ps1
python -m pip install -r requirements.txt
```

For GPU support, install the PyTorch build matching your CUDA version as described on the official PyTorch page, then install the remaining dependencies.

## Recommended run order

### 1. Audit the existing data and split

```powershell
python audit_dataset.py `
  --data data\Toxin_nonToxin.csv `
  --split data\data_split_legacy.csv `
  --output-dir reports
```

### 2. Generate a leak-free split

The command below removes label-conflicting sequences and performs a 70%/15%/15% stratified split at the level of unique sequences:

```powershell
python prepare_split.py `
  --data data\Toxin_nonToxin.csv `
  --output data\data_split_clean.csv `
  --conflicts reports\conflicting_sequences_dropped.csv `
  --conflict-policy drop
```

### 3. Training

```powershell
python train.py `
  --data data\Toxin_nonToxin.csv `
  --split data\data_split_clean.csv `
  --output-dir results\clean_run `
  --epochs 50
```

Only the validation partition is used during training, both for model selection and for the Youden J threshold. The test partition is evaluated once, after the model is frozen.

### 4. Standalone evaluation

```powershell
python evaluate.py `
  --data data\Toxin_nonToxin.csv `
  --split data\data_split_clean.csv `
  --checkpoint results\clean_run\best_model.pth `
  --partition test `
  --output results\clean_run\test_metrics.json
```

### 5. Predict on a new FASTA file

```powershell
python predict.py `
  --checkpoint models\best_model_legacy.pth `
  --input data\RA_BA_peptides.fasta `
  --output results\RA_BA_peptides_predictions.tsv
```

## Model architecture

- Input: at most 100 aa; each position is a 20-dimensional amino-acid one-hot vector plus a position encoding and a normalised length, 22 dimensions in total.
- Input adapter: `Conv1d(22, 32, kernel_size=1)`.
- CNN branch: three convolution blocks with 64, 128 and 256 channels.
- RNN branch: two-layer bidirectional GRU with hidden size 64.
- Attention: `Linear(128,64) → Tanh → Linear(64,1)`.
- Fusion classifier: 384 → 256 → 128 → 64 → 2.

## Correspondence with the original files

| Original file | Organised replacement |
|---|---|
| `Toxin_train_V2.ipynb` / `run_deeptp_corrected.py` | `train.py` + `src/deeptp/training.py` |
| `Toxin_prediction_V2.ipynb` / `run_prediction_corrected.py` | `predict.py` + `src/deeptp/inference.py` |
| Random row-wise split | `prepare_split.py`, splitting by unique sequence |
| Duplicated model definition | single source in `src/deeptp/model.py` |
| Duplicated encoding logic | single source in `src/deeptp/data.py` |
| Manual inspection of the test set | `audit_dataset.py`, reports generated automatically |

## Methodological caveats

1. The original `Toxin_train_V2.ipynb` inspected the test set every epoch and saved the model and threshold accordingly, so the legacy test metrics are optimistically biased.
2. The legacy checkpoint corresponds to the old data processing and the old split; after switching to a leak-free split the model must be retrained, and the original test metrics cannot be reused.
3. All input sequences must consist of the 20 standard amino acids and be 5–100 aa long; the organised version rejects illegal characters and over-long sequences by default.
4. `RA_BA_peptides.fasta` contains sequences to be predicted and has no ground-truth labels; it is not a test set and must not be used to measure performance.
