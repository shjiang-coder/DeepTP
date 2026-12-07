# DeepTP test-set inspection and source-organisation report

Directory inspected: `E:\...\03.script\DeepTp_New20260925` (original working directory; the parent folder has a Chinese name and is elided here)

## Conclusion

That directory **does contain test-set partition data**, in `new_project/data_split.csv`. The current split is:

| Partition | Records | Label 0 | Label 1 |
|---|---:|---:|---:|
| train | 18,351 | 11,446 | 6,905 |
| validation | 3,933 | 2,453 | 1,480 |
| test | 3,933 | 2,453 | 1,480 |

`new_project/evaluation_metrics.csv` records the following DeepTP test-set results: Accuracy 0.9491, Specificity 0.9600, Sensitivity 0.9311, MCC 0.8916, AUC 0.9863.

That test set nevertheless contains exact-sequence leakage:

- the raw data contain 26,217 rows and 26,200 unique sequences;
- 17 unique sequences carry opposite labels, spanning 34 rows;
- nine conflicting sequences straddle partitions;
- six of them appear in both train and test, and three in both train and validation.

The existing test partition is therefore a genuine held-out partition, but it cannot be called a strictly leak-free independent test set. `RA_BA_peptides.fasta` contains sequences awaiting prediction with no ground-truth labels, so it is not a test set.

## Source organisation completed

New directory: `DeepTP_source_clean`

Main changes:

- model architecture consolidated into `src/deeptp/model.py`;
- sequence validation and 22-dimensional encoding consolidated into `src/deeptp/data.py`;
- independent entry points for training, evaluation and FASTA prediction;
- added an audit of duplicates, label conflicts and cross-partition leakage;
- added a sequence-level split without exact-sequence leakage;
- kept the legacy model, legacy metrics and legacy split for cross-checking;
- created `data_split_clean.csv`: after removing the 34 rows of the 17 label-conflicting sequences, 26,183 unique sequences remain;
- the new split is train 18,329 / validation 3,927 / test 3,927, with no identical sequence shared between partitions.

## Verification status

All smoke tests pass (`tests/test_core.py`), the legacy checkpoint loads, and `evaluate.py` reproduces the recorded legacy metrics (Accuracy 0.9491, MCC 0.8916, AUC 0.9863) on the legacy test partition.
