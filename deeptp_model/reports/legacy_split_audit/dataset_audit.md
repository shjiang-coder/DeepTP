# DeepTP dataset and test-set audit

- Data rows: 26,217
- Unique sequences: 26,200
- Duplicate rows: 17
- Label-conflicting sequences: 17
- Sequences straddling partitions: 9

## Current split

- train: 18,351
- validation: 3,933
- test: 3,933

## Exact-sequence overlap between partitions

- train–validation: 3 sequences
- train–test: 6 sequences
- validation–test: 0 sequences

## Conclusion

The directory does contain a partition named test, but identical sequences straddle partitions and 17 sequences carry conflicting labels, so it cannot be regarded as a leak-free test set. Conflicting sequences should be removed or adjudicated manually, after which the data should be re-split at the level of unique sequences.

Per-conflict details: `conflicting_sequences.csv`
