# DeepTP dataset and test-set audit

- Data rows: 26,217
- Unique sequences: 26,200
- Duplicate rows: 17
- Label-conflicting sequences: 17
- Sequences straddling partitions: 0

## Current split

- train: 18,329
- validation: 3,927
- test: 3,927

## Exact-sequence overlap between partitions

- train–validation: 0 sequences
- train–test: 0 sequences
- validation–test: 0 sequences

## Conclusion

No overlap between train/validation/test is detectable at the level of identical sequences. The source data still contain label-conflicting sequences; if the split files never reference them, the exclusion rule should nevertheless be reported in the Methods.

Per-conflict details: `conflicting_sequences.csv`
