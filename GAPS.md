# GAPS — items still missing that only the authors can supply

This package can already run offline: data audit → digestion → features → training → evaluation → benchmark → tables.
The seven items below **cannot be reconstructed from code**; each one, if absent, will be requested by reviewers.

| # | Missing item | Why it is required | How to supply it | Impact |
|---|---|---|---|---|
| **G1** | **The 12,794-candidate list** | It is the central output of the paper, yet no file in the repository today has 12,794 rows | Export from the screening run as `peptide, protease, parent_protein, DeepTp_score`, save as `data/candidates_12794.csv`, deposit on Zenodo with a DOI | Highest. Without it "12,794 candidates" cannot be checked |
| **G2** | **Per-sample predictions on the training partition** | The "Train MCC/AUC" columns of Table S6 cannot be recomputed; they are currently identical to the Table S2 test values for 22 of 23 models | Use `pipeline/s04_predict.py` to export `predicted_probability` for the training split | High. Otherwise the generalization gap in S6 can only be "test minus scorpion" |
| **G3** | **Split index for the 5,244 test set** | The repository splits are 18,351/3,933/3,933, which does not match the 20,973/5,244 in the text | Provide a `sample_id → train/val/test` mapping, or the generating script plus its seed | High. Determines whether set C can be rebuilt by a third party |
| **G4** | **Provenance of the three thresholds** | 0.226969 / 0.592293 / 0.50 coexist (two come from checkpoints, one from the benchmark) | State where each threshold comes from (validation-set Youden J?) and where it applies | Medium. Annotated in README §5, but author confirmation is still needed |
| **G5** | **Licence decision** | MIT is currently inherited from the original file and needs confirmation | Keep it, or replace it and update `CITATION.cff` | Low, but it affects Zenodo archiving |
| **G6** | **Version locking** | The repository has no commit hash or tag, and `CITATION.cff` has never been released | `git tag v1.0.0`, cite the commit, freeze on Zenodo | Medium |
| **G7** | **Reproducibility of third-party tools** | ToxinPred2/3, AMPlify, ToxPLTC and ESM-2 are not bundled (licensing and size) | Provide their versions, commands and raw output TSVs | Medium. Four of the 30 baselines fall in this category |

## Appendix: what this package already adds relative to GitHub

- `pipeline/`: digestion rules, nine descriptor families, six stage scripts, one-shot runner
- `config/`: `config.yaml` (with the Table S4 acceptance values; `910735` corrected to `1095850`) and `models_31.yaml`
- `tests/`: `selftest.py` (11 checks) plus two pytest modules
- `environment.yml`, `REPRODUCTION.md`, root `CITATION.cff`
- `deeptp_model/models/best_model.pth` (the release checkpoint; GitHub only has the legacy one)
- Root `requirements.txt` now pins `biopython==1.88` (`inference.py` imports `Bio`, which the original pin list omitted)
