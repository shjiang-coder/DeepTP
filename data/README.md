# data/ - what goes here

This directory only holds **instructions and checksums**; no large binary data
is committed.

```
data/
├── README.md            this file
├── data_manifest.csv    every input file: origin, size, sha256
├── checksums.sha256     `sha256sum -c` compatible
├── raw/                 (git-ignored) put downloaded inputs here
└── reference/           (git-ignored) put released reference tables/fragments here
```

## Inputs that ship with the repository

Inside `deeptp_model/data/` and `deeptp_model/models/`:

| file | rows / size | notes |
|---|---|---|
| `Toxin_nonToxin.csv` | 26,217 peptides | headerless `sequence,label` |
| `data_split_clean.csv` | 26,183 | `row_index,split,label,sequence_hash`; 18,329 / 3,927 / 3,927; 34 sequence-conflicts removed |
| `data_split_legacy.csv` | 26,217 | 18,351 / 3,933 / 3,933; original split, has exact-sequence leakage |
| `best_model_legacy.pth` | 4.6 MB | checkpoint behind the reported metrics |

## Inputs you must obtain yourself

| file | where from | acceptance |
|---|---|---|
| `raw/proteome.faa` | UniProt proteome of *Olivierus martensii* (formerly *Mesobuthus martensii*), 19,355 proteins | `grep -c '>' raw/proteome.faa` = 19355 |
| `reference/*_fragments.fasta` | author-side BIOPEP-UWM run (five files) | counts 250,192 / 215,792 / 247,108 / 193,813 / 188,945 |
| `reference/enzyme_comparison.csv` | same run | equals Table S4 |

Once `reference/` is populated, `tests/selftest.py` additionally checks that the
released fragments end at the expected cleavage sites and `pipeline.s01_digest
--verify` compares a fresh digestion against Table S4.

## Verifying what you already have

```bash
cd code
sha256sum -c data/checksums.sha256      # shipped files
```

The five reference fragment files are listed in `data_manifest.csv` with
`origin = external`; their checksums are recorded so that a re-download can be
compared against the version used in the manuscript.
