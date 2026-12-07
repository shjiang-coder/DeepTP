# DeepTp release — common commands
PY ?= python
N ?= 1

.PHONY: help install test eval eval-best bench features digest clean

help:
	@echo "make install    install dependencies (pip install -r requirements.txt)"
	@echo "make test       11 logic self-checks (numpy only)"
	@echo "make eval       reproduce the legacy test-set result (best_model_legacy.pth, MCC 0.8916)"
	@echo "make eval-best  same data with the release checkpoint (best_model.pth, AUC 0.9981)"
	@echo "make features   build the nine descriptor matrices"
	@echo "make bench      30 feature-classifier baselines -> six-metric table"
	@echo "make digest     virtual digestion (requires data/raw/proteome.faa)"

install:
	$(PY) -m pip install -r requirements.txt

test:
	$(PY) tests/selftest.py
	-$(PY) -m pytest -q tests

eval:
	cd deeptp_model && $(PY) evaluate.py \
	  --data data/Toxin_nonToxin.csv --split data/data_split_legacy.csv \
	  --checkpoint models/best_model_legacy.pth --partition test \
	  --output ../results/legacy_test.json

eval-best:
	cd deeptp_model && $(PY) evaluate.py \
	  --data data/Toxin_nonToxin.csv --split data/data_split_legacy.csv \
	  --checkpoint models/best_model.pth --partition test \
	  --output ../results/bestmodel_legacy_split.json

features:
	$(PY) -m pipeline.run_all --stage features

bench:
	$(PY) -m pipeline.run_all --stage benchmark

digest:
	$(PY) -m pipeline.run_all --stage digest --proteome data/raw/proteome.faa

clean:
	rm -rf work results/features results/predictions
