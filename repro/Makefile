PYTHON ?= python3

.PHONY: all check campaign figures
all: check

check:
	PYTHON="$(PYTHON)" ./run_all_offline_checks.sh

campaign:
	PYTHONDONTWRITEBYTECODE=1 "$(PYTHON)" scripts/run_public_campaign_eval.py

figures:
	PYTHONDONTWRITEBYTECODE=1 MPL_IGNORE_SYSTEM_FONTS=1 "$(PYTHON)" ../manuscript/figures/build_all_figures.py
