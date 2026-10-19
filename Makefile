# morphology-transfer. Every target is a script in scripts/; outputs land in results/.
UV ?= uv run
PY := $(UV) python
.PHONY: help setup lint test stage_a stage_b stage_c stage_d simulate paper all

help:
	@grep -E '^[a-zA-Z_-]+:.*?## .*$$' $(MAKEFILE_LIST) | sort | awk 'BEGIN {FS = ":.*?## "}; {printf "  %-12s %s\n", $$1, $$2}'
setup: ## install the locked environment
	uv sync
lint: ## ruff
	$(UV) ruff check src scripts tests
test: ## pytest
	$(UV) pytest -q
stage_a: ## pilot: download, build, concordance (polished), biology
	$(PY) scripts/00_download_pilot.py && $(PY) scripts/01_build_pilot_table.py && $(PY) scripts/02_pilot_concordance.py --polished && $(PY) scripts/03_pilot_biology.py --tag _polished
stage_b: ## cross-dataset (JUMP, LINCS, RxRx3-core)
	$(PY) scripts/10_download_stage_b.py && $(PY) scripts/11_build_stage_b_table.py && $(PY) scripts/12_stage_b_concordance.py
stage_c: ## site vs line, harmonisation, EU-OPENSCREEN replication
	$(PY) scripts/20_download_jump_target2.py && $(PY) scripts/21_build_target2_panel.py && $(PY) scripts/22_site_vs_line.py --polished && $(PY) scripts/23_harmonisation_benchmark.py --polished && $(PY) scripts/23_harmonisation_benchmark.py --polished --depth-matched && $(PY) scripts/22_site_vs_line.py --polished --depth-matched --count-residualised && $(PY) scripts/26_line_effect_layout_free.py --depth-matched && $(PY) scripts/24_build_euos_panel.py && $(PY) scripts/25_euos_site_vs_line.py --polished
stage_d: ## guide-level knockouts, prediction, zero-shot line
	$(PY) scripts/30_guide_level_crispr.py && $(PY) scripts/31_knockout_copy_number.py && $(PY) scripts/32_predict_other_line.py && $(PY) scripts/33_zero_shot_line.py
simulate: ## ground-truth simulator benchmark of the statistics
	$(PY) scripts/40_simulator_benchmark.py
paper: ## regenerate numbers.tex from results and build the manuscript
	$(PY) scripts/50_paper_numbers.py && cd paper && latexmk -pdf -interaction=nonstopmode -quiet main.tex
all: stage_a stage_b stage_c stage_d simulate paper
