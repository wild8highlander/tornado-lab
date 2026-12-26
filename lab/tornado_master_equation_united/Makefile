# Tor - LAB make targets (no build step needed: python + numpy only)
PY ?= python3

.PHONY: test fast run report sweep timeline clean zip verify

test:            ## run the whole test suite (core + shell)
	$(PY) -m pytest tests -q

fast:            ## quick full pipeline with the fast_preview config
	$(PY) tor_lab_cli.py --run-all --config fast_preview --no-banner

run:             ## full pipeline with the default config
	$(PY) tor_lab_cli.py --run-all --config default

report:          ## full pipeline + open the results folder
	$(PY) tor_lab_cli.py --run-all --config default

sweep:           ## example sensitivity sweep of the SI core radius r0_m
	$(PY) tor_lab_cli.py --sweep r0_m=25,30,35,40,50

timeline:        ## print the 1 Hz physics timeline
	$(PY) tor_lab_cli.py --timeline --config fast_preview

verify:          ## verify SHA256SUMS of the latest run
	$(PY) tor_lab_cli.py --verify-last

clean:           ## remove results/out/cache
        rm -rf results out .pytest_cache __pycache__ tor_lab/__pycache__
        find . -name "__pycache__" -type d -exec rm -rf {} + 2>/dev/null || true

zip:             ## pack the repository into dist/ (no .git/results/out)
	$(PY) tools/pack_zip.py
