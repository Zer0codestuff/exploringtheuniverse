#!/usr/bin/env bash
# calibration folds, then blind search of the 25 pc table
set -e
bin/capped .venv/bin/python programs/planets/src/folds.py programs/planets/out/tr25.parquet
bin/capped .venv/bin/python programs/planets/src/blind.py programs/planets/out/tr25.parquet programs/planets/out/b25.parquet 100
