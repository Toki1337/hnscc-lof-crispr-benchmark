#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
PY="${PY:-python3}"
mkdir -p logs results figures

for script in scripts/[0-9][0-9]_*.py; do
  step="$(basename "${script%.py}")"
  echo ">> ${step}"
  "$PY" "$script" 2>&1 | tee "logs/${step}.log"
done

echo ">> 20_publication_figures"
Rscript scripts/20_publication_figures.R > logs/20_publication_figures.log 2>&1
