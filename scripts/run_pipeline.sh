#!/usr/bin/env bash
set -euo pipefail

# Run from the main project folder
cd "$(dirname "$0")/.."

# Create the log folder if needed
mkdir -p data/processed results/tables results/figures logs

echo "Starting the peptide analysis" | tee logs/pipeline.log

# Prepare the input data
python scripts/prepare_data.py 2>&1 | tee -a logs/pipeline.log

# Analyze the prepared data
Rscript scripts/analyze_data.R 2>&1 | tee -a logs/pipeline.log

echo "Analysis complete" | tee -a logs/pipeline.log
# ChatGPT helped draft and explain this pipeline; I ran and tested it.