#!/usr/bin/env bash
set -euo pipefail
if [[ $# -lt 1 || $# -gt 2 ]]; then echo "Usage: bash run_small_rna.sh OUTPUT_ROOT [SAMPLE_TSV]"; exit 2; fi
CODE_ROOT=$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")/.." && pwd)
RESULT_ROOT=$1
SAMPLE_TABLE=${2:-"$CODE_ROOT/config/smallRNA_samples.tsv"}
PYTHON_BIN=${PYTHON_BIN:-python}
RSCRIPT_BIN=${RSCRIPT_BIN:-Rscript}
mkdir -p "$RESULT_ROOT/00_metadata" "$RESULT_ROOT/logs"
cp "$SAMPLE_TABLE" "$RESULT_ROOT/00_metadata/smallRNA_samples.tsv"
cp "$CODE_ROOT/config/spikein_controls.tsv" "$RESULT_ROOT/00_metadata/spikein_controls.tsv"
"$PYTHON_BIN" "$CODE_ROOT/analysis/build_reference_groups.py" --output-root "$RESULT_ROOT" --mature-reference "$CODE_ROOT/references/mature_mmu_spike_UT.fa" --small-reference "$CODE_ROOT/references/Mus_musculus.GRCm38.small.ncRNA.fa" > "$RESULT_ROOT/logs/reference_groups.log" 2>&1
"$PYTHON_BIN" "$CODE_ROOT/analysis/quantify_small_rna.py" --root "$RESULT_ROOT" --bowtie "${BOWTIE_BIN:-bowtie}" --bowtie-build "${BOWTIE_BUILD_BIN:-bowtie-build}" --cutadapt "${CUTADAPT_BIN:-cutadapt}" > "$RESULT_ROOT/logs/quantification.log" 2>&1
"$RSCRIPT_BIN" "$CODE_ROOT/analysis/differential_expression.R" small "$RESULT_ROOT" "$RESULT_ROOT" > "$RESULT_ROOT/logs/differential_expression.log" 2>&1
"$PYTHON_BIN" "$CODE_ROOT/analysis/export_processed_tables.py" --small-root "$RESULT_ROOT" --output "$RESULT_ROOT/processed_tables"
