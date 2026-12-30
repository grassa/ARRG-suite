#!/usr/bin/env bash
set -euo pipefail

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
OUT_DIR="${1:-/tmp/arrg_mini_cohort_out}"
DATA_DIR="${SCRIPT_DIR}/data"
WS="${OUT_DIR}/cohort.arrg"

# Resolve arrg binary: ARRG_BIN env -> local release build -> PATH
if [[ -n "${ARRG_BIN:-}" ]]; then
  BIN="${ARRG_BIN}"
elif [[ -x "${SCRIPT_DIR}/../../code/arrg-suite/target/release/arrg" ]]; then
  BIN="${SCRIPT_DIR}/../../code/arrg-suite/target/release/arrg"
elif command -v arrg >/dev/null 2>&1; then
  BIN="$(command -v arrg)"
else
  echo "error: could not find 'arrg' binary. Build it first or set ARRG_BIN=/path/to/arrg" >&2
  exit 1
fi

echo "==> Using binary: ${BIN}"
"${BIN}" --version
echo "==> Output directory: ${OUT_DIR}"

rm -rf "${OUT_DIR}"
mkdir -p "${OUT_DIR}"

# Materialize libraries.tsv with absolute paths so the example runs from any directory
LIBS_ABS="${OUT_DIR}/libraries.abs.tsv"
awk -F'\t' -v OFS='\t' -v d="${SCRIPT_DIR}" 'NR==1{print; next} {$4 = d "/" $4; print}' \
  "${DATA_DIR}/libraries.tsv" > "${LIBS_ABS}"

T0="$(python3 -c 'import time; print(time.perf_counter())')"

echo "==> [1/9] init"
"${BIN}" init --workspace "${WS}" --force

echo "==> [2/9] register"
"${BIN}" register --workspace "${WS}" \
  --individuals "${DATA_DIR}/individuals.tsv" \
  --samples "${DATA_DIR}/samples.tsv" \
  --libraries "${LIBS_ABS}" \
  --pedigree "${DATA_DIR}/pedigree.tsv"

echo "==> [3/9] epoch"
"${BIN}" epoch --workspace "${WS}" \
  --k 15 --mcmc-samples 4 --seed 42 --threads 2 --chrom chr1

echo "==> [4/9] validate --strict"
"${BIN}" validate --workspace "${WS}" --strict

echo "==> [5/9] status --json"
"${BIN}" status --workspace "${WS}" --json > "${OUT_DIR}/status.json"
cat "${OUT_DIR}/status.json"

echo "==> [6/9] liftover"
"${BIN}" liftover --workspace "${WS}" \
  --from-asm axis --to-asm chr1 --format bed \
  --input "${DATA_DIR}/features.bed" \
  --output "${OUT_DIR}/lifted.bed"

echo "==> [7/9] design"
"${BIN}" design --workspace "${WS}" \
  --mode sequencing --budget 200 \
  --output "${OUT_DIR}/design.json"

echo "==> [8/9] export (vcf, gfa, gwas)"
"${BIN}" export vcf --workspace "${WS}" \
  --output "${OUT_DIR}/cohort.vcf.gz" --prior-family arrg_ls
"${BIN}" export gfa --workspace "${WS}" \
  --output "${OUT_DIR}/synteny.gfa"
"${BIN}" export gwas --workspace "${WS}" \
  --output-prefix "${OUT_DIR}/gwas" --prior-family arrg_ls

T1="$(python3 -c 'import time; print(time.perf_counter())')"
ELAPSED="$(python3 -c "print(f'{${T1} - ${T0}:.3f}')")"

echo "==> [9/9] Completed in ${ELAPSED} s"
ls -lh "${OUT_DIR}"
