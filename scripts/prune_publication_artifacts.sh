#!/usr/bin/env bash
set -euo pipefail

repo_root="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
cd "${repo_root}"

if [[ -d outputs/primary/figures ]]; then
  find outputs/primary/figures -mindepth 1 -type f -delete
fi

if [[ -d outputs/sensitivity ]]; then
  while IFS= read -r figure_dir; do
    find "${figure_dir}" -mindepth 1 -type f -delete
  done < <(find outputs/sensitivity -type d -name figures -print)
fi

find outputs -type f \( \
  -name ".DS_Store" -o \
  -name "Rplots.pdf" -o \
  -name "*.tmp" -o \
  -name "*.log" \
\) -delete
for output_root in \
  outputs/primary \
  outputs/sensitivity \
  outputs/diagnostics
do
  if [[ -d "${output_root}" ]]; then
    find "${output_root}" -mindepth 1 -type d -empty -delete
  fi
done

if [[ -d data/processed ]]; then
  find data/processed -type f -name ".DS_Store" -delete
fi

echo "Pruned per-analysis figures, temporary files, logs, and empty subdirectories."
