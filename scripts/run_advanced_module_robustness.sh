#!/usr/bin/env bash
set -euo pipefail

PYTHON_BIN="${PYTHON_BIN:-python3}"
DONORS=(CF69 CF77 CF89 CF91 CF93 CF97 CF102)

for donor in "${DONORS[@]}"; do
  "$PYTHON_BIN" scripts/extract_derivation_compact.py "$donor"
done

"$PYTHON_BIN" scripts/advanced_module_robustness.py --phase ucell
"$PYTHON_BIN" scripts/advanced_module_robustness.py --phase donor-loo
"$PYTHON_BIN" scripts/advanced_module_robustness.py --phase random
"$PYTHON_BIN" scripts/advanced_module_robustness.py --phase report
"$PYTHON_BIN" scripts/create_cross_atlas_submission_figures.py
