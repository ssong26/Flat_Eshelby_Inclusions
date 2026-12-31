#!/bin/sh
# Numerical checks; not part of the proofs. Under one minute.
set -e
cd "$(dirname "$0")"
mkdir -p outputs
python3 checks/check_formulas.py > outputs/check_formulas.txt || { cat outputs/check_formulas.txt; exit 1; }
cat outputs/check_formulas.txt
