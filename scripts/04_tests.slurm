#!/bin/bash
#SBATCH -J kd_tests
#SBATCH -N 1 -n 1
#SBATCH -t 01:00:00
#SBATCH -o logs/%x_%j.log
source scripts/lib/common.sh
kd_activate
Rscript -e 'testthat::test_dir("tests/testthat", reporter = "summary", stop_on_failure = TRUE)'
echo "[$(date)] TESTS PASSED"
