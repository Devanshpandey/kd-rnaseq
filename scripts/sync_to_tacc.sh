#!/bin/bash
# Ship code and config to the cluster. Never ships logs or results.
# Destination comes from config/paths.local.sh (KD_REMOTE and KD_CODE).
set -euo pipefail
cd "$(dirname "$0")/.."
source config/paths.sh
: "${KD_REMOTE:?set KD_REMOTE (ssh host) in config/paths.local.sh}"
rsync -av --delete --exclude '.git' --exclude 'logs/*' --exclude 'results' --exclude 'results_from_tacc' \
      --exclude '.DS_Store' ./ "$KD_REMOTE:$KD_CODE/"
