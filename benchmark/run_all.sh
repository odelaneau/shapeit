#!/bin/bash
# Run the full benchmark end to end. Each step is resumable (skips outputs that
# already exist), so re-running after an interruption continues where it left off.
set -euo pipefail
HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"

bash "${HERE}/step0_fetch_and_pedigree.sh"
bash "${HERE}/step1_prepare_data.sh"
bash "${HERE}/step2_phase_common.sh"
bash "${HERE}/step3_phase_rare.sh"
bash "${HERE}/step4_switch_error.sh"
