#!/bin/bash
# Step 2: build the common-variant haplotype scaffold with BOTH binaries and
# compare them:
#   - phase_common       (current, optimized)  -> ${SCAFFOLD_BCF}
#   - phase_common.orig  (baseline)            -> ${SCAFFOLD_ORIG_BCF}
# Each run is wrapped in `/usr/bin/time -v` (wall clock + peak RSS). Trio-based
# switch error is then computed for each scaffold, so we can confirm the
# optimizations do not change accuracy while (hopefully) improving speed/RSS.
# No --pedigree: trio kids must be phased as unrelated for the switch validation.

source "$(dirname "${BASH_SOURCE[0]}")/config.sh"

have_bcf "${INPUT_BCF}" || { echo "Run step1 first."; exit 1; }

# --- phase_common (current) ---------------------------------------------------
if have_bcf "${SCAFFOLD_BCF}"; then
	log "Scaffold (current) exists, skipping phase_common."
else
	log "Running phase_common (current)..."
	"${TIME}" -v -o "${TIME_COMMON}" \
		"${PHASE_COMMON}" \
			--input "${INPUT_BCF}" \
			--region "${CHR}" \
			--map "${GMAP}" \
			--filter-maf "${MAF_COMMON}" \
			--output "${SCAFFOLD_BCF}" \
			--thread "${THREADS}" \
			--log "${TMP}/phase_common.chr${CHR}.log"
	ensure_index "${SCAFFOLD_BCF}"
fi

# --- phase_common.orig (baseline) ---------------------------------------------
if have_bcf "${SCAFFOLD_ORIG_BCF}"; then
	log "Scaffold (orig) exists, skipping phase_common.orig."
else
	log "Running phase_common.orig (baseline)..."
	"${TIME}" -v -o "${TIME_COMMON_ORIG}" \
		"${PHASE_COMMON_ORIG}" \
			--input "${INPUT_BCF}" \
			--region "${CHR}" \
			--map "${GMAP}" \
			--filter-maf "${MAF_COMMON}" \
			--output "${SCAFFOLD_ORIG_BCF}" \
			--thread "${THREADS}" \
			--log "${TMP}/phase_common.orig.chr${CHR}.log"
	ensure_index "${SCAFFOLD_ORIG_BCF}"
fi

# --- Trio switch error for each scaffold --------------------------------------
[[ -s "${PEDIGREE}" ]] || { echo "Run step0 first."; exit 1; }
have_bcf "${VALID_BCF}" || { echo "Run step1 first."; exit 1; }
have_bcf "${SITES_BCF}" || { echo "Run step1 first."; exit 1; }

log "Computing trio switch error (current scaffold)..."
run_switch "${SCAFFOLD_BCF}"      "${SER_COMMON}"      "${TMP}/switch.common.chr${CHR}.log" \
	|| log "WARN: switch (current) returned $? (report will still be produced)"

# The orig scaffold does not change across re-runs, so its switch error is
# cached: only recompute when the report is missing.
if [[ -s "${SER_COMMON_ORIG}.sample.switch.txt.gz" ]]; then
	log "Switch error (orig scaffold) cached, skipping."
else
	log "Computing trio switch error (orig scaffold)..."
	run_switch "${SCAFFOLD_ORIG_BCF}" "${SER_COMMON_ORIG}" "${TMP}/switch.common.orig.chr${CHR}.log" \
		|| log "WARN: switch (orig) returned $? (report will still be produced)"
fi

# --- Report -------------------------------------------------------------------
# Tee the report to a persistent log so a later Claude instance can see the
# outcome of this run without re-executing anything. Disable set -e/pipefail
# around the report: the report_time/report_ser helpers pipe grep|sed and
# zcat|awk, whose nonzero exits must not abort or truncate the summary.
REPORT_LOG="${TMP}/report.step2.chr${CHR}.txt"
set +e +o pipefail
{
echo
echo "============== STEP 2: phase_common (chr${CHR}) =============="
echo "Run: $(date '+%Y-%m-%d %H:%M:%S')  threads=${THREADS}  N_SAMPLES=${N_SAMPLES}"
echo "Efficiency (/usr/bin/time -v):"
report_time "current" "${TIME_COMMON}"
report_time "orig"    "${TIME_COMMON_ORIG}"
echo "Accuracy (trio switch error rate):"
report_ser  "current" "${SER_COMMON}"
report_ser  "orig"    "${SER_COMMON_ORIG}"
echo "Scaffold sites (current): $(bcftools view -H "${SCAFFOLD_BCF}" | wc -l)"
echo "============================================================="
} | tee "${REPORT_LOG}"
set -e -o pipefail
log "Step 2 done. Report saved to ${REPORT_LOG}"
# NOTE: if phase_common OOMs at full cohort (61 GB), run it over 2-3 overlapping
# common-variant chunks and stitch with ${LIGATE}; see
# tasks/phasingUKB_200k_release/autosomes/step2_phase_common.sh + step3_ligate_common.sh.
