#!/bin/bash
# Step 3: phase rare variants onto the common scaffold with BOTH binaries and
# compare them:
#   - phase_rare       (current)  -> ${PHASED_BCF}
#   - phase_rare.orig  (baseline) -> ${PHASED_ORIG_BCF}
# Both run on the SAME scaffold (${SCAFFOLD_BCF}, from the current phase_common)
# so the comparison isolates the phase_rare change. Each run is wrapped in
# `/usr/bin/time -v` (wall clock + peak RSS); trio switch error is then computed
# for each phased output. Whole chromosome in one shot (no chunk/ligate) at the
# benchmark dataset size — see the note at the bottom for the full-cohort split.

source "$(dirname "${BASH_SOURCE[0]}")/config.sh"

# Option: --rerun-orig (or RERUN_ORIG=1) also clears the baseline .orig outputs
# so the slow baseline run is repeated. By default the .orig outputs are cached
# across re-runs (the baseline binary does not change).
RERUN_ORIG="${RERUN_ORIG:-0}"
for arg in "$@"; do
	case "${arg}" in
		--rerun-orig) RERUN_ORIG=1 ;;
		*) echo "Unknown option: ${arg}"; exit 1 ;;
	esac
done

have_bcf "${INPUT_BCF}"    || { echo "Run step1 first."; exit 1; }
have_bcf "${SCAFFOLD_BCF}" || { echo "Run step2 first."; exit 1; }

# Delete the current (non-orig) phase_rare outputs so each re-run regenerates
# them. The baseline .orig outputs are left in place (the baseline binary does
# not change, so its slow run is cached across re-runs) unless --rerun-orig.
log "Clearing current phase_rare outputs..."
rm -f "${PHASED_BCF}" "${PHASED_BCF}.csi" \
	"${TIME_RARE}" \
	"${TMP}/phase_rare.chr${CHR}.log" \
	"${TMP}/switch.rare.chr${CHR}.log"
# Clear the current switch reports, but NOT the orig ones. SER_RARE is a string
# prefix of SER_RARE_ORIG, so a bare "${SER_RARE}".* glob would also match the
# orig files and defeat the orig caching below.
find "${TMP}" -maxdepth 1 -name "$(basename "${SER_RARE}").*" \
	! -name "$(basename "${SER_RARE_ORIG}").*" -delete

if [[ "${RERUN_ORIG}" == "1" ]]; then
	log "Clearing baseline (orig) phase_rare outputs..."
	rm -f "${PHASED_ORIG_BCF}" "${PHASED_ORIG_BCF}.csi" \
		"${TIME_RARE_ORIG}" \
		"${SER_RARE_ORIG}".* \
		"${TMP}/phase_rare.orig.chr${CHR}.log" \
		"${TMP}/switch.rare.orig.chr${CHR}.log"
fi

# --- phase_rare (current) -----------------------------------------------------
if have_bcf "${PHASED_BCF}"; then
	log "Phased BCF (current) exists, skipping phase_rare."
else
	log "Running phase_rare (current)..."
	"${TIME}" -v -o "${TIME_RARE}" \
		"${PHASE_RARE}" \
			--input "${INPUT_BCF}" \
			--scaffold "${SCAFFOLD_BCF}" \
			--map "${GMAP}" \
			--input-region "${INPUT_REGION}" \
			--scaffold-region "${SCAFFOLD_REGION}" \
			--output "${PHASED_BCF}" \
			--thread "${THREADS}" \
			--log "${TMP}/phase_rare.chr${CHR}.log"
	ensure_index "${PHASED_BCF}"
fi

# --- phase_rare.orig (baseline) -----------------------------------------------
if have_bcf "${PHASED_ORIG_BCF}"; then
	log "Phased BCF (orig) exists, skipping phase_rare.orig."
else
	log "Running phase_rare.orig (baseline)..."
	"${TIME}" -v -o "${TIME_RARE_ORIG}" \
		"${PHASE_RARE_ORIG}" \
			--input "${INPUT_BCF}" \
			--scaffold "${SCAFFOLD_BCF}" \
			--map "${GMAP}" \
			--input-region "${INPUT_REGION}" \
			--scaffold-region "${SCAFFOLD_REGION}" \
			--output "${PHASED_ORIG_BCF}" \
			--thread "${THREADS}" \
			--log "${TMP}/phase_rare.orig.chr${CHR}.log"
	ensure_index "${PHASED_ORIG_BCF}"
fi

# --- Trio switch error for each phased output ---------------------------------
[[ -s "${PEDIGREE}" ]] || { echo "Run step0 first."; exit 1; }
have_bcf "${VALID_BCF}" || { echo "Run step1 first."; exit 1; }
have_bcf "${SITES_BCF}" || { echo "Run step1 first."; exit 1; }

log "Computing trio switch error (current phased)..."
run_switch "${PHASED_BCF}"      "${SER_RARE}"      "${TMP}/switch.rare.chr${CHR}.log" \
	|| log "WARN: switch (current) returned $? (report will still be produced)"

# The orig phased BCF does not change across re-runs, so its switch error is
# cached too: only recompute when the report is missing (i.e. after --rerun-orig
# cleared it, or on a first run).
if [[ -s "${SER_RARE_ORIG}.sample.switch.txt.gz" ]]; then
	log "Switch error (orig phased) cached, skipping."
else
	log "Computing trio switch error (orig phased)..."
	run_switch "${PHASED_ORIG_BCF}" "${SER_RARE_ORIG}" "${TMP}/switch.rare.orig.chr${CHR}.log" \
		|| log "WARN: switch (orig) returned $? (report will still be produced)"
fi

# --- Report -------------------------------------------------------------------
# Tee the report to a persistent log so a later Claude instance can see the
# outcome of this run without re-executing anything. Disable set -e/pipefail
# around the report: the report_time/report_ser helpers pipe grep|sed and
# zcat|awk, whose nonzero exits must not abort or truncate the summary.
REPORT_LOG="${TMP}/report.step3.chr${CHR}.txt"
set +e +o pipefail
{
echo
echo "=============== STEP 3: phase_rare (chr${CHR}) ==============="
echo "Run: $(date '+%Y-%m-%d %H:%M:%S')  threads=${THREADS}  N_SAMPLES=${N_SAMPLES}  region=${INPUT_REGION}"
echo "Efficiency (/usr/bin/time -v):"
report_time "current" "${TIME_RARE}"
report_time "orig"    "${TIME_RARE_ORIG}"
echo "Accuracy (trio switch error rate):"
report_ser  "current" "${SER_RARE}"
report_ser  "orig"    "${SER_RARE_ORIG}"
echo "============================================================="
} | tee "${REPORT_LOG}"
set -e -o pipefail
log "Step 3 done. Report saved to ${REPORT_LOG}"
# NOTE: at the full cohort, bound memory by phasing in coordinate chunks
# (--input-region / --scaffold-region with a buffer) and concatenating with
# `bcftools concat -n`; see tasks/phasingUKB_200k_release/autosomes/.
