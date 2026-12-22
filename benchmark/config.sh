#!/bin/bash
# Shared configuration for the phase_common + phase_rare UKB chr20 benchmark.
# Sourced by every step script. Edit paths here, not in the step scripts.

set -euo pipefail

# ---- Repo / binaries ---------------------------------------------------------
BENCH_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
REPO_DIR="$(cd "${BENCH_DIR}/.." && pwd)"

PHASE_COMMON="${REPO_DIR}/phase_common/bin/phase_common"
PHASE_COMMON_ORIG="${REPO_DIR}/phase_common/bin/phase_common.orig"
PHASE_RARE="${REPO_DIR}/phase_rare/bin/phase_rare"
PHASE_RARE_ORIG="${REPO_DIR}/phase_rare/bin/phase_rare.orig"
LIGATE="${REPO_DIR}/ligate/bin/ligate"
SWITCH="${REPO_DIR}/switch/bin/switch"
TIME="/usr/bin/time"                                   # GNU time, for -v (wall + peak RSS)

# ---- Site-specific settings (untracked) --------------------------------------
# config.local.sh defines: BENCH_DATA_DIR PLINK2 GENO_DIR GENO_PREFIX_NAME
#                          DX_PROJECT DX_FAM_PATH DX_CROSSWALK_ID
# It is git-ignored so no paths/IDs/data locations ever reach the repository.
[[ -f "${BENCH_DIR}/config.local.sh" ]] || { echo "Missing ${BENCH_DIR}/config.local.sh (see config.local.sh.example)" >&2; exit 1; }
source "${BENCH_DIR}/config.local.sh"
case "$(realpath -m "${BENCH_DATA_DIR}")" in
	"$(realpath -m "${REPO_DIR}")"|"$(realpath -m "${REPO_DIR}")"/*)
		echo "BENCH_DATA_DIR must be OUTSIDE the git repo (${REPO_DIR})" >&2; exit 1;;
esac

# ---- Analysis parameters -----------------------------------------------------
CHR=20
# phase_rare requires a full region (chrX:Y-Z), unlike phase_common which
# accepts a bare chromosome. Process a 20 Mb input window; the scaffold region
# is padded +/-2 Mb (phase_rare requires scaffold to enclose the input region).
INPUT_REGION="${CHR}:20000000-40000000"
SCAFFOLD_REGION="${CHR}:18000000-42000000"
THREADS=16
MAF_COMMON=0.001                       # phase_common --filter-maf
GMAP="${REPO_DIR}/resources/maps/b38/chr${CHR}.b38.gmap.gz"

# Dataset size: total number of samples in the benchmark dataset.
# All trio members (kids + parents) are ALWAYS kept (the trio validation needs
# them); the remaining slots are filled with other samples up to N_SAMPLES.
# Set N_SAMPLES=0 to use the full cohort (~469K).
N_SAMPLES=50000

# ---- Data sources (values come from config.local.sh) -------------------------
# Per-chromosome PLINK2 fileset (.pgen/.pvar/.psam share this prefix)
PGEN_PREFIX="${GENO_DIR}/${GENO_PREFIX_NAME}.exome_array_rollup.ALL.chr${CHR}"
GENO_SAMPLES="${GENO_DIR}/${GENO_PREFIX_NAME}.ALL.samples.txt"

# DNAnexus objects (fetched in step0)
DX_FAM="${DX_PROJECT}:${DX_FAM_PATH}"
DX_CROSSWALK="${DX_PROJECT}:${DX_CROSSWALK_ID}"

# ---- Data / output workspace: OUTSIDE the repo (deletable) -------------------
TMP="${BENCH_DATA_DIR}"
mkdir -p "${TMP}"

# ---- Derived file names ------------------------------------------------------
FAM="${TMP}/nuclear.fam"
CROSSWALK="${TMP}/sample_ArrayRGCpID.txt"
PEDIGREE="${TMP}/pedigree.chr${CHR}.txt"           # kid father mother (numeric)
TRIO_KIDS="${TMP}/trio_kids.txt"
TRIO_PARENTS="${TMP}/trio_parents.txt"

# plink2 intermediates (PGEN filesets, prefix only)
ROLLUP_EXCLUDE="${TMP}/chr${CHR}.rollup.exclude.txt"
ALL_PGEN="${TMP}/chr${CHR}.all"                     # chr20, masks removed
INPUT_PGEN="${TMP}/chr${CHR}.input"                 # cohort minus trio parents
VALID_PGEN="${TMP}/chr${CHR}.validation"            # trio kids + parents (truth)

# Final BCFs consumed by phase_*/switch (exported at the end of step1)
INPUT_BCF="${INPUT_PGEN}.bcf"
VALID_BCF="${VALID_PGEN}.bcf"
SITES_BCF="${TMP}/chr${CHR}.sites.bcf"              # AC/AN for switch --frequency

# --- Benchmark outputs: one set per binary (current vs .orig) ------------------
# Step 2: common-variant scaffolds
SCAFFOLD_BCF="${TMP}/chr${CHR}.scaffold.bcf"        # phase_common (current)
SCAFFOLD_ORIG_BCF="${TMP}/chr${CHR}.scaffold.orig.bcf"   # phase_common.orig
# Step 3: full phased output (common + rare)
PHASED_BCF="${TMP}/chr${CHR}.phased.bcf"            # phase_rare (current)
PHASED_ORIG_BCF="${TMP}/chr${CHR}.phased.orig.bcf"       # phase_rare.orig

# /usr/bin/time -v reports (wall clock + peak RSS)
TIME_COMMON="${TMP}/time.phase_common.chr${CHR}.txt"
TIME_COMMON_ORIG="${TMP}/time.phase_common.orig.chr${CHR}.txt"
TIME_RARE="${TMP}/time.phase_rare.chr${CHR}.txt"
TIME_RARE_ORIG="${TMP}/time.phase_rare.orig.chr${CHR}.txt"

# switch report prefixes (SER), per binary
SER_COMMON="${TMP}/SER.chr${CHR}.common"
SER_COMMON_ORIG="${TMP}/SER.chr${CHR}.common.orig"
SER_RARE="${TMP}/SER.chr${CHR}.rare"
SER_RARE_ORIG="${TMP}/SER.chr${CHR}.rare.orig"

# ---- Helpers -----------------------------------------------------------------
# have_bcf <path> : true if a BCF and its .csi index both exist and are non-empty
have_bcf() { [[ -s "$1" && -s "$1.csi" ]]; }

# have_pgen <prefix> : true if the .pgen/.pvar/.psam trio all exist
have_pgen() { [[ -s "$1.pgen" && -s "$1.pvar" && -s "$1.psam" ]]; }

# ensure_index <bcf> : build a .csi if missing. phase_common (current) and
# phase_rare self-index their output; the prebuilt .orig binaries may not, so
# this backfills the index without counting toward the timed phasing run.
ensure_index() {
	[[ -s "$1.csi" ]] || bcftools index --threads "${THREADS}" "$1"
}

# run_switch <estimation_bcf> <out_prefix> <log> : trio-based switch error.
# switch derives each kid's true phase from its parents (validation BCF) via the
# pedigree, then compares against the phased estimation.
run_switch() {
	local est="$1" pref="$2" logf="$3"
	"${SWITCH}" \
		--validation "${VALID_BCF}" \
		--estimation "${est}" \
		--frequency  "${SITES_BCF}" \
		--pedigree   "${PEDIGREE}" \
		--region     "${CHR}" \
		--output     "${pref}" \
		--thread     "${THREADS}" \
		--log        "${logf}"
}

# report_time <label> <time_-v_report> : print wall clock and peak RSS.
report_time() {
	local label="$1" tf="$2"
	[[ -s "${tf}" ]] || { printf "  %-14s (no time report)\n" "${label}"; return; }
	local wall rss
	wall=$(grep -E "Elapsed \(wall clock\)" "${tf}" | sed 's/.*: //')
	rss=$(grep -E "Maximum resident set size" "${tf}" | sed 's/.*: //')
	awk -v l="${label}" -v w="${wall}" -v r="${rss}" \
		'BEGIN{ printf("  %-14s wall=%-10s  peakRSS=%.2f GB (%s kB)\n", l, w, r/1048576, r) }'
}

# report_ser <label> <switch_prefix> : overall trio switch error rate.
report_ser() {
	local label="$1" pref="$2"
	if [[ -s "${pref}.sample.switch.txt.gz" ]]; then
		zcat "${pref}.sample.switch.txt.gz" \
			| awk -v l="${label}" '{e+=$2; t+=$3} END{ if (t>0) printf("  %-14s SER=%.4f%%  (%d errors / %d transitions)\n", l, e*100/t, e, t); else printf("  %-14s no transitions counted\n", l) }'
	else
		printf "  %-14s (no switch report)\n" "${label}"
	fi
}

log() { echo "[$(date '+%Y-%m-%d %H:%M:%S')] $*"; }
