#!/bin/bash
# Shared configuration for the phase_common + phase_rare UKB chr20 benchmark.
# Sourced by every step script. Edit paths here, not in the step scripts.

set -euo pipefail

# ---- Repo / binaries ---------------------------------------------------------
BENCH_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
REPO_DIR="$(cd "${BENCH_DIR}/.." && pwd)"

PHASE_COMMON="${REPO_DIR}/phase_common/bin/phase_common"
PHASE_RARE="${REPO_DIR}/phase_rare/bin/phase_rare"
LIGATE="${REPO_DIR}/ligate/bin/ligate"
SWITCH="${REPO_DIR}/switch/bin/switch"
PLINK2="plink2"

# ---- Analysis parameters -----------------------------------------------------
CHR=20
THREADS=16
MAF_COMMON=0.001                       # phase_common --filter-maf
GMAP="${REPO_DIR}/resources/maps/b38/chr${CHR}.b38.gmap.gz"

# Dataset size: total number of samples in the benchmark dataset.
# All trio members (kids + parents) are ALWAYS kept (the trio validation needs
# them); the remaining slots are filled with other samples up to N_SAMPLES.
# Set N_SAMPLES=0 to use the full cohort (~469K).
N_SAMPLES=50000

# ---- Data sources ------------------------------------------------------------
GENO_DIR="/path/to/genotypes"
# Per-chromosome PLINK2 fileset (.pgen/.pvar/.psam share this prefix)
PGEN_PREFIX="${GENO_DIR}/UKB_FreezeNNN.exome_array_rollup.ALL.chr${CHR}"
GENO_SAMPLES="${GENO_DIR}/UKB_FreezeNNN.ALL.samples.txt"

# DNAnexus objects (fetched in step0)
DX_FAM="project-XXXXXXXX:/data/pVCF/UKB_FreezeNNN_OQFE.nuclear_families.fam"
DX_CROSSWALK="project-XXXXXXXX:file-XXXXXXXX"

# ---- Temp / output workspace (deletable) -------------------------------------
TMP="${BENCH_DIR}/tmp"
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
SCAFFOLD_BCF="${TMP}/chr${CHR}.scaffold.bcf"
CHUNKS="${TMP}/chunks.chr${CHR}.txt"               # IDX  input-region  scaffold-region
PHASED_BCF="${TMP}/chr${CHR}.phased.bcf"
SER_PREFIX="${TMP}/SER.chr${CHR}"

# ---- Helpers -----------------------------------------------------------------
# have_bcf <path> : true if a BCF and its .csi index both exist and are non-empty
have_bcf() { [[ -s "$1" && -s "$1.csi" ]]; }

# have_pgen <prefix> : true if the .pgen/.pvar/.psam trio all exist
have_pgen() { [[ -s "$1.pgen" && -s "$1.pvar" && -s "$1.psam" ]]; }

log() { echo "[$(date '+%Y-%m-%d %H:%M:%S')] $*"; }
