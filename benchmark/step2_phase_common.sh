#!/bin/bash
# Step 2: phase common variants (MAF >= MAF_COMMON) to build the haplotype
# scaffold that phase_rare will use. Single chunk for chr20 (no ligate).
# No --pedigree: trio kids must be phased as unrelated so the trio-based
# switch validation in step4 is meaningful.

source "$(dirname "${BASH_SOURCE[0]}")/config.sh"

have_bcf "${INPUT_BCF}" || { echo "Run step1 first."; exit 1; }

if have_bcf "${SCAFFOLD_BCF}"; then
	log "Scaffold exists, skipping phase_common."
else
	log "Running phase_common (common-variant scaffold)..."
	"${PHASE_COMMON}" \
		--input "${INPUT_BCF}" \
		--region "${CHR}" \
		--map "${GMAP}" \
		--filter-maf "${MAF_COMMON}" \
		--output "${SCAFFOLD_BCF}" \
		--thread "${THREADS}" \
		--log "${TMP}/phase_common.chr${CHR}.log"
	bcftools index --threads "${THREADS}" "${SCAFFOLD_BCF}"
fi

log "Step 2 done. Scaffold sites: $(bcftools view -H "${SCAFFOLD_BCF}" | wc -l)"
# NOTE: if phase_common OOMs at full cohort (61 GB), run it over 2-3 overlapping
# common-variant chunks and stitch with ${LIGATE}; see
# tasks/phasingUKB_200k_release/autosomes/step2_phase_common.sh + step3_ligate_common.sh.
