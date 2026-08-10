#!/bin/bash
# Step 1: data preparation with plink2 on the per-chromosome PGEN fileset.
# All variant/sample management stays in PGEN (fast); conversion to BCF happens
# only at the very end for the datasets that phase_*/switch consume.
#
#   - remove the mask-based gene-burden pseudo-variants (INFO/SOURCE=GI-ROLLUP)
#   - normalise variant IDs to CHROM:POS:REF:ALT (unique, shapeit-friendly)
#   - split into: estimation input (cohort minus trio parents),
#                 validation (trio kids + parents = truth)
#   - export input + validation to BCF; build a sites BCF (AC/AN) for switch
#
# Requires step0 outputs (trio lists). Resumable: existing outputs are skipped.

source "$(dirname "${BASH_SOURCE[0]}")/config.sh"

[[ -s "${TRIO_KIDS}" && -s "${TRIO_PARENTS}" ]] || { echo "Run step0 first."; exit 1; }
have_pgen "${PGEN_PREFIX}" || { echo "PGEN fileset not found: ${PGEN_PREFIX}.{pgen,pvar,psam}"; exit 1; }

# plink2 --keep/--remove want FID<TAB>IID; the psam has FID==IID (numeric).
PARENTS_PLINK="${TMP}/trio_parents.plink.txt"
TRIOALL_PLINK="${TMP}/trio_all.plink.txt"
awk '{print $1"\t"$1}' "${TRIO_PARENTS}" > "${PARENTS_PLINK}"
cat "${TRIO_KIDS}" "${TRIO_PARENTS}" | sort -u | awk '{print $1"\t"$1}' > "${TRIOALL_PLINK}"

# ---- Dataset size: all trio members + top-up to N_SAMPLES total --------------
KEEP_ARG=()
if [[ "${N_SAMPLES}" -gt 0 ]]; then
	SUBSET_PLINK="${TMP}/subset.plink.txt"
	if [[ ! -s "${SUBSET_PLINK}" ]]; then
		cat "${TRIO_KIDS}" "${TRIO_PARENTS}" | sort -u > "${TMP}/trio_all.txt"
		N_TRIO=$(wc -l < "${TMP}/trio_all.txt")
		if [[ "${N_SAMPLES}" -lt "${N_TRIO}" ]]; then
			echo "ERROR: N_SAMPLES=${N_SAMPLES} < trio members (${N_TRIO}); trios must all be kept." >&2
			exit 1
		fi
		N_OTHERS=$(( N_SAMPLES - N_TRIO ))
		log "Dataset target: ${N_SAMPLES} = ${N_TRIO} trio members + ${N_OTHERS} others"
		cut -d' ' -f1 "${GENO_SAMPLES}" | sort -u \
			| comm -23 - "${TMP}/trio_all.txt" | awk -v n="${N_OTHERS}" 'NR<=n' > "${TMP}/others.txt"
		cat "${TMP}/trio_all.txt" "${TMP}/others.txt" | sort -u \
			| awk '{print $1"\t"$1}' > "${SUBSET_PLINK}"
	fi
	KEEP_ARG=(--keep "${SUBSET_PLINK}")
	log "Dataset size: $(wc -l < "${SUBSET_PLINK}") samples"
fi

# ---- Rollup (mask) exclude list from the pvar --------------------------------
# pvar cols: CHROM POS ID REF ALT INFO ; keep IDs whose INFO tags them GI-ROLLUP.
if [[ ! -s "${ROLLUP_EXCLUDE}" ]]; then
	log "Building GI-ROLLUP exclude list from pvar..."
	awk '!/^#/ && $6 ~ /SOURCE=GI-ROLLUP/ {print $3}' "${PGEN_PREFIX}.pvar" > "${ROLLUP_EXCLUDE}"
fi
log "Mask variants to exclude: $(wc -l < "${ROLLUP_EXCLUDE}")"

# ---- Cleaned PGEN: masks removed (all samples / subset) ----------------------
# Variant IDs are already CHROM:POS:REF:ALT and unique, so no --set-all-var-ids
# (combining it with --exclude lets renamed rollups slip past the exclude).
if have_pgen "${ALL_PGEN}"; then
	log "Cleaned PGEN exists, skipping."
else
	log "Building cleaned PGEN (drop mask variants)..."
	"${PLINK2}" --pfile "${PGEN_PREFIX}" \
		--exclude "${ROLLUP_EXCLUDE}" \
		"${KEEP_ARG[@]}" \
		--threads "${THREADS}" \
		--make-pgen --out "${ALL_PGEN}"
fi

# ---- Estimation input PGEN: cohort minus trio parents ------------------------
if have_pgen "${INPUT_PGEN}"; then
	log "Input PGEN exists, skipping."
else
	log "Building estimation input PGEN (removing trio parents)..."
	"${PLINK2}" --pfile "${ALL_PGEN}" \
		--remove "${PARENTS_PLINK}" \
		--threads "${THREADS}" \
		--make-pgen --out "${INPUT_PGEN}"
fi

# ---- Validation PGEN: trio kids + parents ------------------------------------
if have_pgen "${VALID_PGEN}"; then
	log "Validation PGEN exists, skipping."
else
	log "Building validation PGEN (trio kids + parents)..."
	"${PLINK2}" --pfile "${ALL_PGEN}" \
		--keep "${TRIOALL_PLINK}" \
		--threads "${THREADS}" \
		--make-pgen --out "${VALID_PGEN}"
fi

# ---- Export to BCF (only now). id-paste=iid keeps numeric sample IDs ---------
# phase_common/phase_rare need INFO/AC (and AN); plink2 export doesn't add them,
# so we fill AC,AN with bcftools on the way out.
export_bcf() {  # <pgen-prefix> <out.bcf>
	local pfx="$1" out="$2"
	have_bcf "${out}" && { log "$(basename "${out}") exists, skipping export."; return; }
	log "Exporting $(basename "${pfx}") -> $(basename "${out}") (+AC,AN)"
	"${PLINK2}" --pfile "${pfx}" \
		--export bcf id-paste=iid --out "${pfx}.raw" \
		--threads "${THREADS}"
	bcftools +fill-tags "${pfx}.raw.bcf" --threads "${THREADS}" -Ob -o "${out}" -- -t AC,AN
	rm -f "${pfx}.raw.bcf"
	bcftools index --threads "${THREADS}" "${out}"
}
export_bcf "${INPUT_PGEN}" "${INPUT_BCF}"
export_bcf "${VALID_PGEN}" "${VALID_BCF}"

# ---- Sites BCF with AC/AN for switch --frequency -----------------------------
if have_bcf "${SITES_BCF}"; then
	log "Sites BCF exists, skipping."
else
	log "Building sites BCF (AC/AN) from input..."
	bcftools +fill-tags "${INPUT_BCF}" --threads "${THREADS}" -Ou -- -t AC,AN \
	  | bcftools view -G --threads "${THREADS}" -Ob -o "${SITES_BCF}"
	bcftools index --threads "${THREADS}" "${SITES_BCF}"
fi

log "Step 1 done."
log "  input (to phase): $(bcftools query -l "${INPUT_BCF}" | wc -l) samples"
log "  validation:       $(bcftools query -l "${VALID_BCF}" | wc -l) samples"
