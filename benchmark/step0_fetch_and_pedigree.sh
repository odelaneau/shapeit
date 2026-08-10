#!/bin/bash
# Step 0: fetch the pedigree + ID crosswalk from DNAnexus and build a
# genotype-ID pedigree (kid father mother) usable by phase_* and switch.
#
# The .fam uses pVCF IDs (UKB_x_y); the genotype BCF uses numeric IDs.
# The crosswalk (col1=UKB_x_y, col2=numeric) translates between them.
# We keep only complete trios whose three members all exist in both the
# crosswalk and the genotype sample list.

source "$(dirname "${BASH_SOURCE[0]}")/config.sh"

# ---- Fetch from DNAnexus (skip if already present) ---------------------------
if [[ ! -s "${FAM}" ]]; then
	log "Fetching pedigree .fam from DNAnexus"
	dx cat "${DX_FAM}" > "${FAM}"
fi
if [[ ! -s "${CROSSWALK}" ]]; then
	log "Fetching ID crosswalk from DNAnexus"
	dx cat "${DX_CROSSWALK}" > "${CROSSWALK}"
fi

log "fam lines: $(wc -l < "${FAM}")   crosswalk lines: $(wc -l < "${CROSSWALK}")"

# ---- Build numeric pedigree + trio member lists ------------------------------
# Crosswalk: $1=UKB_x_y  $2=numeric geno ID
# Geno samples: $1=numeric ID (whitespace separated, col1==col2)
# Fam (6 col): FID IID PAT MAT SEX PHENO ; kid lines have PAT!=0 && MAT!=0
awk -v OFS='\t' \
    -v ped="${PEDIGREE}.raw" -v kids="${TRIO_KIDS}.raw" -v parents="${TRIO_PARENTS}.raw" '
	FILENAME==cw   { map[$1]=$2; next }
	FILENAME==geno { g[$1]=1; next }
	{
		pat=$3; mat=$4
		if (pat=="0" && mat=="0") next                 # parent-only line
		kid=$2
		if (!(kid in map) || !(pat in map) || !(mat in map)) { d_cw++; next }
		k=map[kid]; f=map[pat]; m=map[mat]
		if (!(k in g) || !(f in g) || !(m in g)) { d_geno++; next }
		print k, f, m > ped
		print k       > kids
		print f       > parents
		print m       > parents
		kept++
	}
	END {
		printf("kept trios: %d   dropped(no crosswalk): %d   dropped(not in geno): %d\n",
		       kept+0, d_cw+0, d_geno+0) > "/dev/stderr"
	}
' cw="${CROSSWALK}" geno="${GENO_SAMPLES}" "${CROSSWALK}" "${GENO_SAMPLES}" "${FAM}"

# Dedupe (a sample may be a parent in several trios); finalize.
sort -u "${PEDIGREE}.raw"    > "${PEDIGREE}"
sort -u "${TRIO_KIDS}.raw"   > "${TRIO_KIDS}"
sort -u "${TRIO_PARENTS}.raw" > "${TRIO_PARENTS}"
rm -f "${PEDIGREE}.raw" "${TRIO_KIDS}.raw" "${TRIO_PARENTS}.raw"

log "pedigree trios: $(wc -l < "${PEDIGREE}")   kids: $(wc -l < "${TRIO_KIDS}")   parents: $(wc -l < "${TRIO_PARENTS}")"
log "Step 0 done."
