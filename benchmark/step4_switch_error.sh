#!/bin/bash
# Step 4: measure phasing accuracy with the switch tool.
# switch derives each trio kid's true phase from its parents (in the validation
# BCF) via the pedigree, then compares it against the phased estimation.
# Outputs a set of *.txt.gz reports; we summarise overall SER and SER-by-freq.

source "$(dirname "${BASH_SOURCE[0]}")/config.sh"

have_bcf "${VALID_BCF}"  || { echo "Run step1 first."; exit 1; }
have_bcf "${PHASED_BCF}" || { echo "Run step3 first."; exit 1; }
have_bcf "${SITES_BCF}"  || { echo "Run step1 first."; exit 1; }
[[ -s "${PEDIGREE}" ]]   || { echo "Run step0 first."; exit 1; }

log "Running switch..."
"${SWITCH}" \
	--validation "${VALID_BCF}" \
	--estimation "${PHASED_BCF}" \
	--frequency  "${SITES_BCF}" \
	--pedigree   "${PEDIGREE}" \
	--region     "${CHR}" \
	--output     "${SER_PREFIX}" \
	--thread     "${THREADS}" \
	--log        "${TMP}/switch.chr${CHR}.log"

echo
echo "================= RESULTS (chr${CHR}) ================="
if [[ -s "${SER_PREFIX}.sample.switch.txt.gz" ]]; then
	zcat "${SER_PREFIX}.sample.switch.txt.gz" \
		| awk '{e+=$2; t+=$3} END{ if (t>0) printf("Overall switch error rate: %.4f%%  (%d errors / %d transitions)\n", e*100/t, e, t); else print "No transitions counted." }'
fi
echo
echo "Switch error rate by minor-allele-count bin (from *.frequency.switch.txt.gz):"
[[ -s "${SER_PREFIX}.frequency.switch.txt.gz" ]] && zcat "${SER_PREFIX}.frequency.switch.txt.gz"
echo "======================================================"
log "Step 4 done. Report files: ${SER_PREFIX}.*.txt.gz"
