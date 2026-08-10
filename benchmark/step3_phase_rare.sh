#!/bin/bash
# Step 3: phase rare variants onto the common scaffold, in coordinate chunks
# (bounds memory for the full cohort), then concatenate into one phased BCF.
#   --input-region : the chunk actually written out
#   --scaffold-region : the chunk + a buffer on each side (must contain input-region)

source "$(dirname "${BASH_SOURCE[0]}")/config.sh"

have_bcf "${INPUT_BCF}"    || { echo "Run step1 first."; exit 1; }
have_bcf "${SCAFFOLD_BCF}" || { echo "Run step2 first."; exit 1; }

# chr20 (b38) coordinate bounds and chunking parameters
CHR_LEN=64444167
CHUNK_SIZE=15000000     # ~5 chunks
BUFFER=3000000          # 3 Mb scaffold buffer each side

# ---- Generate chunk table: IDX  input-region  scaffold-region ----------------
if [[ ! -s "${CHUNKS}" ]]; then
	log "Generating chunk table for chr${CHR}..."
	awk -v chr="${CHR}" -v L="${CHR_LEN}" -v C="${CHUNK_SIZE}" -v B="${BUFFER}" 'BEGIN{
		idx=0
		for (s=1; s<=L; s+=C) {
			e=s+C-1; if (e>L) e=L
			ss=s-B; if (ss<1) ss=1
			se=e+B; if (se>L) se=L
			printf("%d\t%s:%d-%d\t%s:%d-%d\n", idx, chr, s, e, chr, ss, se)
			idx++
		}
	}' > "${CHUNKS}"
fi
log "Chunks:"; cat "${CHUNKS}"

# ---- Phase each chunk --------------------------------------------------------
while read -r IDX IRG SRG; do
	OUT="${TMP}/chr${CHR}.rare.${IDX}.bcf"
	if have_bcf "${OUT}"; then
		log "chunk ${IDX} exists, skipping."
		continue
	fi
	log "phase_rare chunk ${IDX}  input=${IRG}  scaffold=${SRG}"
	"${PHASE_RARE}" \
		--input "${INPUT_BCF}" \
		--scaffold "${SCAFFOLD_BCF}" \
		--map "${GMAP}" \
		--input-region "${IRG}" \
		--scaffold-region "${SRG}" \
		--output "${OUT}" \
		--thread "${THREADS}" \
		--log "${TMP}/phase_rare.chr${CHR}.${IDX}.log"
	bcftools index --threads "${THREADS}" "${OUT}"
done < "${CHUNKS}"

# ---- Concatenate chunks ------------------------------------------------------
if have_bcf "${PHASED_BCF}"; then
	log "Phased BCF exists, skipping concat."
else
	log "Concatenating chunks..."
	# order chunks by IDX
	mapfile -t PARTS < <(awk '{print "'"${TMP}"'/chr'"${CHR}"'.rare."$1".bcf"}' "${CHUNKS}")
	bcftools concat -n --threads "${THREADS}" -Ob -o "${PHASED_BCF}" "${PARTS[@]}"
	bcftools index --threads "${THREADS}" "${PHASED_BCF}"
fi

log "Step 3 done. Phased sites: $(bcftools view -H "${PHASED_BCF}" | wc -l)"
