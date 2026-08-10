# SHAPEIT5 phasing benchmark — UK Biobank Freeze 470 (chr20)

Local, trio-based accuracy benchmark for `phase_common` + `phase_rare` on the
UKB exome+array data. The cohort is phased with trio **parents held out**, and
each trio kid's phased haplotypes are validated against the phase derived from
its parents (Mendelian truth) with the `switch` tool. Accuracy is reported as
**switch error rate (SER)**, overall and stratified by minor-allele count.

## Layout

| File | What it does |
|------|--------------|
| `config.sh` | All paths and parameters (chr, threads, MAF cutoff, `N_SAMPLES`, data locations). Sourced by every step. |
| `step0_fetch_and_pedigree.sh` | Fetch the `.fam` + ID crosswalk from DNAnexus, translate pedigree IDs to genotype IDs, emit `pedigree.chr20.txt` and trio member lists. |
| `step1_prepare_data.sh` | With **plink2 on the per-chr PGEN** fileset: **remove mask-based `GI-ROLLUP` pseudo-variants**, split into estimation input (minus parents) and validation (trio kids+parents), all in PGEN; **export to BCF only at the end**, then build a sites BCF (AC/AN). |
| `step2_phase_common.sh` | `phase_common` on common variants → haplotype scaffold. |
| `step3_phase_rare.sh` | `phase_rare` per coordinate chunk onto the scaffold, then `bcftools concat`. |
| `step4_switch_error.sh` | `switch` → SER report; prints overall SER and SER-by-frequency. |
| `run_all.sh` | Runs step0 → step4. |
| `tmp/` | All intermediate + output data (git-ignored, **safe to delete**). |

## Usage

```bash
cd benchmark
bash run_all.sh            # full pipeline
# or step by step:
bash step0_fetch_and_pedigree.sh
...
```

Every step is **resumable**: outputs that already exist (indexed BCFs) are
skipped, so an interrupted run continues where it stopped.

### Dataset size

`config.sh` sets the total number of samples in the benchmark dataset:

```bash
N_SAMPLES=50000   # total dataset size; all trio members always kept, topped up to this
                  # set N_SAMPLES=0 for the full ~469K cohort
```

All 957 trios (2,805 members) are always retained so the trio validation works;
the remaining slots are filled with other cohort samples. Full-cohort chr20
phasing (`N_SAMPLES=0`) is multi-hour and memory-heavy, so keeping a smaller
dataset (e.g. 50K) is the default. After changing `N_SAMPLES`, delete the
step1/2/3 outputs in `tmp/` (or the whole `tmp/`) so they regenerate.

## Requirements

- Built binaries: `phase_common`, `phase_rare`, `ligate`, `switch` (already in the repo).
- `plink2` (path set in `config.sh`) for step1 data management; `bcftools` on `PATH`.
- `dx` authenticated (for step0 fetches).
- Disk: use the EFS mount (`tmp/` lives there) — local `/` is too small.

## Notes / risks

- **Memory:** `phase_common` at full cohort on 61 GB is the main OOM risk. If it
  fails, run it over 2–3 overlapping common chunks and stitch with `ligate`
  (pattern in `tasks/phasingUKB_200k_release/autosomes/`).
- **Pedigree in phasing:** intentionally *not* used for the accuracy run —
  passing `--pedigree` to `phase_*` would leak parental phase into the kids and
  invalidate the trio validation.
- **ID spaces:** the pedigree uses pVCF IDs (`UKB_x_y`); genotypes use numeric
  IDs. Step0 translates via the DNAnexus crosswalk
  `UKB_FreezeNNN_OQFE.sample_ArrayRGCpID.txt`.
