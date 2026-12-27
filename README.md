# humann4_rxn_path_reprofile_fast

Mathematically exact, low-memory, high-throughput reaction & MetaCyc pathway re-profiling and 2-stage execution pipeline for **HUMAnN v4.0.0.alpha.1**.

## Why This Exists: Two Critical Bottlenecks in HUMAnN v4.0.0.alpha.1

### 1. Silent `utility_DEMO` Fallback Trap
In HUMAnN v4.0.0.alpha.1, passing `--utility-database /path/to/full_mapping_v4_alpha` with `--pathways metacyc` **does not override** `pathways database file 1`. Unless `--pathways-database <rxn_db>,<struct_db>` is explicitly passed, HUMAnN silently falls back to the bundled 74 KB `utility_DEMO/metacyc_reactions_level4ec_only.uniref.bz2`:

| Database | File Size | Reactions | Gene–Reaction Entries (`UniRef90` + `UniClust90`) |
|---|---:|---:|---:|
| Bundled `utility_DEMO` (silent default) | 74 KB | 8,725 | **21,974** |
| `full_mapping_v4_alpha` | 278 MB | 8,725 | **48,838,075** (**2,223×**) |

Because Bowtie2 (`chocophlan_EC_FILTERED.v4_alpha_bt`) and DIAMOND (`uniref90_annotated_v4_alpha_ec_filtered`) **already ran cleanly** against the full databases to produce `*_2_genefamilies.tsv`, **no sequence re-alignment is required** — only the `2_genefamilies.tsv → 3_reactions.tsv + 4_pathabundance.tsv` step needs to be re-run against the full MetaCyc mapping.

### 2. Severe Runtime, RAM, and NFS I/O Bottlenecks with the Full 278 MB Mapping DB
Directly passing the full 278 MB `metacyc_reactions_level4ec_only.uniref.bz2` to `humann` causes three compounding bottlenecks:
1. **Per-bug full-DB scan**: `humann.quantify.modules` loops over all **48,838,075** gene–reaction entries for *every* stratified SGB (~1,800–4,000 bugs per gut metagenome), even though a single fecal sample contains only ~30K–150K unique gene families (**~280×–755× smaller**).
2. **Memory explosion (~6–8 GB RAM per worker)**: Loading the 278 MB reaction DB inside every single-thread worker makes multi-worker parallelism (`24–40` workers/node) infeasible.
3. **MinPath NFS metadata stalls**: MinPath (`glpsol`) spawns ~800–1,500 subprocesses per sample, creating and deleting ~4,000 small temporary files inside `--output`. On shared network storage (NFS/Lustre), this alone can stall a sample for 30+ minutes.

---

## How It Works (Zero Approximation)

Both scripts in this repository eliminate all three bottlenecks with **exact mathematical equivalence**:

1. **Per-sample exact reaction DB trimming**: Every gene family absent from a sample's `*_2_genefamilies.tsv` has abundance `0` and contributes identically `0` to every reaction score, `UNGROUPED`, MinPath, and gap-fill. Trimming each reaction line (`col0 = reaction`, `col1 = EC`, `col2+ = all gene IDs`, preserving **both `UniRef90_*` and `UniClust90_*`**) down to only the genes present in that sample shrinks the DB **median 280×** (48.8M → ~175K entries) and cuts per-worker RAM **~60×** (~6–8 GB → ~100 MB).
2. **Node-local scratch execution (`/tmp`)**: Stage 2 runs `humann` inside a per-sample temporary directory under local `/tmp`, eliminating thousands of NFS metadata operations per sample, then atomically publishes (`*.part` → `mv`) only the final `*_3_reactions.tsv`, `*_4_pathabundance.tsv`, and log files back to network storage.
3. **2-stage from-scratch pipeline (`run_humann4a_vOct24.sh`)**:
   - **Stage 1 (`FASTQ → 2_genefamilies.tsv`)**: Runs Bowtie2 + DIAMOND with a 1-line dummy reactions DB and `--minpath off --gap-fill off` (0 RAM overhead for pathways DB; passes Stage 1 pathway step in <1 s).
   - **Stage 2 (`2_genefamilies.tsv → 3_reactions.tsv + 4_pathabundance.tsv`)**: Streams `metacyc_reactions_level4ec_only.uniref.bz2` line-by-line (<30 MB RAM) to build the per-sample trimmed reaction file and runs HUMAnN on local `/tmp`. Automatically resumes at Stage 2 if `*_2_genefamilies.tsv` already exists.

---

## Empirical Validation & Benchmarks (`PRJNA1023797`, *n* = 499 Human Fecal Metagenomes)

### Recovery from `utility_DEMO` & Single-Sample Speedup

![Recovery from utility_DEMO and single-sample speedup](figures/fig1_bug_recovery_and_speedup.png)

| Benchmark Metric (`PRJNA1023797`, *n* = 499) | `utility_DEMO` (74 KB) | `full_mapping_v4_alpha` (278 MB) via `reprofile_humann4_fast.py` | Improvement |
|---|---:|---:|---:|
| Reaction DB gene entries | 21,974 | 48,838,075 | **2,223×** |
| MetaCyc pathways detected (cohort) | ~200 (198 core) | **638** (median **462**/sample, range 235–574) | **~3.2×** |
| Stratified output rows (`merged.tsv`) | 2,023 | **83,333** (2,765 unique SGBs) | **41.2×** |
| Functional abundance integrated (`pwy / (pwy + UNINTEGRATED)`) | **4.3%** (median) | **44.9%** (IQR 44.0%–45.6%) | **10.4×** |
| All-zero failed pathway samples | 3 (`SRR26276161`, `6276`, `6613`) | **0** (recovered to 435, 451, 439 pathways) | **100% recovered** |
| `SRR26276613` wall time (1 thread) | — | **64.0 min** (full DB, NFS) → **11.5 min** (fast, `/tmp`) | **5.6× faster** |
| RAM per worker | — | ~6–8 GB (full DB) → **~100 MB** (trimmed DB) | **~60× less RAM** |

### Cohort Scalability & Numerical Exactness Verification

![Batch scalability and numerical exactness verification](figures/fig2_scalability_and_exactness.png)

1. **Cohort throughput (`PRJNA1023797`, *n* = 499, 24 workers × 1 thread)**:
   - **499 / 499 completed, 0 failures** in **12.6 hours** total wall time (`45,399 s`).
   - Per-sample DB compression: **median 280×** (`174,572` entries/sample vs `48,838,075` full DB; range `132×–4,976×`).
   - Per-sample runtime: **median 35.1 min** (IQR `29.6–40.3 min`, range `3.5–64.2 min`).
2. **Bit-level exactness vs unmodified full 278 MB DB (`SRR26276613`)**:
   - **5,200 / 5,200** output rows identical (`key_diff = 0`, 0 missing or extra pathways/SGBs).
   - Maximum relative difference across all 5,200 rows: **`3.519 × 10⁻¹⁵`** (IEEE-754 float64 summation rounding noise from Python hash iteration order).
3. **1-step `FASTQ` vs 2-step `2_genefamilies.tsv` equivalence (`SRR26276155`)**:
   - **43,448 / 43,448** reactions (`key_diff = 0`) and **713 / 713** pathways (`key_diff = 0`).
   - Every reaction, pathway, `UNGROUPED`, and `UNINTEGRATED` value scales by an **exact per-sample constant** (`0.1473726724` for `SRR26276155` = `1,000,000 / sum(RPKs)`), because HUMAnN 4a writes `2_genefamilies.tsv` in `Adjusted CPMs` whereas 1-step `FASTQ` computes `3_reactions`/`4_pathabundance` from un-normalized RPKs. Meanwhile, `UNMAPPED` stays on raw read scale (`ratio = 1.0000000000`).

---

## Downstream Normalization Note (Important!)

Because `2_genefamilies.tsv → 3_reactions.tsv + 4_pathabundance.tsv` places all mapped features on the **`Adjusted CPMs`** scale while `UNMAPPED` remains on the **raw read count** scale:

1. **Always remove `UNMAPPED` and `UNINTEGRATED`** (or `UNMAPPED` and `UNGROUPED` for reactions) before downstream normalization.
   - If using `humann_renorm_table`, **always pass `--special n`** (never include `UNMAPPED` in the denominator).
2. **TSS / relative abundance / pathway-only CPM / CLR (after TSS)** are **100% mathematically identical** between 1-step (raw RPKs) and 2-step (`Adjusted CPMs`), because the per-sample constant $c_j$ cancels out completely:
   $$\frac{c_j \cdot p_i}{\sum_k c_j \cdot p_k} = \frac{p_i}{\sum_k p_k}$$
3. **Never mix** 1-step `FASTQ` outputs (raw RPK scale) and 2-step `2_genefamilies` outputs (`Adjusted CPMs` scale) in the same cohort without per-sample TSS normalization first.
4. **Stratified vs unstratified tables**: Never normalize stratified (`|`) and unstratified rows together in the same denominator (both to avoid double-counting and because $\sum_b \text{pwy}|b \le \text{pwy}_{\text{unstratified}}$ under HUMAnN's smooth-minimum pathway quantification).

---

## Requirements

- Linux (POSIX `fork` recommended for shared read-only index memory in `reprofile_humann4_fast.py`)
- `humann` v4.0.0.alpha.1 (tested in Python 3.12 conda environment)
- Full HUMAnN 4 alpha mapping database (`full_mapping_v4_alpha/` containing the 278 MB `metacyc_reactions_level4ec_only.uniref.bz2` and `metacyc_pathways_structured_filtered_v24_subreactions`)
- Node-local scratch space (`/tmp`, ~20–50 MB per active worker)

---

## Usage

### 1. Re-profile Existing Cohorts from `*_2_genefamilies.tsv` (`reprofile_humann4_fast.py`)

Use this when you already have `*_2_genefamilies.tsv` from an earlier HUMAnN 4 alpha run (no Bowtie2/DIAMOND re-alignment needed). Works for both **nested** (`<base>/<sample>/<sample>_2_genefamilies.tsv`) and **flat** (`<base>/*_2_genefamilies.tsv` or `*_genefamilies.tsv`) layouts.

```bash
conda activate humann_v4.0.0a1

FULL_DB="/path/to/humann_v4_alpha/full_mapping_v4_alpha"
BASE="/path/to/humann4a_output"
OUT_DIR="/path/to/humann4a_fulldb_reprofiled"

# Optional: quick 1-sample verification first
python3 reprofile_humann4_fast.py \
  --genefamilies-glob "${BASE}/*/*_2_genefamilies.tsv" \
  --full-db "${FULL_DB}" \
  --out-dir "${OUT_DIR}_test" \
  --workers 1 \
  --only SAMPLE_ID

# Full cohort batch run (always quote --genefamilies-glob!)
# For flat directory layout, use "${BASE}/*_2_genefamilies.tsv"
nohup python3 reprofile_humann4_fast.py \
  --genefamilies-glob "${BASE}/*/*_2_genefamilies.tsv" \
  --full-db "${FULL_DB}" \
  --out-dir "${OUT_DIR}" \
  --workers 24 \
  > "${OUT_DIR}_run.log" 2>&1 &
```

> **Resume safety**: Interrupted runs automatically `SKIP` completed samples (`>200` bytes `*_4_pathabundance.tsv`) on restart. Pass `--overwrite` to force recomputation.

#### Merge Tables (Stratified + Unstratified)
```bash
# Pathways (stratified + unstratified)
humann_join_tables \
  -i "${OUT_DIR}/samples" \
  -o "${OUT_DIR}/cohort_humann4_pathabundance_fulldb_merged.tsv" \
  --file_name 4_pathabundance

# Unstratified pathways only (recommended for pathway-level TSS/CLR)
grep -v '|' "${OUT_DIR}/cohort_humann4_pathabundance_fulldb_merged.tsv" \
  > "${OUT_DIR}/cohort_humann4_pathabundance_fulldb_notax.tsv"

# Reactions (also generated automatically in samples/)
humann_join_tables \
  -i "${OUT_DIR}/samples" \
  -o "${OUT_DIR}/cohort_humann4_reactions_fulldb_merged.tsv" \
  --file_name 3_reactions
```

---

### 2. From-Scratch 2-Stage Pipeline for New Cohorts (`run_humann4a_vOct24.sh`)

No file editing is needed: every setting is a CLI flag with an environment variable fallback (**CLI flag > environment variable > default**). Flags may come in any order, as `--flag value` or `--flag=value`. Run `./run_humann4a_vOct24.sh --help` for the full list.

`samples.txt` holds one sample ID per line (blank lines and `#` comments are ignored).

```bash
conda activate humann_v4.0.0a1
chmod +x run_humann4a_vOct24.sh

# Settings shared by the examples below. Exported variables work in place of the flags.
export NUCLEOTIDE_DB="/path/to/humann_v4_alpha/chocophlan_EC_FILTERED.v4_alpha_bt"      # --nucleotide-db
export PROTEIN_DB="/path/to/humann_v4_alpha/uniref90_annotated_v4_alpha_ec_filtered"    # --protein-db
export PATH_DB="/path/to/humann_v4_alpha/full_mapping_v4_alpha"                         # --full-db

OUT_DIR="/path/to/humann4a_output"
CLEAN_DIR="/path/to/cleanifier"
MPA_PROFILE="/path/to/metaphlan/{S}.profiled.tsv"     # {S} = sample ID; made with -t rel_ab_w_read_stats
```

#### Single-sample test
```bash
./run_humann4a_vOct24.sh --one SAMPLE_ID \
  --out-dir "${OUT_DIR}" \
  --input-mode cleanifier --layout se --input-dir "${CLEAN_DIR}" \
  --mpa-profile "${MPA_PROFILE}"
```

#### Native parallel batch (24 workers × 1 thread, no Slurm needed)
```bash
nohup ./run_humann4a_vOct24.sh samples.txt \
  --out-dir "${OUT_DIR}" \
  --input-mode cleanifier --layout se --input-dir "${CLEAN_DIR}" \
  --mpa-profile "${MPA_PROFILE}" \
  --workers 24 --threads 1 --memory-use minimum \
  > humann4a_run.log 2>&1 &
```

- Leave out `--workers` to process the samples one after another.
- Each worker logs to `<out-dir>/logs/workers/worker_wNN.log`, and each sample to `<out-dir>/logs/<sample>.humann.log`.
- **Resume**: repeat the same command. Completed samples are skipped, samples with `*_2_genefamilies.tsv` resume at Stage 2, and interrupted ones start again.
- **Stop**: `Ctrl-C`, or `kill <PID>` of the parent process. It stops every worker along with its `humann` processes and removes their temporary files.
- Exit status is `0` only if every sample in the list is done or skipped.
- Each active worker needs room in `--tmp-dir` (default `<out-dir>/.merge_tmp`) for one uncompressed FASTQ.

> **One pool per output directory**: `--workers N` clears the listed samples' claims when it starts. Do not start it while another pool or `--worker` job is using the same `--out-dir`.

#### Input paths

| `--input-mode` | `--layout` | Files expected in `--input-dir` |
|---|---|---|
| `cleanifier` (default) | `se` (default) | `{S}.clean_keep.fq.gz` |
| `cleanifier` | `pe` | `{S}.clean_1_keep.fq.gz`, `{S}.clean_2_keep.fq.gz` |
| `kneaddata` | `se` | `{S}/{S}_kneaddata.fastq` |
| `kneaddata` | `pe` | `{S}/{S}_1_kneaddata_paired_1.fastq`, `{S}/{S}_1_kneaddata_paired_2.fastq` |

For any other naming scheme, pass path patterns containing `{S}` (plain or `.gz` FASTQ). They replace `--input-mode` and `--input-dir`:

```bash
./run_humann4a_vOct24.sh samples.txt \
  --out-dir "${OUT_DIR}" \
  --layout pe \
  --r1-pattern "/path/to/fastq/{S}_R1.fastq.gz" \
  --r2-pattern "/path/to/fastq/{S}_R2.fastq.gz" \
  --mpa-profile "${MPA_PROFILE}" \
  --workers 24
```

For single-end reads, use `--layout se` with `--r1-pattern` only.

If all data sits under one base directory, `--wd DIR` supplies the defaults: `DIR/cleanifier` or `DIR/kneaddata_out` for reads, `DIR/mpa41_vOct22_202403/profile/{S}.mpa41_vOct22_202403.profiled.tsv` for profiles, and `DIR/humann4a_vOct24_EC` for output (rename the last with `--version`).

#### Multi-worker pool on Slurm / HPC (`--worker`)
Any number of `--worker` jobs, on any number of nodes, can share one sample list and output directory. Each claims the next unclaimed sample. With `--budget`, a worker stops claiming once less than `--min-time-left` minutes (default 480) remain.

```bash
# Clear claims left by an earlier run, once, before submitting (not while workers are running)
./run_humann4a_vOct24.sh --reset samples.txt --out-dir "${OUT_DIR}"

# 24 single-thread workers with a 24 h limit; sbatch passes the exported database paths along
sbatch --array=1-24 --cpus-per-task=1 --time=24:00:00 \
  run_humann4a_vOct24.sh --worker samples.txt \
  --out-dir "${OUT_DIR}" \
  --input-mode cleanifier --layout se --input-dir "${CLEAN_DIR}" \
  --mpa-profile "${MPA_PROFILE}" \
  --threads 1 --budget 1440 --min-time-left 480
```

#### Progress, reset, and summary
These need only `--out-dir` (or `--wd`), not HUMAnN, the databases or the input files.

```bash
./run_humann4a_vOct24.sh --pending samples.txt --out-dir "${OUT_DIR}"   # samples not complete yet
./run_humann4a_vOct24.sh --reset   samples.txt --out-dir "${OUT_DIR}"   # clear claims and statuses
./run_humann4a_vOct24.sh --collect --out-dir "${OUT_DIR}"               # logs/summary.tsv + done/skip/fail tally
```

`--workers N` runs the `--collect` step by itself at the end.

Built-in safety guards in `run_humann4a_vOct24.sh`:
- Explicitly passes `--pathways-database` (reactions from `--rxn-db`, structure from `--struct-db`; both default to the files in `--full-db`) and refuses to start if either path is missing, empty, or contains `utility_DEMO`.
- Keeps Stage 1 dummy outputs isolated in `.stage1_tmp` so `outputs_complete` can never false-pass on incomplete runs.
- Preserves both Stage 1 (`${ID}_0.log`, Bowtie2/DIAMOND alignment stats) and Stage 2 (`${ID}_stage2_0.log`, pathway stats) HUMAnN logs.
- Automatically resumes at Stage 2 if `${ID}_2_genefamilies.tsv` already exists.
- Emits a clear `WARN` if a sample finishes with zero quantified MetaCyc pathways beyond `UNMAPPED`/`UNINTEGRATED`.

---

## Repository Structure

```text
.
├── README.md
├── LICENSE
├── reprofile_humann4_fast.py          # Fast exact batch re-profiler from *_2_genefamilies.tsv
├── run_humann4a_vOct24.sh             # 2-stage from-scratch HUMAnN 4 alpha pipeline
├── scripts/
│   └── make_benchmark_figures.R       # Reproducible R/ggplot2 figure generation script
└── figures/
    ├── fig1_bug_recovery_and_speedup.png
    └── fig2_scalability_and_exactness.png
```

## License

MIT License — see [LICENSE](LICENSE).
