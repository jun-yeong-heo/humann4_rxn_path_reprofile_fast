#!/usr/bin/env bash
#
# QC'd / host-removed FASTQ + MetaPhlAn profile -> HUMAnN 4.0 alpha  |  Illumina, fecal metagenome
# Prescreen and nucleotide index are bypassed, so the taxonomic profile is a required input.
#
#   conda activate humann_v4.0.0a
#
# Everything is configured from the command line or the environment; there is nothing to edit
# in this file. A CLI flag wins over its environment variable, which wins over the default.
# Run with --help for the full list.
#
# Input layout is selected by --input-mode and --layout:
#   kneaddata + pe : ${KNEAD_DIR}/${sample}/${sample}_1_kneaddata_paired_{1,2}.fastq
#   kneaddata + se : ${KNEAD_DIR}/${sample}/${sample}_kneaddata.fastq
#   cleanifier + pe: ${CLEAN_DIR}/${sample}.clean_{1,2}_keep.fq.gz
#   cleanifier + se: ${CLEAN_DIR}/${sample}.clean_keep.fq.gz
# Any other naming scheme goes through --r1-pattern (and --r2-pattern for pe).
#
# HUMAnN takes a single read file, so paired input is concatenated into a temporary
# uncompressed FASTQ that is deleted as soon as Stage 1 finishes.
#
# Each sample runs in two stages:
#   Stage 1  FASTQ -> 2_genefamilies, with a one-line dummy reactions database so that the
#            full one is never loaded next to the alignments.
#   Stage 2  2_genefamilies -> 3_reactions + 4_pathabundance, against a reactions database
#            filtered down to this sample. It runs under LOCAL_TMP_ROOT, because MinPath
#            creates and deletes thousands of small files that stall network storage.
# A sample that already has 2_genefamilies resumes at Stage 2 and needs no reads or profile.
#
# Scale: 3_reactions and 4_pathabundance are computed from 2_genefamilies, so they are on
# its "Adjusted CPMs" scale, while UNMAPPED stays on the raw read scale.
#
# Usage (options omitted):
#   ./run_humann4a_vOct24.sh samples.txt                     every sample, one after another
#   ./run_humann4a_vOct24.sh samples.txt --workers N         every sample, N at a time
#   ./run_humann4a_vOct24.sh --one SAMPLE                    a single sample
#   ./run_humann4a_vOct24.sh --worker LIST [--budget MIN]    claim and process until done
#   ./run_humann4a_vOct24.sh --pending LIST                  print samples still to do
#   ./run_humann4a_vOct24.sh --reset LIST                    clear claims and statuses
#   ./run_humann4a_vOct24.sh --collect                       build summary.tsv and tally
#
# LIST / samples.txt : one sample ID per line. Blank lines and '#' comments are ignored.
#
# Nothing here knows about a scheduler. --worker is the mode a batch system calls: several
# workers run against the same list, each claiming the next unclaimed sample, so a worker
# that draws a slow sample simply handles fewer of them. --budget caps a worker's wall
# time in minutes; it stops claiming once less than --min-time-left of that remains.
# --workers N starts N such workers on this machine and waits for them. It clears the list's
# claims first, so it must not run while other workers are using the same output directory.
#
# Exit status of --one: 0 done, 1 skipped, 2 failed.
# Exit status of --workers N (N > 1): 0 every sample done or skipped, 1 otherwise.
#
set -o errexit
set -o nounset
set -o pipefail

START_EPOCH="$(date +%s)"

# ─────────────────────────────────────────────────────────────
# CONFIG
#   Environment variable if set, default otherwise; the CLI flags parsed below override both.
#   Paths left empty here are derived from WD, OUTPUT_DIR or PATH_DB after parsing.
# ─────────────────────────────────────────────────────────────
WD="${WD:-}"
VERSION="${VERSION:-humann4a_vOct24_EC}"
OUTPUT_DIR="${OUTPUT_DIR:-}"              # ${WD}/${VERSION}
TMP_DIR="${TMP_DIR:-}"                    # ${OUTPUT_DIR}/.merge_tmp ; holds the concatenated read file of the sample in flight

# Stage 2 scratch space. Keep it on a node-local disk: MinPath's small temp files are the
# reason it exists. Each sample gets its own subdirectory, deleted when the sample ends.
LOCAL_TMP_ROOT="${LOCAL_TMP_ROOT:-/tmp/humann4_stage2_${USER:-$(id -un)}}"

# ── input source ───────────────────────────────────────────
INPUT_MODE="${INPUT_MODE:-cleanifier}"    # kneaddata | cleanifier
LAYOUT="${LAYOUT:-se}"                    # pe | se
KNEAD_DIR="${KNEAD_DIR:-}"                # ${WD}/kneaddata_out
CLEAN_DIR="${CLEAN_DIR:-}"                # ${WD}/cleanifier
INPUT_DIR=""                              # --input-dir only: stands for whichever of the two INPUT_MODE uses

#   Custom FASTQ paths, with {S} replaced by the sample ID. When R1_PATTERN is set, the
#   INPUT_MODE directories and file names are not used at all.
R1_PATTERN="${R1_PATTERN:-}"
R2_PATTERN="${R2_PATTERN:-}"

# ── taxonomic profile ──────────────────────────────────────
#   {S} is replaced with the sample ID. Required: --bypass-prescreen means HUMAnN has no
#   other way to decide which pangenomes to align against, and HUMAnN 4 alpha needs the
#   read counts, so the profile must come from a MetaPhlAn run with -t rel_ab_w_read_stats.
#   The default under WD is where run_mpa41_vOct24.sh writes its profiles.
MPA_PROFILE_PATTERN="${MPA_PROFILE_PATTERN:-}"

# ── databases ──────────────────────────────────────────────
NUCLEOTIDE_DB="${NUCLEOTIDE_DB:-}"        # .../chocophlan_EC_FILTERED.v4_alpha_bt
PROTEIN_DB="${PROTEIN_DB:-}"              # .../uniref90_annotated_v4_alpha_ec_filtered
PATH_DB="${PATH_DB:-}"                    # .../full_mapping_v4_alpha

#   HUMAnN 4.0 alpha does NOT derive the pathways database from --utility-database: left
#   unset, it silently falls back to the tiny bundled utility_DEMO reactions file and finds
#   almost no pathways. Both files are therefore passed explicitly via --pathways-database.
#   They default to the files inside PATH_DB, but PATHWAYS_RXN_DB can point at e.g. a
#   cohort-prefiltered reaction database (.bz2, .gz or plain text). HUMAnN never reads this
#   file itself: Stage 2 filters it per sample and passes the result.
PATHWAYS_RXN_DB="${PATHWAYS_RXN_DB:-}"
PATHWAYS_STRUCT_DB="${PATHWAYS_STRUCT_DB:-}"

# Samples processed at the same time in batch mode.
WORKERS="${WORKERS:-1}"

# Threads per sample. A batch system can align this with whatever it reserved without the
# value being written in two places.
THREADS="${THREADS:-1}"

# minimum keeps the translated-search database on disk, maximum loads it. maximum is
# faster but its peak depends on sequencing depth, so it needs a measured memory ceiling
# wherever one is enforced. minimum is the default because many single-thread workers
# share one node, and their peaks add up: forty copies of a loaded database do not fit
# where one would.
MEMORY_USE="${MEMORY_USE:-minimum}"       # minimum | maximum

# A worker stops claiming new samples once less than MIN_TIME_LEFT_MIN is left of its
# BUDGET_MIN, so it does not start a sample it cannot finish. Set it a little above the
# longest single sample seen so far. Without a budget a worker keeps going.
BUDGET_MIN="${BUDGET_MIN:-}"
MIN_TIME_LEFT_MIN="${MIN_TIME_LEFT_MIN:-480}"

WORKER_ID="${WORKER_ID:-$$}"              # labels a worker's log lines

# HUMAnN 4 alpha output basenames, as ${sample}_<name>.tsv. The numeric prefixes are part
# of the name, and v4 emits a reactions table where v3 emitted pathcoverage.
# The summary counts the first, second and third entry in that order.
OUTPUT_FILES=("2_genefamilies" "3_reactions" "4_pathabundance")
# ─────────────────────────────────────────────────────────────

usage() {
    cat <<'EOF'
Usage:
  run_humann4a_vOct24.sh samples.txt [options]      every sample (N at a time with --workers N)
  run_humann4a_vOct24.sh --one SAMPLE [options]     a single sample
  run_humann4a_vOct24.sh --worker LIST [options]    claim samples from LIST until none are left
  run_humann4a_vOct24.sh --pending LIST [options]   print the samples that are not complete yet
  run_humann4a_vOct24.sh --reset LIST [options]     clear claims and statuses of the samples
  run_humann4a_vOct24.sh --collect [options]        build logs/summary.tsv and print the tally

QC'd FASTQ + MetaPhlAn profile -> HUMAnN 4.0 alpha gene families, reactions and pathways.

Options come in any order, as "--flag value" or "--flag=value". Each one overrides the
environment variable in [brackets], which overrides the default. {S} stands for the sample ID.

Mode (exactly one):
  samples.txt | --samples FILE  batch over a sample list: one ID per line, '#' for comments
  --one SAMPLE | --worker LIST | --pending LIST | --reset LIST | --collect
  -h, --help                    show this help and exit

Paths and output (--pending, --reset and --collect need nothing beyond these):
  --wd DIR              [WD] base directory that the "WD/..." defaults below derive from
  --version NAME        [VERSION] output subfolder under WD (default: humann4a_vOct24_EC)
  --out-dir DIR         [OUTPUT_DIR] output directory (default: WD/VERSION); this or --wd is required
  --tmp-dir DIR         [TMP_DIR] temporary merged FASTQ files (default: OUTPUT_DIR/.merge_tmp)
  --local-tmp DIR       [LOCAL_TMP_ROOT] node-local Stage 2 scratch (default: /tmp/humann4_stage2_USER)

Input reads:
  --input-mode MODE     [INPUT_MODE] cleanifier | kneaddata (default: cleanifier)
  --layout LAYOUT       [LAYOUT] se | pe (default: se)
  --input-dir DIR       input directory of the selected --input-mode
  --clean-dir DIR       [CLEAN_DIR] cleanifier directory (default: WD/cleanifier)
  --knead-dir DIR       [KNEAD_DIR] kneaddata directory (default: WD/kneaddata_out)
  --r1-pattern PATTERN  [R1_PATTERN] custom FASTQ path (plain or .gz) containing {S}; replaces
                        the --input-mode directory and file names
  --r2-pattern PATTERN  [R2_PATTERN] custom R2 path containing {S}, for --layout pe

Taxonomic profile:
  --mpa-profile PATTERN [MPA_PROFILE_PATTERN] MetaPhlAn rel_ab_w_read_stats profile containing {S}
                        (default: WD/mpa41_vOct22_202403/profile/{S}.mpa41_vOct22_202403.profiled.tsv)

Databases:
  --nucleotide-db DIR   [NUCLEOTIDE_DB] ChocoPhlAn directory (required)
  --protein-db DIR      [PROTEIN_DB] UniRef90 DIAMOND directory (required)
  --full-db DIR         [PATH_DB] full_mapping_v4_alpha directory (required); alias: --utility-db
  --rxn-db FILE         [PATHWAYS_RXN_DB] reactions database, .bz2, .gz or plain text
                        (default: PATH_DB/metacyc_reactions_level4ec_only.uniref.bz2)
  --struct-db FILE      [PATHWAYS_STRUCT_DB] pathway structure database
                        (default: PATH_DB/metacyc_pathways_structured_filtered_v24_subreactions)

Compute and workers:
  --workers N           [WORKERS] samples processed in parallel in batch mode (default: 1)
  --threads N           [THREADS] humann --threads per sample (default: 1);
                        alias: --threads-per-worker
  --memory-use MODE     [MEMORY_USE] minimum | maximum (default: minimum)
  --budget MIN          [BUDGET_MIN] wall time of a worker in minutes (default: unlimited);
                        used by --worker and by --workers N > 1
  --min-time-left MIN   [MIN_TIME_LEFT_MIN] stop claiming below this much remaining budget
                        (default: 480)
  --worker-id ID        [WORKER_ID] label for a worker's log lines (default: process ID)

--workers N > 1 clears the list's claims before it starts, so an interrupted run resumes when
the same command is repeated. Do not start it while other workers use the same output directory.

Examples:
  # 24 single-thread samples at a time, default folder layout under --wd
  run_humann4a_vOct24.sh samples.txt --wd /data/ProcessedData \
      --nucleotide-db /db/chocophlan_EC_FILTERED.v4_alpha_bt \
      --protein-db /db/uniref90_annotated_v4_alpha_ec_filtered \
      --full-db /db/full_mapping_v4_alpha \
      --workers 24 --threads 1

  # one paired-end sample with custom file names
  run_humann4a_vOct24.sh --one SAMPLE_ID --out-dir /data/humann4a --layout pe \
      --r1-pattern '/data/fastq/{S}_R1.fastq.gz' --r2-pattern '/data/fastq/{S}_R2.fastq.gz' \
      --mpa-profile '/data/mpa/{S}.profiled.tsv' \
      --nucleotide-db /db/chocophlan_EC_FILTERED.v4_alpha_bt \
      --protein-db /db/uniref90_annotated_v4_alpha_ec_filtered \
      --full-db /db/full_mapping_v4_alpha

  # what is left to do
  run_humann4a_vOct24.sh --pending samples.txt --wd /data/ProcessedData
EOF
}

die() {  # $1=message
    echo "ERROR: $1" >&2
    exit 1
}

# ── command line ───────────────────────────────────────────
MODE=""; MODE_ARG=""; SAMPLE_LIST=""; ONE_SAMPLE=""
set_mode() {  # $1=mode  $2=the argument that selected it
    [[ -z "$MODE" ]] || die "only one mode or sample list can be given (got: $MODE_ARG and $2)"
    MODE="$1"; MODE_ARG="$2"
}

[[ $# -gt 0 ]] || { usage >&2; exit 1; }
while [[ $# -gt 0 ]]; do
    # --flag=value carries its value along, --flag value has it in the next argument.
    OPT="$1"; shift
    if [[ "$OPT" == --*=* ]]; then
        VAL="${OPT#*=}"; OPT="${OPT%%=*}"; VAL_INLINE=1
    else
        VAL="${1:-}"; VAL_INLINE=0
    fi

    case "$OPT" in
        # These take no value and go straight on to the next argument.
        -h|--help)   usage; exit 0 ;;
        --collect)
            [[ "$VAL_INLINE" -eq 0 ]] || die "--collect takes no value"
            set_mode collect "$OPT"; continue ;;

        --samples)   set_mode batch   "$OPT"; SAMPLE_LIST="$VAL" ;;
        --one)       set_mode one     "$OPT"; ONE_SAMPLE="$VAL" ;;
        --worker)    set_mode worker  "$OPT"; SAMPLE_LIST="$VAL" ;;
        --pending)   set_mode pending "$OPT"; SAMPLE_LIST="$VAL" ;;
        --reset)     set_mode reset   "$OPT"; SAMPLE_LIST="$VAL" ;;

        --wd)            WD="$VAL" ;;
        --version)       VERSION="$VAL" ;;
        --out-dir)       OUTPUT_DIR="$VAL" ;;
        --tmp-dir)       TMP_DIR="$VAL" ;;
        --local-tmp)     LOCAL_TMP_ROOT="$VAL" ;;

        --input-mode)    INPUT_MODE="$VAL" ;;
        --layout)        LAYOUT="$VAL" ;;
        --input-dir)     INPUT_DIR="$VAL" ;;
        --clean-dir)     CLEAN_DIR="$VAL" ;;
        --knead-dir)     KNEAD_DIR="$VAL" ;;
        --r1-pattern)    R1_PATTERN="$VAL" ;;
        --r2-pattern)    R2_PATTERN="$VAL" ;;
        --mpa-profile)   MPA_PROFILE_PATTERN="$VAL" ;;

        --nucleotide-db)        NUCLEOTIDE_DB="$VAL" ;;
        --protein-db)           PROTEIN_DB="$VAL" ;;
        --full-db|--utility-db) PATH_DB="$VAL" ;;
        --rxn-db)               PATHWAYS_RXN_DB="$VAL" ;;
        --struct-db)            PATHWAYS_STRUCT_DB="$VAL" ;;

        --workers)                      WORKERS="$VAL" ;;
        --threads|--threads-per-worker) THREADS="$VAL" ;;
        --memory-use)                   MEMORY_USE="$VAL" ;;
        --budget)                       BUDGET_MIN="$VAL" ;;
        --min-time-left)                MIN_TIME_LEFT_MIN="$VAL" ;;
        --worker-id)                    WORKER_ID="$VAL" ;;

        -*)          die "unknown option: $OPT (see --help)" ;;
        *)           set_mode batch "$OPT"; SAMPLE_LIST="$OPT"; continue ;;
    esac

    # Everything that gets here takes a value. A following --option is not one: it means the
    # value was forgotten.
    if [[ "$VAL_INLINE" -eq 0 ]]; then
        [[ $# -ge 1 && "$1" != --* ]] || die "$OPT needs a value"
        shift
    fi
    [[ -n "$VAL" ]] || die "$OPT needs a non-empty value"
done

[[ -n "$MODE" ]] || die "no sample list or mode given (see --help)"
[[ -z "$SAMPLE_LIST" || -f "$SAMPLE_LIST" ]] || die "sample list not found: $SAMPLE_LIST"

case "$INPUT_MODE" in
    kneaddata|cleanifier) ;;
    *) die "--input-mode (INPUT_MODE) must be 'kneaddata' or 'cleanifier' (got: $INPUT_MODE)" ;;
esac
case "$LAYOUT" in
    pe|se) ;;
    *) die "--layout (LAYOUT) must be 'pe' or 'se' (got: $LAYOUT)" ;;
esac
case "$MEMORY_USE" in
    minimum|maximum) ;;
    *) die "--memory-use (MEMORY_USE) must be 'minimum' or 'maximum' (got: $MEMORY_USE)" ;;
esac
[[ "$WORKERS" =~ ^[1-9][0-9]*$ ]] || die "--workers (WORKERS) must be an integer of at least 1 (got: $WORKERS)"
[[ "$THREADS" =~ ^[1-9][0-9]*$ ]] || die "--threads (THREADS) must be an integer of at least 1 (got: $THREADS)"
[[ -z "$BUDGET_MIN" || "$BUDGET_MIN" =~ ^[0-9]+$ ]] || die "--budget (BUDGET_MIN) must be an integer number of minutes (got: $BUDGET_MIN)"
[[ "$MIN_TIME_LEFT_MIN" =~ ^[0-9]+$ ]] || die "--min-time-left (MIN_TIME_LEFT_MIN) must be an integer number of minutes (got: $MIN_TIME_LEFT_MIN)"

# ── derived paths ──────────────────────────────────────────
#   Only filled in now, so that the order of the flags does not matter.
if [[ -n "$INPUT_DIR" ]]; then
    case "$INPUT_MODE" in
        kneaddata)  KNEAD_DIR="$INPUT_DIR" ;;
        cleanifier) CLEAN_DIR="$INPUT_DIR" ;;
    esac
fi
if [[ -n "$WD" ]]; then
    OUTPUT_DIR="${OUTPUT_DIR:-${WD}/${VERSION}}"
    KNEAD_DIR="${KNEAD_DIR:-${WD}/kneaddata_out}"
    CLEAN_DIR="${CLEAN_DIR:-${WD}/cleanifier}"
    # Not written as ${...:-...}, which the closing brace of {S} would end early.
    if [[ -z "$MPA_PROFILE_PATTERN" ]]; then
        MPA_PROFILE_PATTERN="${WD}/mpa41_vOct22_202403/profile/{S}.mpa41_vOct22_202403.profiled.tsv"
    fi
fi
[[ -n "$OUTPUT_DIR" ]] || die "no output directory: give --out-dir (OUTPUT_DIR) or --wd (WD)"
TMP_DIR="${TMP_DIR:-${OUTPUT_DIR}/.merge_tmp}"
LOG_DIR="${OUTPUT_DIR}/logs"
if [[ -n "$PATH_DB" ]]; then
    PATHWAYS_RXN_DB="${PATHWAYS_RXN_DB:-${PATH_DB}/metacyc_reactions_level4ec_only.uniref.bz2}"
    PATHWAYS_STRUCT_DB="${PATHWAYS_STRUCT_DB:-${PATH_DB}/metacyc_pathways_structured_filtered_v24_subreactions}"
fi

# Only the modes that actually run HUMAnN need the tool, the inputs and the databases:
# --pending and --reset are called from wherever jobs are submitted, which may have none.
case "$MODE" in
    batch|one|worker)
        if [[ -n "$R1_PATTERN" ]]; then
            [[ "$R1_PATTERN" == *"{S}"* ]] || die "--r1-pattern (R1_PATTERN) must contain {S} (got: $R1_PATTERN)"
            if [[ "$LAYOUT" == "pe" ]]; then
                [[ -n "$R2_PATTERN" ]] || die "--layout pe with --r1-pattern also needs --r2-pattern (R2_PATTERN)"
                [[ "$R2_PATTERN" == *"{S}"* ]] || die "--r2-pattern (R2_PATTERN) must contain {S} (got: $R2_PATTERN)"
            else
                [[ -z "$R2_PATTERN" ]] || die "--r2-pattern (R2_PATTERN) is set but the layout is 'se'; add --layout pe for paired reads"
            fi
        else
            [[ -z "$R2_PATTERN" ]] || die "--r2-pattern (R2_PATTERN) needs --r1-pattern (R1_PATTERN)"
            case "$INPUT_MODE" in
                kneaddata)
                    [[ -n "$KNEAD_DIR" ]] || die "no input directory: give --input-dir, --knead-dir (KNEAD_DIR), --wd (WD) or --r1-pattern"
                    [[ -d "$KNEAD_DIR" ]] || die "kneaddata directory not found: $KNEAD_DIR" ;;
                cleanifier)
                    [[ -n "$CLEAN_DIR" ]] || die "no input directory: give --input-dir, --clean-dir (CLEAN_DIR), --wd (WD) or --r1-pattern"
                    [[ -d "$CLEAN_DIR" ]] || die "cleanifier directory not found: $CLEAN_DIR" ;;
            esac
        fi
        [[ -n "$MPA_PROFILE_PATTERN" ]] || die "no taxonomic profile: give --mpa-profile (MPA_PROFILE_PATTERN) or --wd (WD)"
        [[ "$MPA_PROFILE_PATTERN" == *"{S}"* ]] || die "--mpa-profile (MPA_PROFILE_PATTERN) must contain {S} (got: $MPA_PROFILE_PATTERN)"
        [[ -n "$NUCLEOTIDE_DB" ]] || die "--nucleotide-db (NUCLEOTIDE_DB) is required"
        [[ -n "$PROTEIN_DB" ]]    || die "--protein-db (PROTEIN_DB) is required"
        [[ -n "$PATH_DB" ]]       || die "--full-db (PATH_DB) is required"
        [[ -d "$NUCLEOTIDE_DB" ]] || die "nucleotide database not found: $NUCLEOTIDE_DB"
        [[ -d "$PROTEIN_DB" ]]    || die "protein database not found: $PROTEIN_DB"
        [[ -d "$PATH_DB" ]]       || die "utility database not found: $PATH_DB"
        [[ -s "$PATHWAYS_RXN_DB" ]]    || die "pathways reaction database missing or empty: $PATHWAYS_RXN_DB"
        [[ -s "$PATHWAYS_STRUCT_DB" ]] || die "pathways structure database missing or empty: $PATHWAYS_STRUCT_DB"
        [[ "$PATHWAYS_RXN_DB" != *utility_DEMO* ]]    || die "PATHWAYS_RXN_DB points at the bundled utility_DEMO database: $PATHWAYS_RXN_DB"
        [[ "$PATHWAYS_STRUCT_DB" != *utility_DEMO* ]] || die "PATHWAYS_STRUCT_DB points at the bundled utility_DEMO database: $PATHWAYS_STRUCT_DB"
        command -v humann >/dev/null  || die "humann not in PATH"
        command -v python3 >/dev/null || die "python3 not in PATH"
        mkdir -p "$OUTPUT_DIR" "$TMP_DIR"
        mkdir -p "$LOCAL_TMP_ROOT" || die "cannot create LOCAL_TMP_ROOT: $LOCAL_TMP_ROOT"
        [[ -d "$LOCAL_TMP_ROOT" && -w "$LOCAL_TMP_ROOT" ]] || die "LOCAL_TMP_ROOT is not a writable directory: $LOCAL_TMP_ROOT"
        ;;
esac

SUMMARY="${LOG_DIR}/summary.tsv"
SUMMARY_PARTS="${LOG_DIR}/summary_parts"
STATUS_DIR="${LOG_DIR}/status"
CLAIM_DIR="${LOG_DIR}/claims"
mkdir -p "$LOG_DIR" "$SUMMARY_PARTS" "$STATUS_DIR" "$CLAIM_DIR"

# Workers may be separate processes, possibly on separate machines, where flock over a
# shared filesystem is not dependable; each writes its own file and --collect joins them.
summary_append() {  # $1=sample  $2..=fields
    printf '%s\t%s\t%s\t%s\n' "$@" > "${SUMMARY_PARTS}/${1}.tsv"
}

# ── temp file guard ────────────────────────────────────────
#   The concatenated read file is the size of the whole sample, so leaving one behind per
#   interrupted run fills the disk quickly. EXIT covers a normal abort as well as a signal.
#   The Stage 2 directory sits on node-local disk, where nobody would think to look for it.
IN_FLIGHT_TMP=""
IN_FLIGHT_STAGE2_DIR=""
WORKER_PIDS=()          # filled by --workers N only

#   Each worker leads its own process group, and the signal goes to the whole group: bash
#   holds a trap back until its foreground command returns, so a worker signalled on its own
#   would sit out the rest of its humann run, and humann does not stop bowtie2 or diamond
#   when it is terminated. Once they are gone the worker's own cleanup runs. Groups that are
#   still there after a minute are killed.
stop_workers() {
    local pid waited=0
    echo "[$(date +%H:%M:%S)] stopping ${#WORKER_PIDS[@]} workers"
    for pid in "${WORKER_PIDS[@]}"; do
        kill -TERM -- "-${pid}" 2>/dev/null || true
    done
    for pid in "${WORKER_PIDS[@]}"; do
        while [[ "$waited" -lt 60 ]] && kill -0 -- "-${pid}" 2>/dev/null; do
            sleep 1
            waited=$((waited + 1))
        done
        kill -KILL -- "-${pid}" 2>/dev/null || true
    done
    WORKER_PIDS=()
}

cleanup() {
    trap '' HUP INT TERM    # a second signal must not cut the cleanup short
    if [[ "${#WORKER_PIDS[@]}" -gt 0 ]]; then
        stop_workers
    fi
    if [[ -n "$IN_FLIGHT_TMP" ]]; then
        echo "[$(date +%H:%M:%S)] removing temporary read file $IN_FLIGHT_TMP"
        rm -f -- "$IN_FLIGHT_TMP" || true
    fi
    if [[ -n "$IN_FLIGHT_STAGE2_DIR" ]]; then
        echo "[$(date +%H:%M:%S)] removing Stage 2 directory $IN_FLIGHT_STAGE2_DIR"
        rm -rf -- "$IN_FLIGHT_STAGE2_DIR" || true
    fi
}
trap cleanup EXIT
trap 'exit 143' TERM
trap 'exit 130' INT
trap 'exit 129' HUP     # a closed terminal reaches the parent only, never the workers' groups

# ── real-content guard (plain or gzipped FASTQ) ────────────
#   `[[ -s f.gz ]]` is useless here: an EMPTY gzip stream is ~20-28 bytes and passes it,
#   so a 0-read host-removal output would sail through unnoticed.
fq_has_content() {  # $1=fastq(.gz) ; 0 = at least one line of payload
    local f="$1" first=""
    [[ -s "$f" ]] || return 1
    case "$f" in
        *.gz) first=$( gzip -cd -- "$f" 2>/dev/null | head -n 1 ) || true ;;
        *)    first=$( head -n 1 -- "$f" 2>/dev/null ) || true ;;
    esac
    [[ -n "$first" ]]
}

# ── output guard ───────────────────────────────────────────
#   HUMAnN leaves the output directory and ${sample}_humann_temp/ behind when it dies
#   partway, so directory existence says nothing. Require a data row in every table.
tsv_has_rows() {  # $1=tsv
    [[ -s "$1" ]] || return 1
    [[ $( awk '!/^#/ && NF { print; exit }' "$1" | wc -l ) -gt 0 ]]
}
outputs_complete() {  # $1=sample
    local S="$1" name
    for name in "${OUTPUT_FILES[@]}"; do
        tsv_has_rows "${OUTPUT_DIR}/${S}/${S}_${name}.tsv" || return 1
    done
    return 0
}

# ── taxonomic profile guard ────────────────────────────────
#   A plain rel_ab profile has the same shape as a rel_ab_w_read_stats one and would be
#   accepted here only to fail deep inside HUMAnN, so the read-count column is checked.
profile_has_readstats() {  # $1=metaphlan profile tsv
    grep -q 'estimated_number_of_reads' -- "$1"
}

# ── summary fields ─────────────────────────────────────────
#   Community-level rows only: stratified rows carry a '|' in the first column and would
#   otherwise inflate the count by the number of contributing species.
count_unstratified() {  # $1=tsv
    awk -F'\t' '!/^#/ && NF && $1 !~ /\|/ { n++ } END { print n + 0 }' "$1"
}

#   Real pathways only: UNMAPPED and UNINTEGRATED are always written, so a table holding
#   nothing else still passes outputs_complete.
count_quantified_pathways() {  # $1=pathabundance tsv
    awk -F'\t' '!/^#/ && NF && $1 !~ /\|/ && $1 !~ /^(READS_)?UNMAPPED$/ && $1 != "UNINTEGRATED" && $2 + 0 > 0 { n++ } END { print n + 0 }' "$1"
}

# ── locate the input pair for a sample ─────────────────────
#   sets IN_R1, and IN_R2 when LAYOUT=pe ; returns 1 if nothing usable matched
find_input_pair() {  # $1=sample
    local S="$1" source="${R1_PATTERN:+custom}"
    IN_R1=""; IN_R2=""
    case "${source:-$INPUT_MODE}:${LAYOUT}" in
        custom:pe)
            IN_R1="${R1_PATTERN//\{S\}/$S}"
            IN_R2="${R2_PATTERN//\{S\}/$S}"
            ;;
        custom:se)
            IN_R1="${R1_PATTERN//\{S\}/$S}"
            ;;
        kneaddata:pe)
            IN_R1="${KNEAD_DIR}/${S}/${S}_1_kneaddata_paired_1.fastq"
            IN_R2="${KNEAD_DIR}/${S}/${S}_1_kneaddata_paired_2.fastq"
            ;;
        kneaddata:se)
            IN_R1="${KNEAD_DIR}/${S}/${S}_kneaddata.fastq"
            ;;
        cleanifier:pe)
            IN_R1="${CLEAN_DIR}/${S}.clean_1_keep.fq.gz"
            IN_R2="${CLEAN_DIR}/${S}.clean_2_keep.fq.gz"
            ;;
        cleanifier:se)
            IN_R1="${CLEAN_DIR}/${S}.clean_keep.fq.gz"
            ;;
    esac
    fq_has_content "$IN_R1" || return 1
    [[ "$LAYOUT" == "se" ]] || fq_has_content "$IN_R2"
}

# ── assemble the single read file HUMAnN wants ─────────────
#   sets HUMANN_INPUT, and IN_FLIGHT_TMP to whatever has to be cleaned up afterwards.
#   The file is named ${S}.fastq because HUMAnN derives every output name from the input
#   basename: anything else here ends up embedded in ${S}_2_genefamilies.tsv and in the
#   temp directory name. TMP_DIR keeps it away from the real reads.
#   Output is plain FASTQ to match --input-format fastq, so the file is roughly the
#   uncompressed size of the sample; with several workers running, TMP_DIR needs that
#   times the worker count. A single-end plain FASTQ is symlinked rather than copied.
prepare_input() {  # $1=sample
    local S="$1" f
    HUMANN_INPUT=""; IN_FLIGHT_TMP=""

    local TMP="${TMP_DIR}/${S}.fastq"
    # With --tmp-dir pointed at the reads, $TMP could be the input file itself.
    for f in "$IN_R1" ${IN_R2:+"$IN_R2"}; do
        if [[ "${f##*/}" == "${S}.fastq" && "$(dirname -- "$f")" -ef "$TMP_DIR" ]]; then
            echo "[$(date +%H:%M:%S)] FAIL  $S : TMP_DIR holds the input file $f and would overwrite it; choose another --tmp-dir" >&2
            return 1
        fi
    done
    rm -f -- "$TMP"

    if [[ "$LAYOUT" == "se" && "$IN_R1" != *.gz ]]; then
        ln -s -- "$(readlink -f "$IN_R1")" "$TMP" || return 1
        IN_FLIGHT_TMP="$TMP"
        HUMANN_INPUT="$TMP"
        return 0
    fi

    IN_FLIGHT_TMP="$TMP"
    for f in "$IN_R1" ${IN_R2:+"$IN_R2"}; do
        case "$f" in
            *.gz) gzip -cd -- "$f" ;;
            *)    cat -- "$f" ;;
        esac
    done > "$TMP" || { rm -f -- "$TMP"; IN_FLIGHT_TMP=""; return 1; }

    [[ -s "$TMP" ]] || { rm -f -- "$TMP"; IN_FLIGHT_TMP=""; return 1; }
    HUMANN_INPUT="$TMP"
    return 0
}

# ── stage helpers ──────────────────────────────────────────
#   The run_stage functions are called from `if !`, which switches errexit off inside them,
#   so every step that matters checks its own status.

#   Reaction ID, EC number, gene ID: enough for HUMAnN to parse, matching no gene at all.
write_dummy_rxn() {  # $1=destination
    printf 'DUMMY-RXN\t0.0.0.0\tDUMMY_GENE_0000\n' > "$1"
}

#   The copy may cross filesystems and be cut short, so only the final rename makes the
#   file visible under its real name.
publish_file() {  # $1=source  $2=destination
    if ! { cp -f -- "$1" "${2}.part" && mv -f -- "${2}.part" "$2"; }; then
        rm -f -- "${2}.part"
        return 1
    fi
}

drop_stage2_dir() {
    [[ -z "$IN_FLIGHT_STAGE2_DIR" ]] || rm -rf -- "$IN_FLIGHT_STAGE2_DIR" || true
    IN_FLIGHT_STAGE2_DIR=""
}

#   Keeps the reactions that involve at least one gene family of the sample. Every gene ID
#   counts, UniRef90_* and UniClust90_* alike. The database is streamed line by line and
#   never held in memory.
filter_reactions() {  # $1=genefamilies tsv  $2=reactions db (.bz2, .gz or plain)  $3=output
    python3 -I - "$1" "$2" "$3" <<'PY'
import bz2
import gzip
import sys

genes_path, rxn_path, out_path = sys.argv[1:4]

genes = set()
with open(genes_path, "rb") as handle:
    for line in handle:
        if line.startswith(b"#"):
            continue
        gene = line.rstrip(b"\r\n").split(b"\t", 1)[0]
        if not gene or b"|" in gene or gene in (b"READS_UNMAPPED", b"UNMAPPED"):
            continue
        genes.add(gene)

if rxn_path.endswith(".bz2"):
    opener = bz2.open
elif rxn_path.endswith(".gz"):
    opener = gzip.open
else:
    opener = open

total = kept = entries = 0
with opener(rxn_path, "rb") as source, open(out_path, "wb") as target:
    for line in source:
        if line.startswith(b"#"):
            continue
        total += 1
        parts = line.rstrip(b"\r\n").split(b"\t")
        # column 0 = reaction ID, column 1 = EC number, columns 2: = gene IDs
        if len(parts) > 2:
            hits = [g for g in parts[2:] if g in genes]
            if hits:
                target.write(b"\t".join(parts[:2] + hits) + b"\n")
                kept += 1
                entries += len(hits)

print(f"reaction filter: {len(genes)} gene families -> {kept} of {total} reactions ({entries} entries)")
PY
}

# ── stage 1: FASTQ -> 2_genefamilies ───────────────────────
#   HUMAnN also writes reactions and pathway tables here, made from the dummy database and
#   therefore meaningless. They stay in the staging directory, where outputs_complete never
#   looks. The directory survives a failure, for debugging.
run_stage1() {  # $1=sample  $2=taxonomic profile ; 0 = 2_genefamilies is in place
    local ID="$1" MPA_PROFILE="$2"
    local sample_dir="${OUTPUT_DIR}/${ID}"
    local stage1_dir="${sample_dir}/.stage1_tmp"
    local dummy_rxn="${stage1_dir}/dummy.rxns.uniref"
    local gf_name="${ID}_${OUTPUT_FILES[0]}.tsv"
    local log="${LOG_DIR}/${ID}.humann.log"
    local rc=0

    # A table left by an earlier failed attempt must not be mistaken for this run's.
    if ! { mkdir -p "$stage1_dir" && rm -f -- "${stage1_dir}/${gf_name}" && write_dummy_rxn "$dummy_rxn"; }; then
        echo "[$(date +%H:%M:%S)] FAIL  $ID : could not set up $stage1_dir" >&2
        return 1
    fi
    if ! prepare_input "$ID"; then
        echo "[$(date +%H:%M:%S)] FAIL  $ID : could not assemble the HUMAnN input read file" >&2
        return 1
    fi

    echo "===== [$(date '+%F %T')] $ID : Stage 1, FASTQ -> ${gf_name} =====" > "$log"
    humann \
        --input "$HUMANN_INPUT" \
        --output "$stage1_dir" \
        --output-basename "$ID" \
        --threads "$THREADS" \
        --bypass-nucleotide-index \
        --bypass-prescreen \
        --taxonomic-profile "$MPA_PROFILE" \
        --memory-use "$MEMORY_USE" \
        --input-format fastq \
        --verbose \
        --nucleotide-database "$NUCLEOTIDE_DB" \
        --protein-database "$PROTEIN_DB" \
        --count-normalization "Adjusted CPMs" \
        --utility-database "$PATH_DB" \
        --pathways-database "${dummy_rxn},${PATHWAYS_STRUCT_DB}" \
        --gap-fill off \
        --minpath off \
        --pathways metacyc \
        --output-format tsv \
        >> "$log" 2>&1 || rc=$?

    rm -f -- "$IN_FLIGHT_TMP"; IN_FLIGHT_TMP=""

    if [[ "$rc" -ne 0 ]]; then
        echo "[$(date +%H:%M:%S)] FAIL  $ID : humann Stage 1, exit $rc (see $log)" >&2
        return 1
    fi
    if ! tsv_has_rows "${stage1_dir}/${gf_name}"; then
        echo "[$(date +%H:%M:%S)] FAIL  $ID : Stage 1 produced no gene families (see $log)" >&2
        return 1
    fi

    # The gene families table marks Stage 1 as finished, so it moves last. Reactions and
    # pathway tables of an older run go first: next to a new gene families table they would
    # make outputs_complete pass before Stage 2 has run.
    if ! rm -f -- "${sample_dir}/${ID}_${OUTPUT_FILES[1]}.tsv" "${sample_dir}/${ID}_${OUTPUT_FILES[2]}.tsv"; then
        echo "[$(date +%H:%M:%S)] FAIL  $ID : could not remove outdated tables from $sample_dir" >&2
        return 1
    fi
    if [[ -f "${stage1_dir}/${ID}_0.log" ]]; then
        mv -f -- "${stage1_dir}/${ID}_0.log" "${sample_dir}/${ID}_0.log" \
            || echo "[$(date +%H:%M:%S)] WARN  $ID : could not keep the Stage 1 HUMAnN log" >&2
    fi
    if ! mv -f -- "${stage1_dir}/${gf_name}" "${sample_dir}/${gf_name}"; then
        echo "[$(date +%H:%M:%S)] FAIL  $ID : could not move ${gf_name} into $sample_dir" >&2
        return 1
    fi
    rm -rf -- "$stage1_dir" || echo "[$(date +%H:%M:%S)] WARN  $ID : could not fully remove $stage1_dir" >&2
    return 0
}

# ── stage 2: 2_genefamilies -> 3_reactions + 4_pathabundance ──
run_stage2() {  # $1=sample ; 0 = both tables are in place
    local ID="$1"
    local sample_dir="${OUTPUT_DIR}/${ID}"
    local gf_tsv="${sample_dir}/${ID}_${OUTPUT_FILES[0]}.tsv"
    local rx_name="${ID}_${OUTPUT_FILES[1]}.tsv"
    local pw_name="${ID}_${OUTPUT_FILES[2]}.tsv"
    local log="${LOG_DIR}/${ID}.humann.log"
    local stage2_dir sample_rxn_db rc=0

    if ! IN_FLIGHT_STAGE2_DIR="$( mktemp -d "${LOCAL_TMP_ROOT}/h4_${ID}.XXXXXX" )"; then
        IN_FLIGHT_STAGE2_DIR=""
        echo "[$(date +%H:%M:%S)] FAIL  $ID : could not create a Stage 2 directory in $LOCAL_TMP_ROOT" >&2
        return 1
    fi
    stage2_dir="$IN_FLIGHT_STAGE2_DIR"
    sample_rxn_db="${stage2_dir}/${ID}.rxns.uniref"

    printf '\n%s\n' "===== [$(date '+%F %T')] $ID : Stage 2, ${ID}_${OUTPUT_FILES[0]}.tsv -> ${rx_name} + ${pw_name} =====" >> "$log"

    if ! filter_reactions "$gf_tsv" "$PATHWAYS_RXN_DB" "$sample_rxn_db" >> "$log" 2>&1; then
        echo "[$(date +%H:%M:%S)] FAIL  $ID : could not filter the reactions database (see $log)" >&2
        drop_stage2_dir
        return 1
    fi
    # A nearly empty sample can match no reaction. It still gets its tables, and the
    # no-pathways warning, instead of handing HUMAnN an empty database.
    if [[ ! -s "$sample_rxn_db" ]] && ! write_dummy_rxn "$sample_rxn_db"; then
        echo "[$(date +%H:%M:%S)] FAIL  $ID : could not write $sample_rxn_db" >&2
        drop_stage2_dir
        return 1
    fi

    humann \
        --input "$gf_tsv" \
        --output "$stage2_dir" \
        --output-basename "$ID" \
        --threads "$THREADS" \
        --verbose \
        --utility-database "$PATH_DB" \
        --pathways-database "${sample_rxn_db},${PATHWAYS_STRUCT_DB}" \
        --gap-fill on \
        --minpath on \
        --pathways metacyc \
        --output-format tsv \
        --remove-temp-output \
        >> "$log" 2>&1 || rc=$?

    if [[ "$rc" -ne 0 ]]; then
        echo "[$(date +%H:%M:%S)] FAIL  $ID : humann Stage 2, exit $rc (see $log)" >&2
        drop_stage2_dir
        return 1
    fi
    if ! { tsv_has_rows "${stage2_dir}/${rx_name}" && tsv_has_rows "${stage2_dir}/${pw_name}"; }; then
        echo "[$(date +%H:%M:%S)] FAIL  $ID : Stage 2 left a missing or empty table (see $log)" >&2
        drop_stage2_dir
        return 1
    fi

    # Named apart from ${ID}_0.log, which is Stage 1's.
    if [[ -f "${stage2_dir}/${ID}_0.log" ]]; then
        publish_file "${stage2_dir}/${ID}_0.log" "${sample_dir}/${ID}_stage2_0.log" \
            || echo "[$(date +%H:%M:%S)] WARN  $ID : could not keep the Stage 2 HUMAnN log" >&2
    fi
    if ! { publish_file "${stage2_dir}/${rx_name}" "${sample_dir}/${rx_name}" \
            && publish_file "${stage2_dir}/${pw_name}" "${sample_dir}/${pw_name}"; }; then
        echo "[$(date +%H:%M:%S)] FAIL  $ID : could not copy the Stage 2 tables into $sample_dir" >&2
        drop_stage2_dir
        return 1
    fi

    drop_stage2_dir
    return 0
}

# ── per-sample unit ────────────────────────────────────────
#   returns: 0 done, 1 skip, 2 fail  (via $UNIT_STATUS)
process_unit() {  # $1=sample
    local S="$1" ID="$1"
    local MPA_PROFILE="${MPA_PROFILE_PATTERN//\{S\}/$ID}"
    local ngf nrx npw

    if outputs_complete "$ID"; then
        echo "[$(date +%H:%M:%S)] SKIP  $ID (already done)"
        UNIT_STATUS=1; return
    fi

    # ---- stage 1, unless an earlier run already got through it ----
    if tsv_has_rows "${OUTPUT_DIR}/${ID}/${ID}_${OUTPUT_FILES[0]}.tsv"; then
        echo "[$(date +%H:%M:%S)] START $ID (gene families present, resuming at Stage 2)"
    else
        if ! find_input_pair "$ID"; then
            echo "[$(date +%H:%M:%S)] FAIL  $ID : no usable input at ${IN_R1}${IN_R2:+ and ${IN_R2}} (LAYOUT=$LAYOUT)" >&2
            UNIT_STATUS=2; return
        fi
        if ! tsv_has_rows "$MPA_PROFILE"; then
            echo "[$(date +%H:%M:%S)] FAIL  $ID : no usable taxonomic profile at $MPA_PROFILE" >&2
            UNIT_STATUS=2; return
        fi
        if ! profile_has_readstats "$MPA_PROFILE"; then
            echo "[$(date +%H:%M:%S)] FAIL  $ID : $MPA_PROFILE has no read counts — rerun MetaPhlAn with -t rel_ab_w_read_stats" >&2
            UNIT_STATUS=2; return
        fi

        echo "[$(date +%H:%M:%S)] START $ID"
        if ! run_stage1 "$ID" "$MPA_PROFILE"; then
            UNIT_STATUS=2; return
        fi
        echo "[$(date +%H:%M:%S)] STAGE $ID : Stage 1 done, starting Stage 2"
    fi

    # ---- stage 2 ----
    if ! run_stage2 "$ID"; then
        UNIT_STATUS=2; return
    fi

    if ! outputs_complete "$ID"; then
        echo "[$(date +%H:%M:%S)] FAIL  $ID : missing or empty output tables (see ${LOG_DIR}/${ID}.humann.log)" >&2
        UNIT_STATUS=2; return
    fi

    # ---- summary ----
    ngf=$( count_unstratified "${OUTPUT_DIR}/${ID}/${ID}_${OUTPUT_FILES[0]}.tsv" )
    nrx=$( count_unstratified "${OUTPUT_DIR}/${ID}/${ID}_${OUTPUT_FILES[1]}.tsv" )
    npw=$( count_unstratified "${OUTPUT_DIR}/${ID}/${ID}_${OUTPUT_FILES[2]}.tsv" )
    if [[ "$( count_quantified_pathways "${OUTPUT_DIR}/${ID}/${ID}_${OUTPUT_FILES[2]}.tsv" )" -eq 0 ]]; then
        echo "[$(date +%H:%M:%S)] WARN  $ID : no MetaCyc pathways were quantified; check the pathways database lines in ${LOG_DIR}/${ID}.humann.log" >&2
    fi
    summary_append "$S" "$ngf" "$nrx" "$npw"

    echo "[$(date +%H:%M:%S)] DONE  $ID  (${ngf} gene families, ${nrx} reactions, ${npw} pathways)"
    UNIT_STATUS=0
}

# ── helpers ────────────────────────────────────────────────
read_samples() {  # $1=list file -> fills SAMPLES
    local S
    SAMPLES=()
    while IFS= read -r S || [[ -n "$S" ]]; do
        S="${S%%#*}"; S="$(echo "$S" | tr -d '[:space:]')"
        [[ -z "$S" ]] && continue
        SAMPLES+=("$S")
    done < "$1"
    [[ "${#SAMPLES[@]}" -gt 0 ]] || { echo "ERROR: no samples in $1" >&2; exit 1; }
}

record_status() {  # $1=sample  $2=unit status
    case "$2" in
        0) echo done > "${STATUS_DIR}/${1}" ;;
        1) echo skip > "${STATUS_DIR}/${1}" ;;
        2) echo fail > "${STATUS_DIR}/${1}" ;;
    esac
}

#   mkdir either creates the directory or fails, in one atomic step, on local filesystems
#   and on NFS alike. That is the whole locking mechanism: whichever worker's mkdir
#   succeeds owns the sample, and the others move on without waiting.
claim_sample() {  # $1=sample ; 0 = claimed by this worker
    mkdir "${CLAIM_DIR}/${1}" 2>/dev/null
}

#   Minutes left of --budget. Empty when no budget was given, in which case the worker
#   keeps going. Derived from this process's own start time, so nothing has to be asked
#   of a scheduler.
minutes_left() {
    [[ -n "$BUDGET_MIN" ]] || { echo ""; return; }
    local elapsed_min=$(( ( $(date +%s) - START_EPOCH ) / 60 ))
    echo $(( BUDGET_MIN - elapsed_min ))
}

#   Joins the summary parts and counts the statuses of everything in the output directory.
run_collect() {
    local f n_done=0 n_skip=0 n_fail=0
    printf 'sample\tn_genefamilies\tn_reactions\tn_pathways\n' > "$SUMMARY"
    cat "${SUMMARY_PARTS}"/*.tsv >> "$SUMMARY" 2>/dev/null || true

    shopt -s nullglob
    for f in "${STATUS_DIR}"/*; do
        case "$( cat "$f" )" in
            done) n_done=$((n_done + 1)) ;;
            skip) n_skip=$((n_skip + 1)) ;;
            fail) n_fail=$((n_fail + 1)) ;;
        esac
    done
    shopt -u nullglob

    echo "===== ${n_done} done / ${n_skip} skipped / ${n_fail} failed ====="
    echo "summary: $SUMMARY"
    echo "note: a claimed sample with no status file never finished — its worker was killed"
}

# ── pending ────────────────────────────────────────────────
if [[ "$MODE" == "pending" ]]; then
    read_samples "$SAMPLE_LIST"
    for S in "${SAMPLES[@]}"; do
        outputs_complete "$S" || echo "$S"
    done
    exit 0
fi

# ── reset ──────────────────────────────────────────────────
#   Claims and statuses from an earlier run would otherwise make new workers skip samples
#   they never touched, and be counted by --collect as this run's result.
if [[ "$MODE" == "reset" ]]; then
    read_samples "$SAMPLE_LIST"
    for S in "${SAMPLES[@]}"; do
        rm -rf -- "${CLAIM_DIR}/${S}"
        rm -f  -- "${STATUS_DIR}/${S}"
    done
    echo "reset ${#SAMPLES[@]} samples"
    exit 0
fi

# ── collect ────────────────────────────────────────────────
if [[ "$MODE" == "collect" ]]; then
    run_collect
    exit 0
fi

# ── single sample ──────────────────────────────────────────
if [[ "$MODE" == "one" ]]; then
    UNIT_STATUS=0
    process_unit "$ONE_SAMPLE"
    record_status "$ONE_SAMPLE" "$UNIT_STATUS"
    exit "$UNIT_STATUS"
fi

# ── worker: claim and process until the list or the budget runs out ──
if [[ "$MODE" == "worker" ]]; then
    read_samples "$SAMPLE_LIST"
    n_taken=0
    for S in "${SAMPLES[@]}"; do
        left="$( minutes_left )"
        if [[ -n "$left" && "$left" -lt "$MIN_TIME_LEFT_MIN" ]]; then
            echo "[$(date +%H:%M:%S)] worker ${WORKER_ID}: ${left} min left of budget, below MIN_TIME_LEFT_MIN=${MIN_TIME_LEFT_MIN}; stopping"
            break
        fi
        claim_sample "$S" || continue
        n_taken=$((n_taken + 1))
        UNIT_STATUS=0
        process_unit "$S"
        record_status "$S" "$UNIT_STATUS"
    done
    echo "[$(date +%H:%M:%S)] worker ${WORKER_ID}: handled ${n_taken} samples"
    exit 0
fi

# ── batch, --workers N: a pool of --worker processes on this machine ──
if [[ "$WORKERS" -gt 1 ]]; then
    read_samples "$SAMPLE_LIST"
    n_workers="$WORKERS"
    [[ "$n_workers" -le "${#SAMPLES[@]}" ]] || n_workers="${#SAMPLES[@]}"

    # Claims left by an earlier run would make the workers skip those samples. The statuses
    # go with them, so that the check at the end only sees results of this run.
    n_stale=0
    for S in "${SAMPLES[@]}"; do
        if [[ -d "${CLAIM_DIR}/${S}" ]]; then
            n_stale=$((n_stale + 1))
        fi
        rm -rf -- "${CLAIM_DIR}/${S}"
        rm -f  -- "${STATUS_DIR}/${S}"
    done
    if [[ "$n_stale" -gt 0 ]]; then
        echo "note: cleared ${n_stale} claims of an earlier run; completed samples will be skipped"
    fi

    WORKER_LOG_DIR="${LOG_DIR}/workers"
    mkdir -p "$WORKER_LOG_DIR"

    # The workers read the resolved settings from the environment, so no path has to survive
    # another round of quoting.
    export WD VERSION OUTPUT_DIR TMP_DIR LOCAL_TMP_ROOT
    export INPUT_MODE LAYOUT KNEAD_DIR CLEAN_DIR R1_PATTERN R2_PATTERN MPA_PROFILE_PATTERN
    export NUCLEOTIDE_DB PROTEIN_DB PATH_DB PATHWAYS_RXN_DB PATHWAYS_STRUCT_DB
    export THREADS MEMORY_USE MIN_TIME_LEFT_MIN

    echo "===== [$(date '+%F %T')] ${#SAMPLES[@]} samples, ${n_workers} workers x ${THREADS} threads, memory-use ${MEMORY_USE} ====="
    echo "output dir : $OUTPUT_DIR"
    echo "worker logs: $WORKER_LOG_DIR"

    # Job control is on only while spawning: it puts each worker in a process group of its
    # own, which stop_workers relies on. Going through $BASH means the script needs neither
    # the executable bit nor a slash in $0.
    set -m
    for (( i = 1; i <= n_workers; i++ )); do
        printf -v wid 'w%02d' "$i"
        WORKER_ID="$wid" "$BASH" "$0" --worker "$SAMPLE_LIST" ${BUDGET_MIN:+--budget "$BUDGET_MIN"} \
            < /dev/null > "${WORKER_LOG_DIR}/worker_${wid}.log" 2>&1 &
        WORKER_PIDS+=("$!")
    done
    set +m

    n_crashed=0
    for (( i = 1; i <= n_workers; i++ )); do
        rc=0
        wait "${WORKER_PIDS[i-1]}" || rc=$?
        if [[ "$rc" -ne 0 ]]; then
            printf -v wid 'w%02d' "$i"
            echo "[$(date +%H:%M:%S)] FAIL  worker ${wid} : exit $rc (see ${WORKER_LOG_DIR}/worker_${wid}.log)" >&2
            n_crashed=$((n_crashed + 1))
        fi
    done
    WORKER_PIDS=()

    echo
    run_collect

    # The tally covers the whole output directory; the exit status is about this list only.
    n_fail=0; n_killed=0; n_unstarted=0
    for S in "${SAMPLES[@]}"; do
        if [[ -s "${STATUS_DIR}/${S}" ]]; then
            [[ "$( cat "${STATUS_DIR}/${S}" )" != "fail" ]] || n_fail=$((n_fail + 1))
        elif [[ -d "${CLAIM_DIR}/${S}" ]]; then
            n_killed=$((n_killed + 1))
        else
            n_unstarted=$((n_unstarted + 1))    # the budget ran out, or every worker crashed
        fi
    done
    if [[ $((n_crashed + n_fail + n_killed + n_unstarted)) -gt 0 ]]; then
        echo "INCOMPLETE: ${n_fail} failed, ${n_killed} killed, ${n_unstarted} not started (of ${#SAMPLES[@]} samples); ${n_crashed} workers exited with an error" >&2
        echo "repeat the same command to resume" >&2
        exit 1
    fi
    exit 0
fi

# ── batch: every sample, one after another ─────────────────
read_samples "$SAMPLE_LIST"
n_done=0; n_skip=0; n_fail=0
for S in "${SAMPLES[@]}"; do
    UNIT_STATUS=0
    process_unit "$S"
    record_status "$S" "$UNIT_STATUS"
    case "$UNIT_STATUS" in
        0) n_done=$((n_done + 1)) ;;
        1) n_skip=$((n_skip + 1)) ;;
        2) n_fail=$((n_fail + 1)) ;;
    esac
done

echo
echo "===== finished: ${n_done} done / ${n_skip} skipped / ${n_fail} failed  (of ${#SAMPLES[@]} samples) ====="
echo "run --collect to build $SUMMARY"
