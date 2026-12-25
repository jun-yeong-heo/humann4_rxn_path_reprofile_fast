#!/usr/bin/env bash
#
# QC'd / host-removed FASTQ + MetaPhlAn profile -> HUMAnN 4.0 alpha  |  Illumina, fecal metagenome
# Prescreen and nucleotide index are bypassed, so the taxonomic profile is a required input.
#
#   conda activate humann_v4.0.0a
#
# Input layout is selected by INPUT_MODE and LAYOUT:
#   kneaddata + pe : ${KNEAD_DIR}/${sample}/${sample}_1_kneaddata_paired_{1,2}.fastq
#   kneaddata + se : ${KNEAD_DIR}/${sample}/${sample}_kneaddata.fastq
#   cleanifier + pe: ${CLEAN_DIR}/${sample}.clean_{1,2}_keep.fq.gz
#   cleanifier + se: ${CLEAN_DIR}/${sample}.clean_keep.fq.gz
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
# Usage:
#   ./run_humann4a_vOct24.sh samples.txt                     every sample, one after another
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
# time in minutes; it stops claiming once less than MIN_TIME_LEFT_MIN of that remains.
# Set WORKER_ID in the environment to label a worker's log lines, THREADS to override the
# configured thread count, and MEMORY_USE (minimum | maximum) to override HUMAnN's
# --memory-use. MIN_TIME_LEFT_MIN can be overridden from the environment the same way, and
# so can LOCAL_TMP_ROOT, the node-local directory Stage 2 works in.
#
# Exit status of --one: 0 done, 1 skipped, 2 failed.
#
set -o errexit
set -o nounset
set -o pipefail

START_EPOCH="$(date +%s)"

# ─────────────────────────────────────────────────────────────
# CONFIG
# ─────────────────────────────────────────────────────────────
WD="/path/to/ProcessedData"                                                               # CHANGEME
VERSION="humann4a_vOct24_EC"
OUTPUT_DIR="${WD}/${VERSION}"
LOG_DIR="${OUTPUT_DIR}/logs"
TMP_DIR="${OUTPUT_DIR}/.merge_tmp"        # holds the concatenated read file of the sample in flight

# Stage 2 scratch space. Keep it on a node-local disk: MinPath's small temp files are the
# reason it exists. Each sample gets its own subdirectory, deleted when the sample ends.
LOCAL_TMP_ROOT="${LOCAL_TMP_ROOT:-/tmp/humann4_stage2_${USER:-$(id -un)}}"

# ── input source ───────────────────────────────────────────
INPUT_MODE="cleanifier"                                                                   # kneaddata | cleanifier
LAYOUT="se"                                                                               # pe | se
KNEAD_DIR="${WD}/kneaddata_out"                                                           # CHANGEME
CLEAN_DIR="${WD}/cleanifier"                                                              # CHANGEME

# ── taxonomic profile ──────────────────────────────────────
#   {S} is replaced with the sample ID. Required: --bypass-prescreen means HUMAnN has no
#   other way to decide which pangenomes to align against, and HUMAnN 4 alpha needs the
#   read counts, so the profile must come from a MetaPhlAn run with -t rel_ab_w_read_stats.
#   Default below is where run_mpa41_vOct24.sh writes its profiles.
MPA_PROFILE_PATTERN="${WD}/mpa41_vOct22_202403/profile/{S}.mpa41_vOct22_202403.profiled.tsv"        # CHANGEME

# ── databases ──────────────────────────────────────────────
NUCLEOTIDE_DB="/path/to/humann_v4_alpha/chocophlan_EC_FILTERED.v4_alpha_bt"               # CHANGEME
PROTEIN_DB="/path/to/humann_v4_alpha/uniref90_annotated_v4_alpha_ec_filtered"             # CHANGEME
PATH_DB="/path/to/humann_v4_alpha/full_mapping_v4_alpha"                                  # CHANGEME

#   HUMAnN 4.0 alpha does NOT derive the pathways database from --utility-database: left
#   unset, it silently falls back to the tiny bundled utility_DEMO reactions file and finds
#   almost no pathways. Both files are therefore passed explicitly via --pathways-database.
#   The environment wins, so PATHWAYS_RXN_DB can point at e.g. a cohort-prefiltered
#   reaction database (.bz2, .gz or plain text). HUMAnN never reads this file itself: Stage 2
#   filters it per sample and passes the result.
PATHWAYS_RXN_DB="${PATHWAYS_RXN_DB:-${PATH_DB}/metacyc_reactions_level4ec_only.uniref.bz2}"
PATHWAYS_STRUCT_DB="${PATHWAYS_STRUCT_DB:-${PATH_DB}/metacyc_pathways_structured_filtered_v24_subreactions}"

# Threads per sample. The environment wins, so a batch system can align this with whatever
# it reserved without the value being written in two places.
THREADS="${THREADS:-1}"

# minimum keeps the translated-search database on disk, maximum loads it. maximum is
# faster but its peak depends on sequencing depth, so it needs a measured memory ceiling
# wherever one is enforced. minimum is the default because many single-thread workers
# share one node, and their peaks add up: forty copies of a loaded database do not fit
# where one would. The environment wins, so a batch system can switch it per submission.
MEMORY_USE="${MEMORY_USE:-minimum}"                                                       # minimum | maximum

# A worker stops claiming new samples once less than this is left of its --budget, so it
# does not start a sample it cannot finish. Set it a little above the longest single
# sample seen so far. The environment wins here too.
MIN_TIME_LEFT_MIN="${MIN_TIME_LEFT_MIN:-480}"

# HUMAnN 4 alpha output basenames, as ${sample}_<name>.tsv. The numeric prefixes are part
# of the name, and v4 emits a reactions table where v3 emitted pathcoverage.
# The summary counts the first, second and third entry in that order.
OUTPUT_FILES=("2_genefamilies" "3_reactions" "4_pathabundance")
# ─────────────────────────────────────────────────────────────

USAGE="usage: $0 samples.txt | --one SAMPLE | --worker LIST [--budget MIN] | --pending LIST | --reset LIST | --collect"

MODE=""; SAMPLE_LIST=""; ONE_SAMPLE=""; BUDGET_MIN=""
case "${1:-}" in
    --one)     MODE="one";     ONE_SAMPLE="${2:?$USAGE}" ;;
    --pending) MODE="pending"; SAMPLE_LIST="${2:?$USAGE}" ;;
    --reset)   MODE="reset";   SAMPLE_LIST="${2:?$USAGE}" ;;
    --collect) MODE="collect" ;;
    --worker)
        MODE="worker"; SAMPLE_LIST="${2:?$USAGE}"
        if [[ "${3:-}" == "--budget" ]]; then
            BUDGET_MIN="${4:?--budget needs a value in minutes}"
            [[ "$BUDGET_MIN" =~ ^[0-9]+$ ]] || { echo "ERROR: --budget must be an integer number of minutes (got: $BUDGET_MIN)" >&2; exit 1; }
        fi
        ;;
    "")        echo "$USAGE" >&2; exit 1 ;;
    -*)        echo "ERROR: unknown option: $1" >&2; echo "$USAGE" >&2; exit 1 ;;
    *)         MODE="batch";   SAMPLE_LIST="$1" ;;
esac
[[ -z "$SAMPLE_LIST" || -f "$SAMPLE_LIST" ]] || { echo "ERROR: sample list not found: $SAMPLE_LIST" >&2; exit 1; }

WORKER_ID="${WORKER_ID:-$$}"

case "$INPUT_MODE" in
    kneaddata|cleanifier) ;;
    *) echo "ERROR: INPUT_MODE must be 'kneaddata' or 'cleanifier' (got: $INPUT_MODE)" >&2; exit 1 ;;
esac
case "$LAYOUT" in
    pe|se) ;;
    *)     echo "ERROR: LAYOUT must be 'pe' or 'se' (got: $LAYOUT)" >&2; exit 1 ;;
esac
case "$MEMORY_USE" in
    minimum|maximum) ;;
    *) echo "ERROR: MEMORY_USE must be 'minimum' or 'maximum' (got: $MEMORY_USE)" >&2; exit 1 ;;
esac
[[ "$MIN_TIME_LEFT_MIN" =~ ^[0-9]+$ ]] || { echo "ERROR: MIN_TIME_LEFT_MIN must be an integer (got: $MIN_TIME_LEFT_MIN)" >&2; exit 1; }

# Only the modes that actually run HUMAnN need the tool and the databases: --pending and
# --reset are called from wherever jobs are submitted, which may not have either.
case "$MODE" in
    batch|one|worker)
        case "$INPUT_MODE" in
            kneaddata)  [[ -d "$KNEAD_DIR" ]] || { echo "ERROR: KNEAD_DIR not found: $KNEAD_DIR" >&2; exit 1; } ;;
            cleanifier) [[ -d "$CLEAN_DIR" ]] || { echo "ERROR: CLEAN_DIR not found: $CLEAN_DIR" >&2; exit 1; } ;;
        esac
        command -v humann >/dev/null || { echo "ERROR: humann not in PATH" >&2; exit 1; }
        command -v python3 >/dev/null || { echo "ERROR: python3 not in PATH" >&2; exit 1; }
        [[ -d "$NUCLEOTIDE_DB" ]] || { echo "ERROR: nucleotide database not found: $NUCLEOTIDE_DB" >&2; exit 1; }
        [[ -d "$PROTEIN_DB" ]]    || { echo "ERROR: protein database not found: $PROTEIN_DB" >&2; exit 1; }
        [[ -d "$PATH_DB" ]]       || { echo "ERROR: utility database not found: $PATH_DB" >&2; exit 1; }
        [[ -s "$PATHWAYS_RXN_DB" ]]    || { echo "ERROR: pathways reaction database missing or empty: $PATHWAYS_RXN_DB" >&2; exit 1; }
        [[ -s "$PATHWAYS_STRUCT_DB" ]] || { echo "ERROR: pathways structure database missing or empty: $PATHWAYS_STRUCT_DB" >&2; exit 1; }
        [[ "$PATHWAYS_RXN_DB" != *utility_DEMO* ]]    || { echo "ERROR: PATHWAYS_RXN_DB points at the bundled utility_DEMO database: $PATHWAYS_RXN_DB" >&2; exit 1; }
        [[ "$PATHWAYS_STRUCT_DB" != *utility_DEMO* ]] || { echo "ERROR: PATHWAYS_STRUCT_DB points at the bundled utility_DEMO database: $PATHWAYS_STRUCT_DB" >&2; exit 1; }
        [[ "$MPA_PROFILE_PATTERN" == *"{S}"* ]] || { echo "ERROR: MPA_PROFILE_PATTERN must contain {S}" >&2; exit 1; }
        mkdir -p "$OUTPUT_DIR" "$TMP_DIR"
        mkdir -p "$LOCAL_TMP_ROOT" || { echo "ERROR: cannot create LOCAL_TMP_ROOT: $LOCAL_TMP_ROOT" >&2; exit 1; }
        [[ -d "$LOCAL_TMP_ROOT" && -w "$LOCAL_TMP_ROOT" ]] || { echo "ERROR: LOCAL_TMP_ROOT is not a writable directory: $LOCAL_TMP_ROOT" >&2; exit 1; }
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
cleanup() {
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
    local S="$1"
    IN_R1=""; IN_R2=""
    case "${INPUT_MODE}:${LAYOUT}" in
        kneaddata:pe)
            IN_R1="${KNEAD_DIR}/${S}/${S}_1_kneaddata_paired_1.fastq"
            IN_R2="${KNEAD_DIR}/${S}/${S}_1_kneaddata_paired_2.fastq"
            ;;
        kneaddata:se)
            IN_R1="${KNEAD_DIR}/${S}/${S}_kneaddata.fastq"                                # CHANGEME
            ;;
        cleanifier:pe)
            IN_R1="${CLEAN_DIR}/${S}.clean_1_keep.fq.gz"
            IN_R2="${CLEAN_DIR}/${S}.clean_2_keep.fq.gz"
            ;;
        cleanifier:se)
            IN_R1="${CLEAN_DIR}/${S}.clean_keep.fq.gz"                                    # CHANGEME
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
            echo "[$(date +%H:%M:%S)] FAIL  $ID : no usable input (INPUT_MODE=$INPUT_MODE, LAYOUT=$LAYOUT)" >&2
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
    printf 'sample\tn_genefamilies\tn_reactions\tn_pathways\n' > "$SUMMARY"
    cat "${SUMMARY_PARTS}"/*.tsv >> "$SUMMARY" 2>/dev/null || true

    n_done=0; n_skip=0; n_fail=0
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
