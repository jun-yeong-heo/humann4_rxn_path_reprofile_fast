#!/usr/bin/env python3
"""Fast, exact batch re-profiling of HUMAnN v4.0.0.alpha.1 reactions and pathways.

Rebuilds *_3_reactions.tsv and *_4_pathabundance.tsv from existing *_2_genefamilies.tsv
tables, without re-running Bowtie2 or DIAMOND.

HUMAnN loads the whole gene -> reaction database for every sample, although only the genes
present in that sample can contribute. This script streams the full database once, keeps an
index of the genes seen anywhere in the cohort, and hands HUMAnN a small per-sample database
that holds only that sample's genes. HUMAnN itself still does all of the quantification
(gap filling, MinPath), so the results match a run against the full database: verified with
identical features and a maximum relative difference of 3.519e-15.

Each sample runs in a node-local temporary directory, because MinPath creates and deletes
thousands of small files that stall network storage. Finished samples are skipped on re-run.

Output:
    <out-dir>/samples/<sample>_3_reactions.tsv
    <out-dir>/samples/<sample>_4_pathabundance.tsv
    <out-dir>/samples/<sample>_0.log
    <out-dir>/logs/<sample>.stdout.log

Example:
    python reprofile_humann4_fast.py \\
        --genefamilies-glob "/path/to/humann_out/*/*_2_genefamilies.tsv" \\
        --full-db /path/to/humann_v4_alpha/full_mapping_v4_alpha \\
        --out-dir /path/to/reprofiled \\
        --workers 16

Exit status: 0 if every sample is done or skipped, 1 if any sample failed.
"""
import argparse
import bz2
import gc
import glob
import gzip
import multiprocessing as mp
import os
import shutil
import subprocess
import sys
import tempfile
import time
from collections import defaultdict
from multiprocessing.pool import ThreadPool

RXN_DB_NAME = "metacyc_reactions_level4ec_only.uniref.bz2"
STRUCT_DB_NAME = "metacyc_pathways_structured_filtered_v24_subreactions"
SAMPLE_SUFFIXES = ("_2_genefamilies.tsv", "_genefamilies.tsv", ".tsv")
# The pathway table marks a sample as finished, so it is published last.
OUTPUT_SUFFIXES = ("_0.log", "_3_reactions.tsv", "_4_pathabundance.tsv")
DUMMY_RXN = "DUMMY-RXN\t0.0.0.0\tDUMMY_GENE_0000\n"
MIN_DONE_BYTES = 200

# Set once in main() and only read by the workers, which share them through fork.
RXN_PREFIXES = []   # reaction index -> "reaction ID\tEC number"
GENE_TO_RXNS = {}   # gene ID -> reaction index (int), or a tuple of them
STRUCT_DB = ""
FULL_DB = ""
OUT_SAMPLES = ""
OUT_LOGS = ""
LOCAL_TMP = ""
THREADS = 1
OVERWRITE = False


def sample_id(gf_path):
    name = os.path.basename(gf_path)
    for suffix in SAMPLE_SUFFIXES:
        if name.endswith(suffix):
            return name[:-len(suffix)]
    return name


def scan_genes_in_file(gf_path):
    """Return the unstratified gene family IDs of one table (UniRef90_* and UniClust90_*)."""
    seen = set()
    with open(gf_path, "r") as fh:
        for line in fh:
            if line[0] == "#":
                continue
            feat = line.rstrip("\r\n").split("\t", 1)[0]
            if not feat or "|" in feat or feat in ("READS_UNMAPPED", "UNMAPPED"):
                continue
            seen.add(feat)
    return seen


def open_rxn_db(path):
    if path.endswith(".bz2"):
        return bz2.open(path, "rt")
    if path.endswith(".gz"):
        return gzip.open(path, "rt")
    return open(path, "r")


def load_rxn_index(rxn_db_path, cohort_genes):
    """Stream the reactions database once and index only the genes in cohort_genes.

    Columns: 0 = reaction ID, 1 = EC number, 2: = gene IDs. Most genes belong to a single
    reaction, so those store a bare int instead of a tuple to keep the index small.
    """
    t0 = time.time()
    prefixes = []
    g2r = {}
    with open_rxn_db(rxn_db_path) as fh:
        for line in fh:
            if line[0] == "#":
                continue
            parts = line.rstrip("\r\n").split("\t")
            if len(parts) <= 2:
                continue
            ridx = len(prefixes)
            prefixes.append(parts[0] + "\t" + parts[1])
            for g in parts[2:]:
                if g not in cohort_genes:
                    continue
                prev = g2r.get(g)
                if prev is None:
                    g2r[g] = ridx
                elif type(prev) is int:
                    if prev != ridx:
                        g2r[g] = (prev, ridx)
                elif ridx not in prev:
                    g2r[g] = prev + (ridx,)
    print(f"[INIT] Indexed {len(g2r):,} matched genes across {len(prefixes):,} reactions "
          f"in {time.time() - t0:.1f}s", flush=True)
    return prefixes, g2r


def publish(src, dst):
    """Copy across filesystems, then rename, so dst never exists half-written."""
    tmp_dst = dst + ".part"
    shutil.copy2(src, tmp_dst)
    os.replace(tmp_dst, dst)


def run_one(gf_path):
    """Re-profile one sample; return (sample, status, seconds, genes, reactions, entries)."""
    t0 = time.time()
    sample = sample_id(gf_path)
    out_pwy = os.path.join(OUT_SAMPLES, f"{sample}_4_pathabundance.tsv")
    if not OVERWRITE and os.path.exists(out_pwy) and os.path.getsize(out_pwy) > MIN_DONE_BYTES:
        return (sample, "SKIP", 0.0, 0, 0, 0)

    seen = scan_genes_in_file(gf_path)
    rxn_hits = defaultdict(list)
    n_entries = 0
    for g in seen:
        hit = GENE_TO_RXNS.get(g)
        if hit is None:
            continue
        for ridx in (hit,) if type(hit) is int else hit:
            rxn_hits[ridx].append(g)
            n_entries += 1

    work_dir = tempfile.mkdtemp(prefix=f"h4_{sample}_", dir=LOCAL_TMP)
    try:
        tmp_rxn = os.path.join(work_dir, f"{sample}.rxns.uniref")
        with open(tmp_rxn, "w") as fout:
            for ridx, genes in rxn_hits.items():
                fout.write(RXN_PREFIXES[ridx] + "\t" + "\t".join(genes) + "\n")
            if not rxn_hits:
                # HUMAnN must never receive an empty database.
                fout.write(DUMMY_RXN)

        cmd = [
            "humann",
            "--input", gf_path,
            "--output", work_dir,
            "--output-basename", sample,
            "--threads", str(THREADS),
            "--pathways-database", f"{tmp_rxn},{STRUCT_DB}",
            "--utility-database", FULL_DB,
            "--gap-fill", "on",
            "--minpath", "on",
            "--pathways", "metacyc",
            "--output-format", "tsv",
            "--remove-temp-output",
        ]
        with open(os.path.join(OUT_LOGS, f"{sample}.stdout.log"), "w") as lf:
            rc = subprocess.run(cmd, stdout=lf, stderr=subprocess.STDOUT).returncode

        if rc != 0:
            status = f"FAIL({rc})"
        else:
            for suffix in OUTPUT_SUFFIXES:
                src = os.path.join(work_dir, sample + suffix)
                if suffix == "_0.log" and not os.path.exists(src):
                    continue  # the tables are required, the log is not
                publish(src, os.path.join(OUT_SAMPLES, sample + suffix))
            status = "DONE"
    except OSError as exc:
        # A missing output table or a full disk fails this sample, not the whole batch.
        status = f"FAIL({exc})"
    finally:
        shutil.rmtree(work_dir, ignore_errors=True)

    return (sample, status, time.time() - t0, len(seen), len(rxn_hits), n_entries)


def make_pool(n_workers):
    if "fork" in mp.get_all_start_methods():
        return mp.get_context("fork").Pool(processes=n_workers)
    # Without fork every process would need its own copy of the index. Threads share it, and
    # they spend nearly all of their time waiting for the humann subprocess anyway.
    print("[INIT] 'fork' is unavailable on this platform; using threads", flush=True)
    return ThreadPool(processes=n_workers)


def parse_args():
    ap = argparse.ArgumentParser(
        description="Rebuild HUMAnN 4 alpha reactions and pathway tables from existing "
                    "gene families tables, without re-running any alignment.")
    ap.add_argument("--genefamilies-glob", required=True,
                    help="quoted glob matching the *_2_genefamilies.tsv (or *_genefamilies.tsv) files")
    ap.add_argument("--full-db", required=True,
                    help="full_mapping_v4_alpha utility database directory")
    ap.add_argument("--rxn-db", default=None,
                    help=f"reactions database, .bz2, .gz or plain text (default: <full-db>/{RXN_DB_NAME})")
    ap.add_argument("--out-dir", required=True, help="output directory")
    ap.add_argument("--workers", type=int, default=16,
                    help="samples processed in parallel (default: %(default)s)")
    ap.add_argument("--threads-per-worker", type=int, default=1,
                    help="humann --threads for each sample (default: %(default)s)")
    ap.add_argument("--local-tmp", default=f"/tmp/humann4_reprofile_{os.environ.get('USER', 'user')}",
                    help="node-local scratch directory (default: %(default)s)")
    ap.add_argument("--only", default=None, metavar="SAMPLE", help="process this sample ID only")
    ap.add_argument("--overwrite", action="store_true", help="redo samples that are already finished")
    args = ap.parse_args()
    if args.workers < 1 or args.threads_per_worker < 1:
        ap.error("--workers and --threads-per-worker must be at least 1")
    return args


def check_databases(full_db, rxn_db, struct_db):
    if not os.path.isdir(full_db):
        sys.exit(f"ERROR: --full-db is not a directory: {full_db}")
    for label, path in (("reactions", rxn_db), ("pathway structure", struct_db)):
        if not os.path.isfile(path) or os.path.getsize(path) == 0:
            sys.exit(f"ERROR: {label} database missing or empty: {path}")
    for path in (full_db, rxn_db, struct_db):
        if "utility_DEMO" in path:
            sys.exit(f"ERROR: this is the bundled utility_DEMO database, not the full one: {path}")


def find_inputs(pattern, only):
    files = sorted(glob.glob(pattern))
    if only:
        files = [f for f in files if sample_id(f) == only]
    if not files:
        sys.exit(f"ERROR: no gene families files match {pattern}" + (f" with sample ID {only}" if only else ""))
    by_sample = {}
    for f in files:
        other = by_sample.setdefault(sample_id(f), f)
        if other != f:
            sys.exit(f"ERROR: two inputs share the sample ID {sample_id(f)}: {other} and {f}")
    return files


def main():
    global RXN_PREFIXES, GENE_TO_RXNS, STRUCT_DB, FULL_DB
    global OUT_SAMPLES, OUT_LOGS, LOCAL_TMP, THREADS, OVERWRITE
    args = parse_args()

    FULL_DB = args.full_db
    STRUCT_DB = os.path.join(FULL_DB, STRUCT_DB_NAME)
    rxn_db = args.rxn_db or os.path.join(FULL_DB, RXN_DB_NAME)
    check_databases(FULL_DB, rxn_db, STRUCT_DB)
    if shutil.which("humann") is None:
        sys.exit("ERROR: humann not in PATH")
    files = find_inputs(args.genefamilies_glob, args.only)

    THREADS = args.threads_per_worker
    OVERWRITE = args.overwrite
    OUT_SAMPLES = os.path.join(args.out_dir, "samples")
    OUT_LOGS = os.path.join(args.out_dir, "logs")
    LOCAL_TMP = args.local_tmp
    for d in (OUT_SAMPLES, OUT_LOGS, LOCAL_TMP):
        os.makedirs(d, exist_ok=True)

    t_scan = time.time()
    cohort_genes = set()
    for f in files:
        cohort_genes.update(scan_genes_in_file(f))
    print(f"[INIT] Targets: {len(files)} samples | {len(cohort_genes):,} unique gene IDs scanned "
          f"in {time.time() - t_scan:.1f}s | workers={args.workers} | local_tmp={LOCAL_TMP}", flush=True)

    RXN_PREFIXES, GENE_TO_RXNS = load_rxn_index(rxn_db, cohort_genes)
    del cohort_genes
    # Keep the garbage collector away from the index, so its pages stay shared after fork.
    gc.collect()
    gc.freeze()

    t_all = time.time()
    n_done = n_skip = n_fail = 0
    with make_pool(min(args.workers, len(files))) as pool:
        for i, (sample, status, dt, n_u, n_r, n_e) in enumerate(pool.imap_unordered(run_one, files), 1):
            if status == "DONE":
                n_done += 1
            elif status == "SKIP":
                n_skip += 1
            else:
                n_fail += 1
            print(f"[{i}/{len(files)}] {status:6s} {sample}  "
                  f"({dt:.1f}s | {n_u:,} genes -> {n_r:,} rxns, {n_e:,} entries)", flush=True)

    print(f"[END] done={n_done} skip={n_skip} fail={n_fail} | wall={time.time() - t_all:.1f}s", flush=True)
    return 1 if n_fail else 0


if __name__ == "__main__":
    sys.exit(main())
