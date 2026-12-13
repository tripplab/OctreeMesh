#!/usr/bin/env bash
# Recompute the per-residue displacement and von Mises stress from the raw FEM
# output (octreemesh.post.res) for Reviewer 1, items 3b and 4.  Wrapper around
# residue_response.py; each STEP below is one command you can also run by hand
# (use --dry-run to print them).  Run with -h for the options.
#
# STEPS (in this order; choose with --steps, e.g. --steps 2,3)
#   0  selftest   checks the code on a tiny synthetic mesh (seconds). RUN THIS FIRST.
#   1  find       lists, per structure and site, the run that will be used
#                 (newest complete run: steps 1-5 done, mesh2pdb PDB present).
#                 Nothing is read from the big files. Check the table.
#   2  extract    one .npz per (structure, site): reads post.res (~26 GB each,
#                 only ~5 GB parsed).  The slow step: expect 10-20 min per run
#                 (measured: 2.5 min for WT 2F0).  Several run at once (--jobs, default chosen from
#                 the cores and the available memory).  Resumable: finished .npz are
#                 skipped (use --force to redo).  Time ONE run first:
#                    ./run_residue_response.sh --steps 2 --structures WT --sites 2F0
#   3  compare    WT vs mutants: summary.md, CSV files (seconds).
#   4  pair       3F0 vs 3F1 of every structure (error bar for the solver; the
#                 two sites are the same discrete problem) (seconds).
#   5  tol-extract  .npz of the tolerance runs in tolerance/<S>/e10-{3,7,9};
#                 e10-5 is the production run: its .npz is copied, not re-read.
#   6  tol-compare  differences with respect to the 1e-9 run (seconds).
#
# Each step writes under  OUTDIR/  (default analysis/results/residue_response):
#   npz/                  <structure>__<site>.npz
#   npz_tol/              tol__<structure>__<tag>.npz
#   compare/summary.md    start reading here; plus rj_stats.csv, mannwhitney.csv,
#                         maxima.csv, rj_per_residue.csv, rj_position_medians.csv
#   pair/<S>_3F0_vs_3F1.md
#   tolerance/tolerance.md
#
# The first thing to look at after step 2 is the "gates" column of
# compare/summary.md (section 1): PASS means that the recomputed legacy values
# agree with the mesh2pdb PDB (same atom-to-mesh mapping) and that the maxima
# agree with extracted_sim_data.json.
set -euo pipefail

script_dir="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
root="$(dirname "$script_dir")"
outdir="$script_dir/results/residue_response"
python="${PYTHON:-python3}"
py="$script_dir/residue_response.py"
structures="WT MUT1 MUT2 MUT3 MUT4 SS"
sites="2F0 2F1 3F0 3F1 5F0"
steps="0,1,2,3,4,5,6"
jobs=""            # empty = choose from the cores and the free memory
mem_per_job=35     # GB assumed per extraction (measured peak: 30.4 GB for WT 2F0)
force=()
dry=0
# tolerance runs: structure -> site they were run at (from pending_01.txt)
tol_structures="WT MUT1 MUT2 MUT3 MUT4"
tol_tags="e10-3 e10-7 e10-9"
tol_ref="e10-9"
young=193

usage() {
    cat <<EOF
Usage: $(basename "$0") [options]

Options:
  --steps LIST           comma-separated steps to run (default: $steps)
  --structures "A B .."  default: "$structures"  (SS is only used for the maxima)
  --sites "A B .."       default: "$sites"
  --root DIR             project folder holding <structure>/runs and tolerance/
                         (default: $root)
  --outdir DIR           results folder (default: $outdir)
  --jobs N               extractions in parallel. Default: automatic, the smaller
                         of the number of cores and (available memory) /
                         (--mem-per-job), at the time the script starts
  --mem-per-job GB       memory assumed for one extraction in the automatic
                         choice (default: $mem_per_job; measured peak 30.4 GB for one
                         extraction, /usr/bin/time -v)
  --young-mpa X          Young's modulus in MPa behind the solver value
                         (default: $young)
  --force                redo extractions whose .npz already exists
  --dry-run              print the commands, run nothing
  -h, --help             this help

Environment: PYTHON selects the interpreter (needs NumPy and SciPy).
Details of the method and the fields: $python $py -h
EOF
}

die() { echo "ERROR: $*" >&2; exit 1; }
need_value() { [[ $# -ge 2 ]] || die "$1 needs a value"; }
while [[ $# -gt 0 ]]; do
    case "$1" in
        --steps)       need_value "$@"; steps="$2"; shift 2 ;;
        --structures)  need_value "$@"; structures="$2"; shift 2 ;;
        --sites)       need_value "$@"; sites="$2"; shift 2 ;;
        --root)        need_value "$@"; root="$2"; shift 2 ;;
        --outdir)      need_value "$@"; outdir="$2"; shift 2 ;;
        --jobs)        need_value "$@"; jobs="$2"; shift 2 ;;
        --mem-per-job) need_value "$@"; mem_per_job="$2"; shift 2 ;;
        --young-mpa)   need_value "$@"; young="$2"; shift 2 ;;
        --force)       force=(--force); shift ;;
        --dry-run)     dry=1; shift ;;
        -h|--help)     usage; exit 0 ;;
        *)             usage >&2; die "unknown option $1" ;;
    esac
done
[[ "$mem_per_job" =~ ^[1-9][0-9]*$ ]] || die "--mem-per-job must be a positive integer (GB)"
if [[ -z "$jobs" ]]; then
    # automatic: limited by the cores and by the memory that is available now
    # (MemAvailable counts reclaimable page cache, which the parsing does not need)
    cores="$(nproc 2>/dev/null || echo 1)"
    avail_gb="$(awk '/^MemAvailable:/ {printf "%d", $2/1048576}' /proc/meminfo 2>/dev/null || echo 0)"
    by_mem=$(( avail_gb / mem_per_job ))
    jobs=$(( by_mem < cores ? by_mem : cores ))
    (( jobs >= 1 )) || jobs=1
    echo "jobs: $jobs (cores $cores, available memory ${avail_gb} GB, ${mem_per_job} GB per job; override with --jobs)" >&2
fi
[[ "$jobs" =~ ^[1-9][0-9]*$ ]] || die "--jobs must be a positive integer"

want() { [[ ",$steps," == *",$1,"* ]]; }

# run a command, or only print it with --dry-run
run() {
    echo "+ $*" >&2
    (( dry )) || "$@"
}

npz="$outdir/npz"
npz_tol="$outdir/npz_tol"
mkdir -p "$npz" "$npz_tol" "$outdir/compare" "$outdir/pair" "$outdir/tolerance"

# throttle background jobs to $jobs
wait_slot() { while (( $(jobs -rp | wc -l) >= jobs )); do wait -n || true; done; }
# A bare `wait` always returns 0, so each background job records its own failure
# in $faillog; report_failures waits for all jobs and stops if any is recorded.
faillog="$(mktemp)"
trap 'rm -f "$faillog"' EXIT
report_failures() {
    wait
    [[ -s "$faillog" ]] || return 0
    echo "FAILED $1:" >&2
    sed 's/^/  /' "$faillog" >&2
    die "$(wc -l < "$faillog") $1 failed (see the messages above)"
}

# ---------------------------------------------------------------- step 0
if want 0; then
    echo "== step 0: selftest" >&2
    run "$python" "$py" selftest
fi

# ---------------------------------------------------------------- step 1
# find_run STRUCTURE SITE -> prints the run directory (empty if none)
find_run() { "$python" "$py" find-run "$root/$1" "$2" 2>/dev/null || true; }

if want 1; then
    echo "== step 1: runs that will be used" >&2
    printf '%-6s %-4s %s\n' structure site run
    for s in $structures; do
        for site in $sites; do
            d="$(find_run "$s" "$site")"
            printf '%-6s %-4s %s\n' "$s" "$site" "${d:-<none: no complete run>}"
        done
    done
fi

# ---------------------------------------------------------------- step 2
if want 2; then
    echo "== step 2: extract (slow)" >&2
    for s in $structures; do
        for site in $sites; do
            d="$(find_run "$s" "$site")"
            if [[ -z "$d" ]]; then echo "skip $s $site: no complete run" >&2; continue; fi
            wait_slot
            if (( dry )); then
                run "$python" "$py" extract "$d" --structure "$s" --site "$site" \
                    --young-mpa "$young" --out "$npz/${s}__${site}.npz" "${force[@]}"
            else
                { run "$python" "$py" extract "$d" --structure "$s" --site "$site" \
                    --young-mpa "$young" --out "$npz/${s}__${site}.npz" "${force[@]}" \
                    || echo "$s $site" >> "$faillog"; } 2> >(sed -u "s/^/[$s $site] /" >&2) &
            fi
        done
    done
    report_failures "extractions"
fi

# ---------------------------------------------------------------- step 3
if want 3; then
    echo "== step 3: compare" >&2
    run "$python" "$py" compare --npz-dir "$npz" --out-dir "$outdir/compare" \
        --structures $structures --sites $sites
    echo "read: $outdir/compare/summary.md" >&2
fi

# ---------------------------------------------------------------- step 4
if want 4; then
    echo "== step 4: pair 3F0 vs 3F1" >&2
    for s in $structures; do
        a="$npz/${s}__3F0.npz"; b="$npz/${s}__3F1.npz"
        if [[ -f "$a" && -f "$b" ]] || (( dry )); then
            run "$python" "$py" pair "$a" "$b" --out "$outdir/pair/${s}_3F0_vs_3F1.md" > /dev/null
        else
            echo "skip $s: needs both 3F0 and 3F1" >&2
        fi
    done
fi

# ---------------------------------------------------------------- step 5
if want 5; then
    echo "== step 5: tolerance extract (slow)" >&2
    for s in $tol_structures; do
        src="$root/tolerance/$s/e10-5"          # symbolic link to the production run
        [[ -d "$src" ]] || { echo "skip $s: $src not found" >&2; continue; }
        # site of that run (from its manifest)
        site="$("$python" -c "import json,sys; m=json.load(open(sys.argv[1])); print('%sF%s'%(m['fold_type'],m['fold_index']))" "$src/manifest.json")"
        # e10-5 = production run: copy its .npz (extracted in step 2) instead of reading 26 GB again
        if [[ -f "$npz/${s}__${site}.npz" ]]; then
            run cp -n "$npz/${s}__${site}.npz" "$npz_tol/tol__${s}__e10-5.npz"
        else
            echo "note: $npz/${s}__${site}.npz missing (run step 2 for $s $site); e10-5 not available" >&2
        fi
        for tag in $tol_tags; do
            [[ -d "$root/tolerance/$s/$tag" ]] || { echo "skip $s $tag: no folder" >&2; continue; }
            wait_slot
            if (( dry )); then
                run "$python" "$py" extract "$root/tolerance/$s/$tag" --atoms-from "$src" \
                    --structure "$s" --site "$site" --young-mpa "$young" \
                    --out "$npz_tol/tol__${s}__${tag}.npz" "${force[@]}"
            else
                { run "$python" "$py" extract "$root/tolerance/$s/$tag" --atoms-from "$src" \
                    --structure "$s" --site "$site" --young-mpa "$young" \
                    --out "$npz_tol/tol__${s}__${tag}.npz" "${force[@]}" \
                    || echo "tol $s $tag" >> "$faillog"; } 2> >(sed -u "s/^/[tol $s $tag] /" >&2) &
            fi
        done
    done
    report_failures "tolerance extractions"
fi

# ---------------------------------------------------------------- step 6
if want 6; then
    echo "== step 6: tolerance compare" >&2
    run "$python" "$py" tolerance --npz-dir "$npz_tol" --structures $tol_structures \
        --tags e10-3 e10-5 e10-7 e10-9 --reference "$tol_ref" --out "$outdir/tolerance/tolerance.md" > /dev/null
    echo "read: $outdir/tolerance/tolerance.md" >&2
fi
echo "done." >&2
