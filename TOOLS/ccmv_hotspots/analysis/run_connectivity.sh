#!/usr/bin/env bash
# Run subunit_connectivity.py on several capsid structures and compare them
# with the first one (the reference). Run with -h for the options.
set -euo pipefail

script_dir="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
root="$(dirname "$script_dir")"
outdir="$script_dir/results"
radii="mesher"
structures="WT MUT1 MUT2 MUT3 MUT4 SS"
pattern="*F2id0_R1.00*"
jobs=1
force=()
inflation=()
min_nodes=10
compare_only=0
major_nodes=500
python="${PYTHON:-python3}"

usage() {
    cat <<EOF
Usage: $(basename "$0") [options]

Analyzes inter-subunit connectivity for each structure, then compares every
structure with the first one listed.

Options:
  --vdw_radii SET          mesher | bondi | alvarez (default: $radii)
  --no_radius_inflation    use nominal radii (no 0.99/percentage enlargement)
  --structures "A B ..."   folders under the root; the first is the reference
                           (default: "$structures")
  --root DIR               project folder holding <structure>/runs/ (default: $root)
  --pattern GLOB           run directory to use; must match exactly one per
                           structure (default: $pattern)
  --outdir DIR             results go to DIR/<radius set>[_nominal]/
                           (default: $outdir)
  --min_nodes N            flag protein pairs sharing fewer than N nodes
                           (default: $min_nodes)
  --major_nodes N          comparison: pairs sharing at least N nodes in the
                           reference are 'large' contacts (default: $major_nodes)
  --compare_only           redo only the comparison from existing analyses
                           (overwrites the previous comparison)
  --jobs N                 structures analyzed at the same time (default: $jobs);
                           memory use grows with N
  --force                  overwrite existing results
  -h, --help               show this help

Environment: PYTHON selects the interpreter (needs NumPy). Default: python3.
For details of the method: $python $script_dir/subunit_connectivity.py -h
EOF
}

die() { echo "ERROR: $*" >&2; exit 1; }
need_value() { [[ $# -ge 2 ]] || die "$1 needs a value"; }

while [[ $# -gt 0 ]]; do
    case "$1" in
        --vdw_radii)           need_value "$@"; radii="$2"; shift 2 ;;
        --no_radius_inflation) inflation=(--no_radius_inflation); shift ;;
        --structures)          need_value "$@"; structures="$2"; shift 2 ;;
        --root)                need_value "$@"; root="$2"; shift 2 ;;
        --pattern)             need_value "$@"; pattern="$2"; shift 2 ;;
        --outdir)              need_value "$@"; outdir="$2"; shift 2 ;;
        --min_nodes)           need_value "$@"; min_nodes="$2"; shift 2 ;;
        --jobs)                need_value "$@"; jobs="$2"; shift 2 ;;
        --force)               force=(--force); shift ;;
        --compare_only)        compare_only=1; shift ;;
        --major_nodes)         need_value "$@"; major_nodes="$2"; shift 2 ;;
        -h|--help)             usage; exit 0 ;;
        *)                     usage >&2; die "unknown option: $1" ;;
    esac
done

case "$radii" in mesher|bondi|alvarez) ;; *) die "--vdw_radii must be mesher, bondi or alvarez" ;; esac
[[ "$jobs" =~ ^[1-9][0-9]*$ ]] || die "--jobs must be a positive integer"
read -r -a names <<< "$structures"
[[ ${#names[@]} -ge 1 ]] || die "no structures given"

out="$outdir/$radii"
[[ ${#inflation[@]} -eq 0 ]] || out="${out}_nominal"

run_compare() {
    local name variants=()
    for name in "${names[@]:1}"; do variants+=("$out/$name"); done
    "$python" "$script_dir/subunit_connectivity.py" compare --reference "$out/${names[0]}" \
        "${variants[@]}" --outdir "$out/comparison" --major_nodes "$major_nodes" "$@" 2>&1 \
        | tee "$out/logs/compare.log"
    echo "Summary: $out/comparison/summary.md"
}

if [[ $compare_only -eq 1 ]]; then
    [[ ${#names[@]} -gt 1 ]] || die "a comparison needs at least two structures"
    for name in "${names[@]}"; do
        [[ -f "$out/$name/contacts.npz" ]] || die "$out/$name has no finished analysis"
    done
    mkdir -p "$out/logs"
    run_compare --force
    exit 0
fi

# Check every input before starting any long computation.
declare -A run_dir
shopt -s nullglob
for name in "${names[@]}"; do
    matches=("$root/$name/runs/"$pattern/)
    [[ ${#matches[@]} -eq 1 ]] || die "$name: expected one run directory matching '$pattern', found ${#matches[@]}"
    run_dir[$name]="${matches[0]%/}"
    [[ -f "${run_dir[$name]}/octreemesh.geometry.dat" ]] || die "$name: no octreemesh.geometry.dat"
    if [[ ${#force[@]} -eq 0 && -e "$out/$name/contacts.npz" ]]; then
        die "$out/$name already has results (use --force)"
    fi
done
shopt -u nullglob
if [[ ${#force[@]} -eq 0 && -e "$out/comparison/summary.md" ]]; then
    die "$out/comparison already has results (use --force)"
fi

mkdir -p "$out/logs"

analyze_one() {
    local name="$1"
    "$python" "$script_dir/subunit_connectivity.py" analyze "${run_dir[$name]}" \
        --name "$name" --outdir "$out/$name" --vdw_radii "$radii" --min_nodes "$min_nodes" \
        ${inflation[@]+"${inflation[@]}"} ${force[@]+"${force[@]}"} 2>&1 | tee "$out/logs/$name.log"
}

failed=0
pids=()
wait_batch() {
    local pid
    for pid in ${pids[@]+"${pids[@]}"}; do wait "$pid" || failed=1; done
    pids=()
}
for name in "${names[@]}"; do
    analyze_one "$name" &
    pids+=("$!")
    if [[ ${#pids[@]} -ge $jobs ]]; then wait_batch; fi
    [[ $failed -eq 0 ]] || break
done
wait_batch
[[ $failed -eq 0 ]] || die "an analysis failed; see $out/logs/"

if [[ ${#names[@]} -gt 1 ]]; then
    run_compare ${force[@]+"${force[@]}"}
fi
