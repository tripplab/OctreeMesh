#!/usr/bin/env bash
# Generate the 20 matched random-control mutant capsids (R28_01..R28_10, R25_01..R25_10).
#
# Reads random_sets_vs_mut1.csv (rows whose set name starts with "R"), and for each row
# runs mutate_vdb.py on the WT capsid, writing:  <this dir>/<set>/1cwp_full.vdb
# Each set also gets a mutate.log with the mutate_vdb.py report.
#
# Usage:   ./generate.sh [-n] [-f]
#   -n   dry run: print the commands, write nothing
#   -f   overwrite existing outputs (default: skip sets whose output already exists)
# Env overrides: WT_VDB=path/to/1cwp_full.vdb   MUTATE=path/to/mutate_vdb.py

set -euo pipefail

HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
WT_VDB="${WT_VDB:-$HERE/../WT/1cwp_full.vdb}"
MUTATE="${MUTATE:-$HERE/../mutate_vdb.py}"
TABLE="$HERE/random_sets_vs_mut1.csv"
EXPECTED_MUTATIONS=1080   # 6 residues x 180 capsid proteins

DRY=0; FORCE=0
while getopts "nf" opt; do
  case "$opt" in
    n) DRY=1 ;;
    f) FORCE=1 ;;
    *) echo "usage: $0 [-n] [-f]" >&2; exit 2 ;;
  esac
done

[[ -f "$WT_VDB" ]] || { echo "error: WT capsid not found: $WT_VDB" >&2; exit 1; }
[[ -f "$MUTATE" ]] || { echo "error: mutate_vdb.py not found: $MUTATE" >&2; exit 1; }
[[ -f "$TABLE"  ]] || { echo "error: table not found: $TABLE" >&2; exit 1; }

n_done=0; n_skip=0
# CSV: set,residues,atoms_per_copy,... (no commas inside the first two fields)
while IFS=, read -r set residues atoms _rest; do
  [[ "$set" == R* ]] || continue
  out_dir="$HERE/$set"
  out="$out_dir/1cwp_full.vdb"

  if [[ -f "$out" && $FORCE -eq 0 ]]; then
    echo "[skip] $set (exists; use -f to overwrite)"
    n_skip=$((n_skip + 1)); continue
  fi

  # shellcheck disable=SC2206
  muts=($residues)   # e.g. LYS42 ALA117 ... (word-split on purpose)
  echo "[run ] $set: ${muts[*]}  (${atoms} side-chain atoms/copy)"
  if [[ $DRY -eq 1 ]]; then
    echo "       python3 -I $MUTATE --input $WT_VDB --out $out --mutate ${muts[*]} --strict"
    continue
  fi

  mkdir -p "$out_dir"
  python3 -I "$MUTATE" --input "$WT_VDB" --out "$out" --mutate "${muts[@]}" --strict \
      2> "$out_dir/mutate.log"

  got="$(sed -n 's/^total mutated residues: \([0-9]*\);.*/\1/p' "$out_dir/mutate.log")"
  if [[ "$got" != "$EXPECTED_MUTATIONS" ]]; then
    echo "error: $set mutated $got residues, expected $EXPECTED_MUTATIONS (see $out_dir/mutate.log)" >&2
    exit 1
  fi
  n_done=$((n_done + 1))
done < "$TABLE"

echo "done: $n_done generated, $n_skip skipped"
