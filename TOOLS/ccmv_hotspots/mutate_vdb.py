#!/usr/bin/env python3
"""Build GLY mutants of a viral capsid VIPERdb/PDB file.

A mutation token is <TYPE><NUMBER> (e.g. PRO99), optionally followed by
":<chain>" to restrict it to one chain (e.g. PRO99:A). The residue type in the
file must match TYPE. Each matching residue (every chain, every one of the 60
icosahedral copies) is truncated to the GLY backbone: only N, CA, C, O (and
OXT, if present) are kept and the residue is renamed GLY.

Output is protein-only: RNA / HETATM / water records are dropped. All other
lines (REMARK, TER, END, ...) and the fixed-column format are preserved.

Example:
    mutate_vdb.py --input WT/1cwp_full.vdb --out MUT1/1cwp_full.vdb \
        --mutate PRO99 PHE120 GLU176 ARG179 PRO188 VAL189
"""
import argparse
import re
import sys
from collections import defaultdict

AA = {
    "ALA", "ARG", "ASN", "ASP", "CYS", "GLN", "GLU", "GLY", "HIS", "ILE",
    "LEU", "LYS", "MET", "PHE", "PRO", "SER", "THR", "TRP", "TYR", "VAL",
}
KEEP_ATOMS = {"N", "CA", "C", "O", "OXT"}
TOKEN = re.compile(r"^([A-Za-z]{3})(-?\d+)([A-Za-z]?)(?::(\w))?$")


def parse_token(tok):
    m = TOKEN.match(tok)
    if not m:
        sys.exit(f"error: bad mutation '{tok}' (expected e.g. PRO99 or PRO99:A)")
    resname, num, icode, chain = m.groups()
    resname = resname.upper()
    if resname not in AA:
        sys.exit(f"error: '{tok}': {resname} is not a standard amino acid")
    if resname == "GLY":
        sys.exit(f"error: '{tok}': residue is already GLY")
    return resname, int(num), icode, chain


def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--input", required=True, help="input capsid .vdb/.pdb")
    ap.add_argument("--mutate", required=True, nargs="+", metavar="RESNUM",
                    help="residues to mutate to GLY, e.g. PRO99 PHE120")
    ap.add_argument("--out", required=True, help="output .vdb")
    ap.add_argument("--strict", action="store_true",
                    help="error out if a requested residue is missing in any "
                         "chain that has the residue range, or never found")
    args = ap.parse_args()

    targets = {}  # (resseq, icode) -> list of (resname, chain-or-None)
    for tok in args.mutate:
        resname, num, icode, chain = parse_token(tok)
        targets.setdefault((num, icode), []).append((resname, chain))

    with open(args.input) as fh:
        lines = fh.readlines()

    # Pass 1: which residue instances (chain, resseq, icode) exist, and their names.
    present = defaultdict(set)      # chain -> {(resseq, icode)}
    for ln in lines:
        if ln.startswith("ATOM") and ln[17:20] in AA:
            present[ln[21]].add((int(ln[22:26]), ln[26].strip()))

    # Pass 2: rewrite. Residue copies share chain ids, so count a residue
    # instance each time (chain, resseq, icode, resname) changes in file order.
    out = []
    counts = defaultdict(int)       # (resseq, icode, chain) -> mutated instances
    n_dropped = n_removed = 0
    last_kept_is_atom = False
    prev = None
    for ln in lines:
        rec = ln[:6].strip()
        if rec in ("ATOM", "HETATM"):
            resname = ln[17:20]
            if rec == "HETATM" or resname not in AA:
                n_dropped += 1
                continue
            chain = ln[21]
            key = (int(ln[22:26]), ln[26].strip())
            hit = [w for w, c in targets.get(key, []) if c is None or c == chain]
            if hit:
                if resname not in hit:
                    sys.exit(f"error: residue {key[0]} in chain {chain} is "
                             f"{resname}, not {hit[0]}")
                inst = (chain, ln[22:27])
                if inst != prev:
                    counts[key + (chain,)] += 1
                prev = inst
                if ln[12:16].strip() not in KEEP_ATOMS:
                    n_removed += 1
                    continue
                ln = ln[:17] + "GLY" + ln[20:]
            else:
                prev = None
            out.append(ln)
            last_kept_is_atom = True
        elif rec == "TER":
            prev = None
            if last_kept_is_atom:
                out.append(ln)
            last_kept_is_atom = False
        else:
            out.append(ln)

    sys.stderr.write(f"{args.input} -> {args.out}\n")
    total = 0
    missing = False
    for (num, icode), lst in sorted(targets.items()):
        for resname, wchain in lst:
            per_chain = {c: counts.get((num, icode, c), 0) for c in sorted(present)}
            tot = sum(per_chain.values())
            total += tot
            detail = ", ".join(f"{c}:{n}" for c, n in per_chain.items())
            sys.stderr.write(f"  {resname}{num}{icode}: {tot} residues ({detail})\n")
            absent = [c for c, n in per_chain.items()
                      if n == 0 and (wchain is None or wchain == c)]
            if tot == 0:
                missing = True
                sys.stderr.write(f"  WARNING: {resname}{num}{icode} not found\n")
            elif absent:
                missing = True
                sys.stderr.write(f"  WARNING: {resname}{num}{icode} absent in chain(s) "
                                 f"{','.join(absent)}\n")
    sys.stderr.write(f"total mutated residues: {total}; side-chain atoms removed: "
                     f"{n_removed}; non-protein records dropped: {n_dropped}\n")
    if args.strict and missing:
        sys.exit("error: --strict and some requested residues were missing; "
                 "nothing written")

    with open(args.out, "w") as fh:
        fh.writelines(out)


if __name__ == "__main__":
    main()
