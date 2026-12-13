#!/usr/bin/env python3
"""Select random-control GLY mutant sets matched to a reference (MUT1) set.

Pipeline (see method.txt for the reasoning behind every step):
  1. Read the capsid (.vdb), split it into subunits, take one representative copy
     of each of chains A, B, C.
  2. Classify neighbouring subunits of each representative as 2-fold, pentamer or
     quasi-6-fold by the CA-superposition rotation angle.
  3. Build the candidate pool from the VIPERdb contact table: residues in the
     2-fold + pentamer + quasi-6-fold interface columns, minus the reference
     hotspots, GLY, and residues not present in all three chains.
  4. For each residue measure, per asymmetric unit (A+B+C):
       - side-chain atoms removed by a GLY mutation,
       - heavy-atom contacts (<= cutoff) lost to other subunits, by interface type,
       - side-chain surface area buried by assembly (Shrake-Rupley).
  5. Enumerate all 6-residue subsets of the pool; keep those with exactly the
     requested number of side-chain atoms per copy and with union contacts,
     2-fold contacts and buried area within +/- tol of the reference set.
  6. For each atom budget pick N sets that overlap as little as possible
     (seeded greedy selection).
  7. Write a CSV with the reference rows and the selected sets.

Needs numpy and scipy. Example (reproduces mutants/random_sets_vs_mut1.csv):
    python3 select_controls.py --vdb ../WT/1cwp_full.vdb \
        --contacts ../1cwp_contacts.csv --out random_sets_vs_mut1.csv
"""
import argparse
import collections
import csv
import itertools
import random
import re
import sys

import numpy as np
from scipy.spatial import cKDTree

AA = {"ALA", "ARG", "ASN", "ASP", "CYS", "GLN", "GLU", "GLY", "HIS", "ILE",
      "LEU", "LYS", "MET", "PHE", "PRO", "SER", "THR", "TRP", "TYR", "VAL"}
BACKBONE = {"N", "CA", "C", "O", "OXT"}          # atoms kept by a GLY mutation
VDW = {"C": 1.70, "N": 1.55, "O": 1.52, "S": 1.80, "P": 1.80}   # Angstrom
PROBE = 1.4
N_SPHERE = 200

COLS_2FOLD = {"C1-C10 (I-2)", "A2-B1 (Q-2)"}
COLS_EXTRA = {"A1-A2 (I-5)", "B1-C2 (Q-6)", "B1-C10 (Q-6)"}
IFACE_TYPES = ("2f", "5f", "q6")                 # summed into "union"


def log(*a):
    print(*a, file=sys.stderr)


# ----------------------------------------------------------------------------
# 1. structure
# ----------------------------------------------------------------------------
class Capsid:
    def __init__(self, path, cutoff):
        self.cutoff = cutoff
        sid, res, rname, aname, xyz, rad = [], [], [], [], [], []
        self.chain = []                      # chain id ("N" = nucleic) per subunit
        prev = None
        with open(path) as fh:
            for ln in fh:
                if ln.startswith("TER"):
                    prev = None
                    continue
                if not ln.startswith("ATOM"):
                    continue
                rn, ch, r = ln[17:20], ln[21], int(ln[22:26])
                nuc = rn not in AA
                key = "N" if nuc else ch
                if prev is None or prev[0] != key or (not nuc and r < prev[1]):
                    self.chain.append(key)
                prev = (key, r)
                name = ln[12:16].strip()
                sid.append(len(self.chain) - 1)
                res.append(r)
                rname.append(rn)
                aname.append(name)
                xyz.append((float(ln[30:38]), float(ln[38:46]), float(ln[46:54])))
                rad.append(VDW.get(name[0], 1.70))
        self.sid = np.array(sid)
        self.res = np.array(res)
        self.rname = np.array(rname)
        self.aname = np.array(aname)
        self.xyz = np.array(xyz)
        self.rad = np.array(rad)
        self.prot = np.array([r in AA for r in rname])
        self.sidechain = np.array([a not in BACKBONE for a in aname])
        self.tree = cKDTree(self.xyz)
        self.maxrad = self.rad.max()
        u = np.arange(N_SPHERE) + 0.5
        phi, th = np.arccos(1 - 2 * u / N_SPHERE), np.pi * (1 + 5 ** 0.5) * u
        self.sphere = np.c_[np.cos(th) * np.sin(phi), np.sin(th) * np.sin(phi), np.cos(phi)]
        log("subunits:", dict(collections.Counter(self.chain)))

        # one representative copy per chain, and its neighbour classification
        self.rep = {c: self.chain.index(c) for c in "ABC"}
        self.ntype = {}
        for c, s in self.rep.items():
            seen = set()
            for a in np.where(self.sid == s)[0]:
                for j in self.tree.query_ball_point(self.xyz[a], cutoff):
                    if self.sid[j] != s and self.prot[j]:
                        seen.add(self.sid[j])
            for t in seen:
                self.ntype[(c, t)] = self._classify(c, s, t)
        for c, need in (("A", {"2f", "5f"}), ("B", {"2f", "q6"}), ("C", {"2f", "q6"})):
            have = {v for (cc, _), v in self.ntype.items() if cc == c}
            if not need <= have:
                sys.exit(f"error: representative of chain {c} lacks neighbours "
                         f"{sorted(need - have)}; interface classification failed")

    def _ca(self, s):
        m = (self.sid == s) & (self.aname == "CA")
        return dict(zip(self.res[m], self.xyz[m]))

    def _angle(self, i, j):
        """Rotation angle (deg) of the CA superposition of subunit i onto j."""
        a, b = self._ca(i), self._ca(j)
        common = sorted(set(a) & set(b))
        p = np.array([a[r] for r in common])
        q = np.array([b[r] for r in common])
        u, _, vt = np.linalg.svd((p - p.mean(0)).T @ (q - q.mean(0)))
        d = np.sign(np.linalg.det(u @ vt))
        rot = u @ np.diag([1, 1, d]) @ vt
        return np.degrees(np.arccos(np.clip((np.trace(rot) - 1) / 2, -1, 1)))

    def _classify(self, c, s, t):
        ang, other = self._angle(s, t), self.chain[t]
        if ang > 165:
            return "2f"                       # (quasi-)2-fold: A-B, C-C'
        if c == other == "A" and 65 < ang < 80:
            return "5f"                       # pentamer: A-A, ~72 deg
        if {c, other} == {"B", "C"} and 55 < ang < 65:
            return "q6"                       # quasi-6-fold: B-C, ~60 deg
        return "other"                        # e.g. quasi-3-fold, ~115-125 deg

    def chain_residues(self, c):
        m = (self.sid == self.rep[c]) & self.prot
        return set(self.res[m])

    def resname(self, r):
        return self.rname[(self.res == r) & self.prot][0]

    def _sasa(self, atoms, only_subunit=None):
        out = np.zeros(len(atoms))
        for k, a in enumerate(atoms):
            reach = self.rad[a] + PROBE
            pts = self.xyz[a] + self.sphere * reach
            nb = [j for j in self.tree.query_ball_point(self.xyz[a], reach + self.maxrad + PROBE)
                  if j != a and (only_subunit is None or self.sid[j] == only_subunit)]
            if not nb:
                out[k] = 4 * np.pi * reach ** 2
                continue
            d = np.linalg.norm(pts[:, None, :] - self.xyz[nb][None, :, :], axis=2)
            free = (d >= (self.rad[nb] + PROBE)[None, :]).all(axis=1)
            out[k] = free.mean() * 4 * np.pi * reach ** 2
        return out

    def measure(self, c, r):
        """Per-residue metrics on the representative copy of chain c, or None."""
        s = self.rep[c]
        m = np.where((self.sid == s) & (self.res == r) & self.prot)[0]
        if len(m) == 0:
            return None
        sc = m[self.sidechain[m]]
        contacts = collections.Counter()
        for a in sc:
            for j in self.tree.query_ball_point(self.xyz[a], self.cutoff):
                if self.sid[j] != s and self.prot[j]:
                    contacts[self.ntype.get((c, self.sid[j]), "other")] += 1
        cap = self._sasa(sc)
        iso = self._sasa(sc, only_subunit=s)
        return {"atoms": len(sc), "contacts": contacts, "buried": float((iso - cap).sum())}


# ----------------------------------------------------------------------------
# 2. interface pool from the VIPERdb contact table
# ----------------------------------------------------------------------------
def interface_residues(path, columns):
    with open(path) as fh:
        rows = [r for r in csv.reader(fh) if r]
    header = rows[0][2:]
    out = set()
    for r in rows[1:]:
        m = re.match(r"([A-Z]{3})(\d+)-", r[0])
        if m and any(cell and col in columns for col, cell in zip(header, r[2:])):
            out.add(int(m.group(2)))
    return out


# ----------------------------------------------------------------------------
# 3. totals, enumeration, selection
# ----------------------------------------------------------------------------
def totals(metrics, residues):
    t = collections.Counter()
    for r in residues:
        for c in "ABC":
            v = metrics[(r, c)]
            if v is None:
                continue
            t["atoms"] += v["atoms"]
            t["buried"] += v["buried"]
            for k, x in v["contacts"].items():
                t[k] += x
    t["union"] = sum(t[k] for k in IFACE_TYPES)
    return t


def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--vdb", required=True, help="WT capsid .vdb")
    ap.add_argument("--contacts", required=True, help="VIPERdb contact table (csv)")
    ap.add_argument("--out", required=True, help="output csv")
    ap.add_argument("--hotspots", type=int, nargs="+", default=[99, 120, 176, 179, 188, 189],
                    help="reference residues (MUT1)")
    ap.add_argument("--paper-control", type=int, nargs="+", default=[40, 77, 90, 133, 142, 184],
                    help="original MUT2 residues, reported for comparison only")
    ap.add_argument("--atoms", type=int, nargs="+", default=[28, 25],
                    help="side-chain atoms per copy budgets, processed in this order")
    ap.add_argument("--nsets", type=int, default=10, help="sets per budget")
    ap.add_argument("--tol", type=float, default=0.10, help="relative tolerance on matched measures")
    ap.add_argument("--cutoff", type=float, default=4.0, help="contact distance (A)")
    ap.add_argument("--seed", type=int, default=2026)
    ap.add_argument("--sample", type=int, default=400,
                    help="candidates examined per greedy step")
    args = ap.parse_args()
    hot = list(args.hotspots)

    cap = Capsid(args.vdb, args.cutoff)

    # candidate pool
    iface = interface_residues(args.contacts, COLS_2FOLD | COLS_EXTRA)
    in_all = set.intersection(*(cap.chain_residues(c) for c in "ABC"))
    pool = sorted(r for r in iface
                  if r not in hot and r in in_all and cap.resname(r) != "GLY")
    log(f"interface residues {len(iface)}; hotspots inside: "
        f"{sorted(set(hot) & iface)}; pool {len(pool)} "
        f"(excluded: hotspots, GLY, residues missing from a chain)")

    # per-residue measurements
    wanted = sorted(set(pool) | set(hot) | set(args.paper_control))
    metrics = {}
    for r in wanted:
        for c in "ABC":
            metrics[(r, c)] = cap.measure(c, r)
    ref = totals(metrics, hot)
    log("reference:", {k: round(v, 1) for k, v in ref.items() if k != "other"})
    per = {r: totals(metrics, [r]) for r in pool}
    atoms_copy = {r: per[r]["atoms"] // 3 for r in pool}

    def label(rs):
        return " ".join(f"{cap.resname(r)}{r}" for r in rs)

    def row(name, rs):
        t = totals(metrics, rs)
        dev = lambda a, b: round(100 * (a - b) / b, 1)
        return [name, label(rs), t["atoms"] // 3, t["2f"], t["5f"], t["q6"], t["union"],
                round(t["buried"]), dev(t["union"], ref["union"]), dev(t["2f"], ref["2f"]),
                dev(t["buried"], ref["buried"])]

    header = ["set", "residues", "atoms_per_copy", "contacts_2fold", "contacts_5fold",
              "contacts_q6", "contacts_union", "buried_A2", "d_union_%", "d_2fold_%", "d_buried_%"]
    out = [header, row("MUT1", hot), row("MUT2 (paper)", list(args.paper_control))]

    # enumeration + selection
    rng = random.Random(args.seed)
    for budget in args.atoms:
        cands = []
        for c in itertools.combinations(pool, 6):
            if sum(atoms_copy[r] for r in c) != budget:
                continue
            u = sum(per[r]["union"] for r in c)
            f = sum(per[r]["2f"] for r in c)
            b = sum(per[r]["buried"] for r in c)
            if (abs(u - ref["union"]) <= args.tol * ref["union"]
                    and abs(f - ref["2f"]) <= args.tol * ref["2f"]
                    and abs(b - ref["buried"]) <= args.tol * ref["buried"]):
                cands.append(c)
        log(f"budget {budget}: {len(cands)} sets within +/-{args.tol:.0%} of the reference")
        if len(cands) < args.nsets:
            sys.exit(f"error: only {len(cands)} candidates for budget {budget}")
        chosen = [rng.choice(cands)]
        used = collections.Counter(chosen[0])
        while len(chosen) < args.nsets:
            sample = rng.sample(cands, min(len(cands), args.sample))
            best = min(sample, key=lambda c: (max(len(set(c) & set(x)) for x in chosen),
                                              sum(used[r] for r in c)))
            chosen.append(best)
            used.update(best)
        overlap = max(len(set(a) & set(b)) for a, b in itertools.combinations(chosen, 2))
        log(f"  selected {len(chosen)} sets, {len(used)} distinct residues, "
            f"max pairwise overlap {overlap}")
        for i, c in enumerate(chosen, 1):
            out.append(row(f"R{budget}_{i:02d}", c))

    with open(args.out, "w", newline="") as fh:
        csv.writer(fh).writerows(out)
    log("wrote", args.out)


if __name__ == "__main__":
    main()
