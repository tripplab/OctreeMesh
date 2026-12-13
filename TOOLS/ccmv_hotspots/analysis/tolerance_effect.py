#!/usr/bin/env python3
"""How much the reported residue changes move when a run solved at the production
tolerance is replaced by the same run solved at 1e-9.

    python3 tolerance_effect.py

Needs steps 2 and 5 of run_residue_response.sh (results/residue_response/npz and
npz_tol).  A mutant run is replaced at the site of its tolerance runs; the
wild-type run is replaced at its own site and compared with every mutant there.
Writes results/residue_response/tolerance/effect_on_changes.csv."""
import csv
import os

import numpy as np

import residue_response as rr

HERE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.join(HERE, "results", "residue_response")
MUTS = ["MUT1", "MUT2", "MUT3", "MUT4"]


def production(s, site):
    return rr.Run(os.path.join(OUT, "npz", "%s__%s.npz" % (s, site)))


def tight(s):
    return rr.Run(os.path.join(OUT, "npz_tol", "tol__%s__e10-9.npz" % s))


def stats(wt, mut, name, field):
    ctx = rr.MutantContext(wt, mut, name)
    d = rr.describe(rr.relative_change(wt, mut, ctx, field, "backbone")["rj"])
    return d["median"], d["iqr"]


def main():
    cases = []                                    # (replaced, mutant, site, pair, pair)
    for m in MUTS:
        t = tight(m)
        site = t.meta["site"]
        wt, mut = production("WT", site), production(m, site)
        cases.append((m, m, site, (wt, mut), (wt, t)))
    t = tight("WT")
    site = t.meta["site"]
    wt = production("WT", site)
    for m in MUTS:
        mut = production(m, site)
        cases.append(("WT", m, site, (wt, mut), (t, mut)))

    rows = []
    for replaced, m, site, old, new in cases:
        for field in ("disp", "vm"):
            a, b = stats(*old, m, field), stats(*new, m, field)
            rows.append([replaced, m, site, field, a[0], b[0], b[0] - a[0], a[1], b[1], b[1] - a[1]])
    path = os.path.join(OUT, "tolerance", "effect_on_changes.csv")
    with open(path, "w", newline="") as fh:
        w = csv.writer(fh)
        w.writerow(["replaced_run", "mutant", "site", "field", "median_pct", "median_1e-9_pct",
                    "median_shift", "iqr_pct", "iqr_1e-9_pct", "iqr_shift"])
        w.writerows(rows)
    print("largest shift in percentage points: median %.3f, IQR %.3f (%d comparisons)"
          % (max(abs(r[6]) for r in rows), max(abs(r[9]) for r in rows), len(rows)))
    print("wrote " + path)


if __name__ == "__main__":
    main()
