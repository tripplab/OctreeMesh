#!/usr/bin/env python3
"""Where the largest nodal displacement and the largest Gauss-point von Mises
stress are in each wild-type run.  Writes results/max_locations.json.

    python3 max_locations.py

For each quantity the maximum is listed together with its copies under the
rotational symmetry of the capsid about the load axis (two-, three- or
five-fold), and how large the value is at each copy.  Coordinates are those of
the mesh, which are the atom coordinates of the load frame (load axis +z)."""
import json
import os

import numpy as np

import residue_response as rr
import glob

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
RUNS = {"2F0": "F2id0", "2F1": "F2id1", "3F0": "F3id0", "3F1": "F3id1", "5F0": "F5id0"}


def newest(tag):
    runs = []
    for d in sorted(glob.glob(os.path.join(ROOT, "WT", "runs", "*_%s_R1.00_B*/" % tag))):
        out = d + "octreemesh_solver.out"
        if os.path.exists(d + "octreemesh.post.res") and os.path.exists(out):
            if "Maximum Von Mises" in open(out, errors="replace").read():
                runs.append(d)
    return runs[-1]


# rotational symmetry of the capsid about each load axis (2F1 is a quasi two-fold only)
ORDER = {"2F0": 2, "2F1": 1, "3F0": 3, "3F1": 3, "5F0": 5}
NEAR = 3.0          # A: the voxel mesh can move a peak by a few elements


def copies(values, centres, order, scale):
    """The largest value and, at each position related to it by the rotational
    symmetry about +z (through the origin), the largest value found within NEAR."""
    i = int(values.argmax())
    p = centres(i)
    found = []
    for k in range(order):
        a = 2 * np.pi * k / order
        q = np.array([np.cos(a) * p[0] - np.sin(a) * p[1], np.sin(a) * p[0] + np.cos(a) * p[1], p[2]])
        idx, pts = centres.near(q)
        j = int(np.argmax(values[idx]))
        found.append({"xyz": [round(float(x), 2) for x in pts[j]], "value": float(values[idx[j]]) * scale,
                      "fraction_of_max": float(values[idx[j]] / values[i]),
                      "distance_from_symmetry_position": float(np.linalg.norm(pts[j] - q))})
    return found


class Points:
    """Positions of nodes (conn None) or element centres, computed on demand."""

    def __init__(self, X, conn=None):
        self.X, self.conn = X, conn
        if conn is not None:
            self.first = X[conn[:, 0]]

    def __call__(self, i):
        return self.X[i] if self.conn is None else self.X[self.conn[i]].mean(0)

    def near(self, q):
        if self.conn is None:
            idx = np.flatnonzero((np.abs(self.X - q) <= NEAR).all(1))
            pts = self.X[idx]
        else:
            idx = np.flatnonzero((np.abs(self.first - q) <= NEAR + 1.0).all(1))
            pts = self.X[self.conn[idx]].mean(1)
        keep = np.linalg.norm(pts - q, axis=1) <= NEAR
        return idx[keep], pts[keep]


def main():
    out = {}
    for site, tag in RUNS.items():
        d = newest(tag)
        X, conn, _ = rr.read_geometry(d + "octreemesh.geometry.dat")
        u, vm = rr.read_post_res(d + "octreemesh.post.res", len(X), len(conn))
        mag = np.sqrt((u ** 2).sum(1))
        per_element = vm.max(axis=1)
        out[site] = {"run": os.path.relpath(d, ROOT),
                     "disp_nm": copies(mag, Points(X), ORDER[site], 0.1),
                     "vm_mpa": copies(per_element, Points(X, conn), ORDER[site], 1e4)}
        for q in ("disp_nm", "vm_mpa"):
            print(site, q, [(round(s["value"], 4), round(s["fraction_of_max"], 4),
                             round(s["distance_from_symmetry_position"], 1)) for s in out[site][q]], flush=True)
        with open(os.path.join(HERE, "results", "max_locations.json"), "w") as f:
            json.dump(out, f, indent=1)
        del X, conn, u, vm, mag, per_element


if __name__ == "__main__":
    main()
