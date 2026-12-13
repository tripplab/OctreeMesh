#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
residue_response.py - per-residue displacement and von Mises stress, recomputed
from the raw FEM output (octreemesh.post.res), for Reviewer 1, items 3b and 4.

WHY THIS SCRIPT EXISTS
----------------------
The manuscript's Table 1 / Fig. 5 ("relative change in von Mises stress", RJ2)
were computed from the PDB files written by the pipeline's step 4 (mesh2pdb).
Those files do NOT hold physical values: for each run, mesh2pdb averages the
nodal values, rescales them to [1,100] with that run's own minimum and maximum,
and takes the natural logarithm; the displacement goes to the "occupancy" column
and the von Mises stress to the "tempFactor" column.  Reproducing Table 1 from
those PDBs shows that the published numbers match the OCCUPANCY (displacement)
column, not the stress column.  This script goes back to the solver output and
computes everything again in physical units (nm, MPa), using the SAME atoms in
the wild type and in each mutant, and also reproduces the legacy mesh2pdb values
so that the old and the new numbers can be compared one to one.

WHAT IT DOES (five subcommands; the quantities are described in the -h of each)
----------------------------------------------------------------------------
  extract    ONE run directory -> ONE small .npz with per-atom values.
             This is the only heavy step (reads ~5 GB of text out of the 26 GB
             post.res; the Strain and Stress blocks are never parsed).
  compare    many .npz -> relative changes (WT vs MUT1..MUT4) per residue,
             Table-1-style statistics, Mann-Whitney tests, global maxima,
             reproduction of the manuscript's Table 1.  Runs in seconds.
  pair       two .npz of the SAME structure at two sites related by an
             icosahedral symmetry operation (e.g. 3F0 and 3F1): maps atoms
             through the symmetry and reports the differences (an error bar
             for the solver, since both are the same discrete problem).
  tolerance  .npz of the same run solved with different CG tolerances:
             differences with respect to the tightest one.
  find-run   print the directory of the newest COMPLETE run (steps 1-5, PDB
             written) of a structure at a site (used by run_residue_response.sh).
  selftest   self-check on a tiny synthetic mesh (no data needed, ~1 s).

CONVENTIONS AND UNITS (read before trusting a number)
-----------------------------------------------------
* Lengths in the mesh and the solver are Angstrom.  Displacements are stored
  in nm (x0.1).
* Stresses are in "solver units".  Young's modulus in the problem file is
  0.0193 for a material that the manuscript defines as 193 MPa, so one stress
  unit = 193/0.0193 = 1e4 MPa.  The factor is derived from the problem file
  (E_model) and --young-mpa (default 193), never hard-coded.
* mesh2pdb assigns values to atoms by TRILINEAR interpolation of the nodal
  (rescaled, logged) values inside the hexahedron containing the atom centre
  (verified in CREATES_PDB/src/interpolator/interpolator.cc).  The physical
  fields here use the same trilinear weights, so the atom-to-mesh mapping is
  identical to the legacy one.
* The nodal von Mises value is the mean of the 8 Gauss-point values at each node
  (Gauss point g goes to local node LOCAL_REAL[g]), exactly as in mesh2pdb.

PER-ATOM FIELDS STORED IN EACH .npz (units)
-------------------------------------------
  disp         interpolated nodal displacement magnitude            (nm)   PRIMARY
  vm           interpolated nodal von Mises stress                  (MPa)  PRIMARY
  disp_vec     |trilinear interpolation of the displacement vector| (nm)   sensitivity
  vm_elem      mean of the 8 Gauss values of the containing element (MPa)  sensitivity
  legacy_disp  ln(1 + 99 (d-dmin)/(dmax-dmin)), as written by mesh2pdb (dimensionless)
  legacy_vm    same for von Mises (dimensionless)
  pdb_disp, pdb_vm   occupancy / tempFactor read from mesh2pdb's PDB (NaN if absent)

RESIDUE VALUES (modes)
----------------------
  all        mean over every atom present in that structure.  This is what the
             original analysis did (the wild type keeps the side chains, the
             mutants do not), i.e. what the reviewer questioned.
  backbone   mean over N, CA, C, O only: the same atoms in WT and mutants.
  common     mean over the atoms present in BOTH structures (for a Gly mutant
             this is the atoms that the mutant retains).

RELATIVE CHANGE
---------------
  RJ = 100 * (value_mutant - value_WT) / value_WT, evaluated at the residues
  whose atoms differ between WT and the mutant (detected automatically and
  checked against the intended sets in MUTANTS), over all protein copies
  (1,080 instances; 1,020 for MUT2 because GLN40 is absent in chain A).
  Residues with value_WT == 0 are excluded.

Typical use is through run_residue_response.sh (see its header).  The numpy
and scipy modules are required; nothing else.
"""

import argparse
import csv
import glob
import json
import mmap
import os
import re
import sys
import tempfile
import time

import numpy as np

SCRIPT_VERSION = "1.0"

# --------------------------------------------------------------------------
# Constants
# --------------------------------------------------------------------------

# mesh2pdb: Gauss point g of an element contributes to local node LOCAL_REAL[g]
# (interpolator.cc, line ~325).  The nodal von Mises is the mean over contributions.
LOCAL_REAL = (0, 4, 3, 7, 1, 5, 2, 6)

BACKBONE = ("N", "CA", "C", "O")

# Mutated residues per asymmetric unit (numbering of PDB 1CWP).  Used to check
# that the residues detected from the atom lists are the intended ones.
MUTANTS = {
    "MUT1": [99, 120, 176, 179, 188, 189],
    "MUT2": [40, 77, 90, 133, 142, 184],
    "MUT3": [43, 54, 94, 117, 131, 172],
    "MUT4": [42, 54, 106, 131, 133, 185],
}

# Young's modulus assigned to every element in the manuscript (MPa).
DEFAULT_YOUNG_MPA = 193.0
# Length unit of the mesh (Angstrom) in nm.
NM_PER_LENGTH_UNIT = 0.1

# Field name -> (description, unit)
FIELDS = {
    "disp": ("displacement magnitude (physical)", "nm"),
    "vm": ("von Mises stress (physical)", "MPa"),
    "disp_vec": ("|interpolated displacement vector| (sensitivity)", "nm"),
    "vm_elem": ("element-mean von Mises (sensitivity)", "MPa"),
    "legacy_disp": ("mesh2pdb displacement: ln of [1,100]-rescaled", "-"),
    "legacy_vm": ("mesh2pdb von Mises: ln of [1,100]-rescaled", "-"),
}
FIELD_KEYS = list(FIELDS)
MODES = ("all", "backbone", "common")

# Table 1 of the manuscript (median %, IQR %), as transcribed from main.tex.
# Used only for the reproduction check in `compare`.
MANUSCRIPT_TABLE1 = {
    ("2F0", "MUT1"): (0.53, 1.72), ("2F0", "MUT2"): (0.29, 5.82),
    ("2F1", "MUT1"): (0.39, 2.16), ("2F1", "MUT2"): (0.49, 5.04),
    ("3F0", "MUT1"): (0.42, 2.02), ("3F0", "MUT2"): (0.41, 5.23),
    ("3F1", "MUT1"): (0.42, 2.02), ("3F1", "MUT2"): (0.40, 5.21),
    ("5F0", "MUT1"): (0.54, 1.85), ("5F0", "MUT2"): (0.36, 5.54),
}

# mesh2pdb prints 2 decimals by truncation, so mine - pdb is expected in
# [0, 0.01) (+ a small margin) apart from small geometry differences.
PDB_TOLERANCE = 0.0105
# Minimum correlation between the recomputed legacy values and mesh2pdb's PDB
# columns (von Mises is noisier: measured 0.998 on WT 2F0).
PDB_MIN_CORR_DISP = 0.999
PDB_MIN_CORR_VM = 0.995


def log(msg):
    """Progress message with a time stamp, on stderr (stdout is for results)."""
    sys.stderr.write("[%s] %s\n" % (time.strftime("%H:%M:%S"), msg))
    sys.stderr.flush()


def die(msg):
    sys.stderr.write("ERROR: %s\n" % msg)
    sys.exit(1)


# --------------------------------------------------------------------------
# Fast text readers (the files are huge; they are memory-mapped and parsed in
# chunks with numpy)
# --------------------------------------------------------------------------

def open_mm(path):
    """Open `path` read-only as a memory map; returns (file, map)."""
    f = open(path, "rb")
    return f, mmap.mmap(f.fileno(), 0, access=mmap.ACCESS_READ)


def parse_block(mm, start, end, ntok, chunk_bytes=256 << 20):
    """Parse the whitespace-separated numbers in mm[start:end] into an array
    of shape (n, ntok).

    The text is read in chunks that end at a line break.  A record (ntok
    numbers) may span several lines (the von Mises records have 9 numbers over
    8 lines), so the numbers left over at the end of a chunk are carried to the
    next one.  A count that is not a multiple of ntok is an error.
    """
    pieces = []
    carry = np.empty(0, dtype=np.float64)
    pos = start
    while pos < end:
        stop = min(pos + chunk_bytes, end)
        if stop < end:
            nl = mm.find(b"\n", stop, end)
            stop = end if nl < 0 else nl + 1
        arr = np.fromstring(mm[pos:stop], dtype=np.float64, sep=" ")
        pos = stop
        if carry.size:
            arr = np.concatenate([carry, arr])
        n = arr.size // ntok
        pieces.append(arr[: n * ntok].reshape(n, ntok))
        carry = arr[n * ntok:].copy()
    if carry.size:
        raise ValueError("block does not hold a whole number of %d-number records "
                         "(%d numbers left over)" % (ntok, carry.size))
    if not pieces:
        return np.empty((0, ntok))
    return np.concatenate(pieces) if len(pieces) > 1 else pieces[0]


def _line_at(mm, pos):
    """Return (text of the line starting at pos, position of the next line)."""
    nl = mm.find(b"\n", pos)
    if nl < 0:
        nl = len(mm)
    return mm[pos:nl].decode("ascii", "replace"), nl + 1


def _leading_int(line):
    """'22336932 ; Nodes count' -> 22336932"""
    return int(line.split(";")[0].split()[0])


def read_geometry(path):
    """Read octreemesh.geometry.dat -> (X (N,3) float64, conn (E,8) int32 0-based,
    material (E,) int).  The coordinates have full precision here (the .post.msh
    file only has 5 significant digits, so it is not used)."""
    f, mm = open_mm(path)
    try:
        # ---- {Nodes}: dimension, count, comment line, then N rows of 3 numbers
        i = mm.find(b"{Nodes}")
        if i < 0:
            raise ValueError("no {Nodes} section in " + path)
        _, pos = _line_at(mm, i)
        dim_line, pos = _line_at(mm, pos)
        cnt_line, pos = _line_at(mm, pos)
        if _leading_int(dim_line) != 3:
            raise ValueError("only 3D meshes are supported")
        n_nodes = _leading_int(cnt_line)
        while mm[pos:pos + 1] == b";":          # comment lines
            _, pos = _line_at(mm, pos)
        end = mm.find(b"{Mesh}", pos)
        X = parse_block(mm, pos, end, 3)
        if X.shape[0] != n_nodes:
            raise ValueError("expected %d nodes, found %d" % (n_nodes, X.shape[0]))
        # ---- {Mesh}: type, nodes per element, count, comment, then E rows
        _, pos = _line_at(mm, end)
        type_line, pos = _line_at(mm, pos)
        npe_line, pos = _line_at(mm, pos)
        cnt_line, pos = _line_at(mm, pos)
        if _leading_int(type_line) != 5 or _leading_int(npe_line) != 8:
            raise ValueError("only 8-node hexahedra (type 5) are supported")
        n_elem = _leading_int(cnt_line)
        while mm[pos:pos + 1] == b";":
            _, pos = _line_at(mm, pos)
        end = mm.find(b"\n{", pos)
        end = len(mm) if end < 0 else end
        rows = parse_block(mm, pos, end, 9)
        if rows.shape[0] != n_elem:
            raise ValueError("expected %d elements, found %d" % (n_elem, rows.shape[0]))
        mat = rows[:, 0].astype(np.int32)
        conn = (rows[:, 1:].astype(np.int64) - 1).astype(np.int32)
        del rows
    finally:
        mm.close()
        f.close()
    return X, conn, mat


def read_young(problem_path):
    """Young's modulus of the materials (solver units) from the problem file."""
    with open(problem_path, "rb") as f:
        head = f.read(65536).decode("ascii", "replace")
    k = head.find("{Materials}")
    if k < 0:
        raise ValueError("no {Materials} section in " + problem_path)
    lines = [l for l in head[k:].splitlines()[1:] if l.strip()]
    n = _leading_int(lines[0])
    rows = [l for l in lines[1:] if not l.lstrip().startswith(";")][:n]
    vals = [float(r.split(";")[0].split()[1]) for r in rows]
    if not vals:
        raise ValueError("no material rows found")
    return vals


def _rfind_tail(f, pattern, chunk=256 << 20):
    """Offset of the last occurrence of `pattern` in the open binary file `f`,
    or -1.  The file is read from its end in `chunk`-byte blocks with ordinary
    reads: each block is one large sequential request.  (mmap.rfind walks the
    pages backwards one fault at a time, which defeats the kernel's read-ahead
    and was measured at 5-8 MB/s on files that were not cached.)  Each block is
    read with an overlap, so a match across a block boundary is found."""
    end = f.seek(0, os.SEEK_END)
    while end > 0:
        start = max(0, end - chunk)
        f.seek(start)
        i = f.read(end - start + len(pattern) - 1).rfind(pattern)
        if i >= 0:
            return start + i
        end = start
    return -1


def _block(mm, header_pos):
    """(start, end, step) of the 'Values' block of the Result that begins at
    header_pos.  The step is the number after the two quoted names of the header line."""
    nl = mm.find(b"\n", header_pos)
    header = mm[header_pos:nl].decode("ascii", "replace")
    # Result "<name>" "<analysis>" <step> <type> ...   (names may contain spaces)
    m = re.match(r'Result\s+"[^"]*"\s+"[^"]*"\s+(\S+)', header)
    step = m.group(1) if m else "?"
    start = mm.find(b"Values\n", header_pos) + len(b"Values\n")
    return start, mm.find(b"End Values", start), step


def _sequential(mm, start, end):
    """Tell the kernel that [start,end) will be read forwards (read-ahead)."""
    try:
        page = mmap.PAGESIZE
        s = (start // page) * page
        mm.madvise(mmap.MADV_SEQUENTIAL, s, end - s)
    except (AttributeError, OSError, ValueError):
        pass


def read_post_res(path, n_nodes, n_elem):
    """Read the Displacement (per node) and Von Mises (per Gauss point) blocks of
    octreemesh.post.res (GiD post format).  Returns (u (N,3), vm (E,8)).

    The Displacement result is the first block of the file, so it is found with
    a forward search; Von Mises is the last block, found by reading blocks from
    the end of the file (_rfind_tail).  The Strain and
    Stress blocks in between (17 GB) are never read.  Only one time step is
    supported: both blocks must carry the same step number and the first
    Displacement block is followed by the Strain block."""
    f, mm = open_mm(path)
    try:
        i = mm.find(b'Result "Displacement"')
        if i < 0:
            raise ValueError('no Result "Displacement" block')
        v, e, step_d = _block(mm, i)
        _sequential(mm, v, e)
        rows = parse_block(mm, v, e, 4)
        if rows.shape[0] != n_nodes or not np.array_equal(rows[:, 0], np.arange(1, n_nodes + 1)):
            raise ValueError("displacement block: node ids/count do not match the mesh")
        u = np.ascontiguousarray(rows[:, 1:])
        del rows
        nxt = mm.find(b'Result "', e)
        if nxt < 0 or not mm[nxt:nxt + 16].startswith(b'Result "Strain"'):
            log("  WARNING: the Displacement block is not followed by Strain; "
                "is the file a single-step result?")
        i = _rfind_tail(f, b'Result "Von Mises"')
        if i < 0:
            raise ValueError('no Result "Von Mises" block')
        v, e, step_v = _block(mm, i)
        if step_v != step_d:
            raise ValueError("Displacement is step %s but Von Mises step %s: multi-step "
                             "results are not supported" % (step_d, step_v))
        _sequential(mm, v, e)
        rows = parse_block(mm, v, e, 9)
        if rows.shape[0] != n_elem or not np.array_equal(rows[:, 0], np.arange(1, n_elem + 1)):
            raise ValueError("von Mises block: element ids/count do not match the mesh")
        vm = np.ascontiguousarray(rows[:, 1:])
        del rows
    finally:
        mm.close()
        f.close()
    return u, vm


def read_pdb_atoms(path):
    """Parse the ATOM records of a PDB written by the pipeline.
    Returns a dict of arrays; occupancy and tempFactor are the two columns that
    mesh2pdb overwrites with its (rescaled) displacement and von Mises."""
    names, resn, chain, num, xyz, occ, tf = [], [], [], [], [], [], []
    with open(path, "r") as fh:
        for l in fh:
            if not l.startswith("ATOM"):
                continue
            names.append(l[12:16].strip())
            resn.append(l[17:20].strip())
            chain.append(l[21])
            num.append(int(l[22:26]))
            xyz.append((float(l[30:38]), float(l[38:46]), float(l[46:54])))
            try:
                occ.append(float(l[54:60]))
                tf.append(float(l[60:66]))
            except ValueError:
                occ.append(np.nan)
                tf.append(np.nan)
    chain = np.array(chain, dtype="U1")
    num = np.array(num, dtype=np.int32)
    # Protein copy index: a new copy starts when the chain letter changes or the
    # residue number goes backwards (consecutive copies can share a letter).
    prot = np.zeros(len(num), dtype=np.int32)
    p = 0
    for i in range(1, len(num)):
        if chain[i] != chain[i - 1] or num[i] < num[i - 1]:
            p += 1
        prot[i] = p
    return dict(names=np.array(names, dtype="U4"), resnames=np.array(resn, dtype="U3"),
                chain=chain, resnum=num, prot=prot, xyz=np.array(xyz, dtype=np.float64),
                occ=np.array(occ), tf=np.array(tf))


def procrustes_rotation(a, b):
    """Rotation R (3x3, det +1, about the origin) minimising sum |R a_i - b_i|^2.
    Returns (R, rms)."""
    H = a.T @ b
    U, _, Vt = np.linalg.svd(H)
    d = np.sign(np.linalg.det(Vt.T @ U.T))
    R = Vt.T @ np.diag([1.0, 1.0, d]) @ U.T
    rms = float(np.sqrt(np.mean(np.sum((a @ R.T - b) ** 2, axis=1))))
    return R, rms


# --------------------------------------------------------------------------
# Mesh algebra: nodal von Mises, legacy rescaling, locating atoms in elements
# --------------------------------------------------------------------------

def nodal_von_mises(conn, vm_gauss, n_nodes):
    """Mean of the Gauss-point values contributed to each node (mesh2pdb rule)."""
    s = np.zeros(n_nodes)
    c = np.zeros(n_nodes)
    for g in range(8):
        nodes = conn[:, LOCAL_REAL[g]]
        s += np.bincount(nodes, weights=vm_gauss[:, g], minlength=n_nodes)
        c += np.bincount(nodes, minlength=n_nodes)
    return np.where(c > 0, s / np.maximum(c, 1), 0.0)


def legacy_scale(v):
    """mesh2pdb: rescale to [1,100] with the run's own min and max, then ln."""
    lo, hi = float(v.min()), float(v.max())
    return np.log((v - lo) / (hi - lo) * 99.0 + 1.0)


def locate_atoms(X, conn, xyz, k=16, chunk_atoms=40000):
    """Find, for each atom centre, the hexahedron that contains it and the
    trilinear weights of its 8 nodes.

    Candidate elements are the k nearest element centres (KD-tree); the first
    candidate whose bounding box contains the atom is taken (the elements are
    axis-aligned boxes).  An atom outside every candidate (should not happen,
    since a cell is kept whenever it meets an atom sphere) falls back to the
    nearest box with clamped coordinates and is counted.

    Weights are computed from the actual corners (corner = node above/below the
    box centre on each axis), so the node ordering convention is irrelevant.
    Returns (element (n,), nodes (n,8), weights (n,8), n_fallback).
    """
    from scipy.spatial import cKDTree
    n_elem = conn.shape[0]
    centres = np.empty((n_elem, 3))
    step = 2_000_000
    for s in range(0, n_elem, step):
        centres[s:s + step] = X[conn[s:s + step]].mean(axis=1)
    log("  building KD-tree of %d element centres" % n_elem)
    tree = cKDTree(centres, leafsize=64, balanced_tree=False, compact_nodes=False)
    del centres
    n = xyz.shape[0]
    el = np.empty(n, dtype=np.int64)
    W = np.empty((n, 8))
    fallback = 0
    for s in range(0, n, chunk_atoms):
        a = xyz[s:s + chunk_atoms]
        _, cand = tree.query(a, k=k, workers=-1)          # (m,k), nearest first
        P = X[conn[cand]]                                  # (m,k,8,3)
        lo, hi = P.min(axis=2), P.max(axis=2)              # (m,k,3)
        u = (a[:, None, :] - lo) / (hi - lo)
        inside = np.all((u >= -1e-7) & (u <= 1 + 1e-7), axis=2)       # (m,k)
        has = inside.any(axis=1)
        first = np.argmax(inside, axis=1)
        # fallback: nearest box (distance from the atom to the box)
        gap = np.maximum(np.maximum(lo - a[:, None, :], a[:, None, :] - hi), 0.0)
        dist = np.sqrt((gap ** 2).sum(axis=2))
        choice = np.where(has, first, np.argmin(dist, axis=1))
        fallback += int((~has).sum())
        m = np.arange(a.shape[0])
        el[s:s + a.shape[0]] = cand[m, choice]
        Pc = P[m, choice]                                  # (m,8,3)
        loc, hic = lo[m, choice], hi[m, choice]
        uc = np.clip((a - loc) / (hic - loc), 0.0, 1.0)    # (m,3)
        bits = Pc > (0.5 * (loc + hic))[:, None, :]        # (m,8,3) which side
        W[s:s + a.shape[0]] = np.prod(np.where(bits, uc[:, None, :], 1.0 - uc[:, None, :]),
                                      axis=2)
    return el, conn[el].astype(np.int64), W, fallback


# --------------------------------------------------------------------------
# extract
# --------------------------------------------------------------------------

def site_of_manifest(man):
    return "%sF%s" % (man.get("fold_type", "?"), man.get("fold_index", "?"))


def cmd_extract(a):
    """One run -> one .npz (see the module docstring for the fields)."""
    t0 = time.time()
    run = os.path.abspath(a.run_dir)
    src = os.path.abspath(a.atoms_from) if a.atoms_from else run
    out = a.out
    if os.path.exists(out) and not a.force:
        log("exists, skipping (use --force): " + out)
        return 0
    name = a.name
    geom = os.path.join(run, name + ".geometry.dat")
    post = os.path.join(run, name + ".post.res")
    prob = os.path.join(run, name + ".problem.dat")
    pdb_rot = os.path.join(src, "capsid_rotated.pdb")
    for p in (geom, post, prob, pdb_rot):
        if not os.path.exists(p):
            die("missing input file: " + p)

    man = {}
    mp = os.path.join(src, "manifest.json")
    if os.path.exists(mp):
        man = json.load(open(mp))
    site = a.site or (site_of_manifest(man) if man else "NA")
    # structure name = folder that holds runs/ (WT, MUT1, ...)
    structure = a.structure or os.path.basename(os.path.dirname(os.path.dirname(src)))

    log("extract %s %s  (run %s)" % (structure, site, run))
    # ---- atoms (mesh frame) and, if available, the original frame and mesh2pdb values
    A = read_pdb_atoms(pdb_rot)
    n_atoms = A["xyz"].shape[0]
    log("  %d atoms, %d protein copies" % (n_atoms, A["prot"].max() + 1))

    res_pdb = None
    if man.get("pdb_results"):
        cand = os.path.join(src, os.path.basename(man["pdb_results"]))
        if os.path.exists(cand):
            res_pdb = cand
    back_pdb = None
    if man.get("pdb_back"):
        cand = os.path.join(src, os.path.basename(man["pdb_back"]))
        if os.path.exists(cand):
            back_pdb = cand

    # The mesh2pdb PDB and extracted_sim_data.json belong to the production run
    # (in `src`).  When RUN_DIR is a different solution of the same mesh (the
    # tolerance runs) they must not be used as references.
    same_run = os.path.realpath(post) == os.path.realpath(os.path.join(src, name + ".post.res"))
    if not same_run:
        res_pdb = None
        log("  RUN_DIR is not the production run of --atoms-from: PDB and JSON gates skipped")

    pdb_disp = np.full(n_atoms, np.nan)
    pdb_vm = np.full(n_atoms, np.nan)
    if res_pdb:
        R = read_pdb_atoms(res_pdb)
        if R["xyz"].shape != A["xyz"].shape or not np.allclose(R["xyz"], A["xyz"], atol=1e-3):
            die("mesh2pdb PDB and capsid_rotated.pdb do not list the same atoms: " + res_pdb)
        pdb_disp, pdb_vm = R["occ"], R["tf"]

    xyz_orig = np.full((n_atoms, 3), np.nan)
    R_o2r = np.full((3, 3), np.nan)
    rms_o2r = np.nan
    if back_pdb:
        B = read_pdb_atoms(back_pdb)
        if B["xyz"].shape == A["xyz"].shape:
            R_fit, rms_fit = procrustes_rotation(B["xyz"], A["xyz"])
            if rms_fit < 0.1:
                xyz_orig, R_o2r, rms_o2r = B["xyz"], R_fit, rms_fit
            else:
                log("  WARNING: %s is not a rotation of capsid_rotated.pdb (rms %.1f A); "
                    "ignored (step 5 of the pipeline failed?)" % (back_pdb, rms_fit))

    # ---- mesh and results
    log("  reading geometry (%s)" % geom)
    X, conn, mat = read_geometry(geom)
    n_nodes, n_elem = X.shape[0], conn.shape[0]
    log("  %d nodes, %d elements; reading %s" % (n_nodes, n_elem, post))
    u, vm_g = read_post_res(post, n_nodes, n_elem)
    e_vals = read_young(prob)
    e_model = e_vals[0]
    if max(e_vals) != min(e_vals):
        log("  WARNING: materials have different E %s; using the first" % e_vals)
    mpa_per_unit = a.young_mpa / e_model
    log("  E_model=%g -> 1 stress unit = %.6g MPa" % (e_model, mpa_per_unit))

    mag = np.sqrt((u ** 2).sum(axis=1))
    vm_node = nodal_von_mises(conn, vm_g, n_nodes)
    leg_d, leg_v = legacy_scale(mag), legacy_scale(vm_node)

    log("  locating atoms in elements")
    el, nodes, W, n_fb = locate_atoms(X, conn, A["xyz"])

    def interp(nodal):
        return (W * nodal[nodes]).sum(axis=1)

    disp_vec = np.sqrt(((W[:, :, None] * u[nodes]).sum(axis=1) ** 2).sum(axis=1))
    fields = {
        "disp": interp(mag) * NM_PER_LENGTH_UNIT,
        "vm": interp(vm_node) * mpa_per_unit,
        "disp_vec": disp_vec * NM_PER_LENGTH_UNIT,
        "vm_elem": vm_g[el].mean(axis=1) * mpa_per_unit,
        "legacy_disp": interp(leg_d),
        "legacy_vm": interp(leg_v),
    }

    # ---- validation gates
    val = {"atoms_not_in_any_candidate_element": n_fb}
    ok = (n_fb == 0)
    if res_pdb:
        # The legacy values cannot be reproduced to the last digit (mesh2pdb truncates
        # to 2 decimals and has small differences of its own in the geometry), so the
        # gate tests what matters for the mapping: (1) the median signed difference
        # (mine - PDB) lies in [0, PDB_TOLERANCE], the signature of the truncation, and
        # (2) the Pearson correlation is high.  The within-tolerance fraction and
        # the p99 are reported for information only.  Checked on WT 2F0:
        # displacement r=0.99998, von Mises r=0.998.
        for key, mine, theirs, rmin in (
                ("occupancy_vs_legacy_disp", fields["legacy_disp"], pdb_disp, PDB_MIN_CORR_DISP),
                ("tempFactor_vs_legacy_vm", fields["legacy_vm"], pdb_vm, PDB_MIN_CORR_VM)):
            d = mine - theirs
            good = np.isfinite(d)
            med = float(np.median(d[good]))
            corr = float(np.corrcoef(mine[good], theirs[good])[0, 1])
            val[key] = {"median_signed_diff": med, "correlation": corr,
                        "p99_abs_diff": float(np.percentile(np.abs(d[good]), 99)),
                        "max_abs_diff": float(np.abs(d[good]).max()),
                        "fraction_within_%.4f (info)" % PDB_TOLERANCE:
                            float((np.abs(d[good]) <= PDB_TOLERANCE).mean())}
            ok &= (0.0 <= med <= PDB_TOLERANCE) and (corr >= rmin)
    else:
        val["pdb_check"] = "skipped (no mesh2pdb PDB for this run)"
    max_disp = float(mag.max()) * NM_PER_LENGTH_UNIT
    max_vm = float(vm_g.max()) * mpa_per_unit
    jp = os.path.join(src, "extracted_sim_data.json")
    if same_run and os.path.exists(jp):
        try:
            jr = json.load(open(jp))["results"]
            jd = jr["Displacement"]["magnitude"]["max"]
            jv = jr["Von Mises"]["max_location"]["value"]
            rd = abs(float(mag.max()) - jd) / jd
            rv = abs(float(vm_g.max()) - jv) / jv
            val["max_vs_extracted_sim_data_json"] = {"rel_diff_disp": rd, "rel_diff_vm": rv}
            ok &= (rd < 1e-3 and rv < 1e-3)
        except Exception as ex:                                    # noqa: BLE001
            val["max_vs_extracted_sim_data_json"] = "unreadable: %s" % ex
    val["status"] = "PASS" if ok else "WARN"
    log("  validation: %s  %s" % (val["status"], json.dumps(val)))

    meta = {
        "script_version": SCRIPT_VERSION, "structure": structure, "site": site,
        "run_dir": run, "atoms_from": src, "geometry": geom, "post_res": post,
        "tag": man.get("run_tag", ""), "fold_vector": man.get("fold_vector"),
        "n_atoms": int(n_atoms), "n_nodes": int(n_nodes), "n_elements": int(n_elem),
        "e_model": e_model, "young_mpa": a.young_mpa, "mpa_per_stress_unit": mpa_per_unit,
        "nm_per_length_unit": NM_PER_LENGTH_UNIT,
        "max_disp_nm": max_disp, "max_vm_mpa": max_vm,
        "rms_orig_to_rot": rms_o2r, "validation": val,
        "created": time.strftime("%Y-%m-%d %H:%M:%S"),
    }
    arrays = {
        "names": A["names"], "resnames": A["resnames"], "chain": A["chain"],
        "resnum": A["resnum"], "prot": A["prot"], "xyz_rot": A["xyz"],
        "xyz_orig": xyz_orig, "R_orig2rot": R_o2r,
        "pdb_disp": pdb_disp, "pdb_vm": pdb_vm,
        "meta": np.array(json.dumps(meta)),
    }
    for k, v in fields.items():
        arrays["f_" + k] = v
    os.makedirs(os.path.dirname(os.path.abspath(out)), exist_ok=True)
    tmp = out + ".part"
    with open(tmp, "wb") as fh:
        np.savez_compressed(fh, **arrays)
    os.replace(tmp, out)
    log("  wrote %s (%.0f s)" % (out, time.time() - t0))
    return 0


# --------------------------------------------------------------------------
# Loading extracted runs and residue algebra
# --------------------------------------------------------------------------

class Run(object):
    """An extracted run: per-atom arrays (self.f[field]), identifiers, meta."""

    def __init__(self, path):
        z = np.load(path, allow_pickle=False)
        self.path = path
        self.meta = json.loads(str(z["meta"]))
        for k in ("names", "resnames", "chain", "resnum", "prot", "xyz_rot",
                  "xyz_orig", "R_orig2rot", "pdb_disp", "pdb_vm"):
            setattr(self, k, z[k])
        self.f = {k[2:]: z[k] for k in z.files if k.startswith("f_")}
        self.rid = self.prot.astype(np.int64) * 100000 + self.resnum.astype(np.int64)


def residue_means(rid, values, mask):
    """Mean of `values` over the atoms selected by `mask`, per residue id.
    Returns (unique rids, means (NaN where no atom is selected), counts)."""
    uniq, inv = np.unique(rid, return_inverse=True)
    w = mask.astype(np.float64)
    cnt = np.bincount(inv, weights=w, minlength=len(uniq))
    s = np.bincount(inv, weights=np.where(mask, values, 0.0), minlength=len(uniq))
    with np.errstate(invalid="ignore", divide="ignore"):
        mean = np.where(cnt > 0, s / np.maximum(cnt, 1), np.nan)
    return uniq, mean, cnt


def atom_keys(run, all_names):
    """Integer key per atom identifying (residue id, atom name)."""
    code = np.searchsorted(all_names, run.names)
    return run.rid * 128 + code


def mode_mask(run, mode, common_keys=None, all_names=None):
    if mode == "all":
        return np.ones(len(run.names), dtype=bool)
    if mode == "backbone":
        return np.isin(run.names, BACKBONE)
    if mode == "common":
        return np.isin(atom_keys(run, all_names), common_keys)
    raise ValueError(mode)


class MutantContext(object):
    """Everything that depends only on the (WT, mutant) pair of atom lists, not
    on the site or the field: which residues were mutated, and the 'common' mask."""

    def __init__(self, wt, mut, mutant_name):
        names = np.unique(np.concatenate([wt.names, mut.names]))
        if len(names) >= 128:
            die("too many distinct atom names")
        kw, km = atom_keys(wt, names), atom_keys(mut, names)
        self.common = np.intersect1d(kw, km)
        self.names = names
        uw, _, cw = residue_means(wt.rid, wt.f["disp"], np.ones(len(wt.rid), bool))
        um, _, cm = residue_means(mut.rid, mut.f["disp"], np.ones(len(mut.rid), bool))
        common_rid, iw, im = np.intersect1d(uw, um, return_indices=True)
        mutated = cm[im] < cw[iw]
        self.mutated_rids = common_rid[mutated]
        found = sorted(set((self.mutated_rids % 100000).tolist()))
        want = sorted(MUTANTS.get(mutant_name, found))
        self.residue_set_ok = (found == want)
        if not self.residue_set_ok:
            log("  WARNING: %s: residues with removed atoms %s differ from the expected %s"
                % (mutant_name, found, want))
        # the two structures must share the atoms' frame (same site run)
        _, ia, ib = np.intersect1d(kw, km, return_indices=True)
        self.max_xyz_diff = float(np.abs(wt.xyz_rot[ia] - mut.xyz_rot[ib]).max())
        if self.max_xyz_diff > 1e-3:
            die("%s: common atoms have different coordinates in WT and mutant "
                "(max difference %.4f A); are the runs at the same site?" % (mutant_name, self.max_xyz_diff))
        rid_chain = {}
        for r, c in zip(wt.rid, wt.chain):
            rid_chain.setdefault(int(r), c)
        self.chain_of_rid = rid_chain


def relative_change(wt, mut, ctx, field, mode):
    """RJ (%) at the mutated residues.  Returns a dict of arrays, one entry per
    mutated residue instance kept (WT value non-zero and finite)."""
    mw = mode_mask(wt, mode, ctx.common, ctx.names)
    mm_ = mode_mask(mut, mode, ctx.common, ctx.names)
    uw, vw, _ = residue_means(wt.rid, wt.f[field], mw)
    um, vm_, _ = residue_means(mut.rid, mut.f[field], mm_)
    rids, iw, im = np.intersect1d(uw, um, return_indices=True)
    sel = np.isin(rids, ctx.mutated_rids)
    rids, a, b = rids[sel], vw[iw][sel], vm_[im][sel]
    keep = np.isfinite(a) & np.isfinite(b) & (a != 0)
    rids, a, b = rids[keep], a[keep], b[keep]
    return {"rid": rids, "wt": a, "mut": b, "rj": 100.0 * (b - a) / a,
            "prot": rids // 100000, "resnum": rids % 100000,
            "chain": np.array([ctx.chain_of_rid[int(r)] for r in rids])}


def describe(x):
    """Median, quartiles, IQR, Tukey outlier count (1.5 IQR), mean, n."""
    x = np.asarray(x, dtype=float)
    if x.size == 0:
        return dict(n=0, median=np.nan, q1=np.nan, q3=np.nan, iqr=np.nan, n_out=0, mean=np.nan)
    q1, med, q3 = np.percentile(x, [25, 50, 75])
    iqr = q3 - q1
    n_out = int(((x < q1 - 1.5 * iqr) | (x > q3 + 1.5 * iqr)).sum())
    return dict(n=int(x.size), median=float(med), q1=float(q1), q3=float(q3),
                iqr=float(iqr), n_out=n_out, mean=float(x.mean()))


def mann_whitney(x, y):
    """Two-sided Mann-Whitney U (scipy).  Returns (U, p, AUC=U/(n1*n2))."""
    from scipy.stats import mannwhitneyu
    if len(x) < 2 or len(y) < 2:
        return (np.nan, np.nan, np.nan)
    r = mannwhitneyu(x, y, alternative="two-sided")
    return (float(r.statistic), float(r.pvalue), float(r.statistic) / (len(x) * len(y)))


def collapse_positions(rc):
    """Median of RJ over the protein copies at each sequence position
    (chain letter, residue number): one value per position (18, or 17 for MUT2)."""
    groups = {}
    for ch, rn, v in zip(rc["chain"], rc["resnum"], rc["rj"]):
        groups.setdefault((str(ch), int(rn)), []).append(v)
    keys = sorted(groups)
    return keys, np.array([np.median(groups[k]) for k in keys])


# --------------------------------------------------------------------------
# compare
# --------------------------------------------------------------------------

def md_table(header, rows):
    out = ["| " + " | ".join(header) + " |", "|" + "|".join("---" for _ in header) + "|"]
    out += ["| " + " | ".join(str(c) for c in r) + " |" for r in rows]
    return "\n".join(out)


def fmt_mi(d):
    if d["n"] == 0:
        return "-"
    return "%+.2f (%.2f)" % (d["median"], d["iqr"])


def cmd_compare(a):
    """WT vs mutants at several sites -> CSVs and summary.md."""
    os.makedirs(a.out_dir, exist_ok=True)
    structures = a.structures
    ref = a.reference
    runs = {}
    for s in structures:
        for site in a.sites:
            p = os.path.join(a.npz_dir, "%s__%s.npz" % (s, site))
            if os.path.exists(p):
                runs[(s, site)] = Run(p)
            else:
                log("missing (skipped): " + p)
    mutants = [s for s in structures if s in MUTANTS and s != ref]
    sites = [s for s in a.sites if (ref, s) in runs]
    if not sites:
        die("no reference runs found")
    summary = ["# Residue response (recomputed from octreemesh.post.res)\n",
               "Generated %s by residue_response.py %s.  Reference: %s.  RJ = 100 (mut - WT)/WT at the mutated "
               "residues.  Cells: median (IQR), both in %%.\n" % (time.strftime("%Y-%m-%d %H:%M"), SCRIPT_VERSION, ref)]

    # ---- 1. validation gates of the inputs
    rows = []
    for (s, site), r in sorted(runs.items()):
        v = r.meta["validation"]
        rows.append([s, site, v.get("status"), r.meta["tag"][-30:], "%.4g" % r.meta["mpa_per_stress_unit"]])
    summary += ["## 1. Inputs and validation gates\n",
                md_table(["structure", "site", "gates", "run tag", "MPa per stress unit"], rows), ""]

    # ---- 2. global maxima
    rows = []
    for site in sites:
        for s in structures:
            r = runs.get((s, site))
            if r is None:
                continue
            w = runs.get((ref, site))
            dd = 100 * (r.meta["max_disp_nm"] / w.meta["max_disp_nm"] - 1) if w and s != ref else np.nan
            dv = 100 * (r.meta["max_vm_mpa"] / w.meta["max_vm_mpa"] - 1) if w and s != ref else np.nan
            rows.append([site, s, "%.4f" % r.meta["max_disp_nm"], "" if s == ref else "%+.2f" % dd,
                         "%.3f" % r.meta["max_vm_mpa"], "" if s == ref else "%+.2f" % dv])
    summary += ["## 2. Global maxima (Fig. 4 data)\n",
                md_table(["site", "structure", "max displacement (nm)", "% vs WT",
                          "max von Mises (MPa)", "% vs WT"], rows),
                "\nMaximum displacement is over the nodes; maximum von Mises over the Gauss points.\n"]

    # ---- 3. RJ statistics
    stat_rows, mw_rows, res_rows, pos_rows = [], [], [], []
    store = {}
    for site in sites:
        wt = runs[(ref, site)]
        for m in mutants:
            if (m, site) not in runs:
                continue
            ctx = MutantContext(wt, runs[(m, site)], m)
            for field in a.fields:
                for mode in a.modes:
                    rc = relative_change(wt, runs[(m, site)], ctx, field, mode)
                    store[(site, m, field, mode)] = rc
                    d = describe(rc["rj"])
                    stat_rows.append([field, mode, site, m, d["n"], d["median"], d["q1"], d["q3"],
                                      d["iqr"], d["n_out"], d["mean"]])
                    for i in range(len(rc["rj"])):
                        res_rows.append([field, mode, site, m, int(rc["prot"][i]), rc["chain"][i],
                                         int(rc["resnum"][i]), rc["wt"][i], rc["mut"][i], rc["rj"][i]])
                    keys, med = collapse_positions(rc)
                    for k, v in zip(keys, med):
                        pos_rows.append([field, mode, site, m, k[0], k[1], v])
    with open(os.path.join(a.out_dir, "rj_stats.csv"), "w", newline="") as fh:
        w = csv.writer(fh)
        w.writerow(["field", "mode", "site", "mutant", "n", "median_pct", "q1_pct", "q3_pct",
                    "iqr_pct", "n_outliers_tukey", "mean_pct"])
        w.writerows(stat_rows)
    with open(os.path.join(a.out_dir, "rj_per_residue.csv"), "w", newline="") as fh:
        w = csv.writer(fh)
        w.writerow(["field", "mode", "site", "mutant", "protein_copy", "chain", "resnum",
                    "wt_value", "mut_value", "rj_pct"])
        w.writerows(res_rows)
    with open(os.path.join(a.out_dir, "rj_position_medians.csv"), "w", newline="") as fh:
        w = csv.writer(fh)
        w.writerow(["field", "mode", "site", "mutant", "chain", "resnum", "median_rj_over_copies_pct"])
        w.writerows(pos_rows)

    # ---- 3a. reproduction of the manuscript's Table 1
    rows = []
    for site in sites:
        for m in ("MUT1", "MUT2"):
            man = MANUSCRIPT_TABLE1.get((site, m))
            if man is None or (site, m, "legacy_disp", "all") not in store:
                continue
            row = [site, m, "%.2f / %.2f" % man]
            for field in ("legacy_disp", "legacy_vm"):
                if (site, m, field, "all") in store:
                    d = describe(store[(site, m, field, "all")]["rj"])
                    row.append("%+.2f / %.2f (n=%d)" % (d["median"], d["iqr"], d["n"]))
                else:
                    row.append("-")
            rows.append(row)
    if rows:
        summary += ["## 3. Reproduction of the manuscript's Table 1 (legacy fields, mode 'all')\n",
                    md_table(["site", "mutant", "manuscript M / IQR",
                              "legacy_disp (occupancy) M / IQR", "legacy_vm (tempFactor) M / IQR"], rows),
                    "\nIf the first computed column matches the manuscript and the second does not, "
                    "Table 1 was built from the displacement column, not from stress.\n"]

    # ---- 4. tables per (mode, field)
    sec = 4
    for mode in a.modes:
        for field in a.fields:
            if not any((site, m, field, mode) in store for site in sites for m in mutants):
                continue
            desc, unit = FIELDS[field]
            summary.append("## %d. %s - mode '%s'\n" % (sec, desc + " [" + unit + "]", mode))
            sec += 1
            rows = []
            for site in sites:
                row = [site]
                for m in mutants:
                    rc = store.get((site, m, field, mode))
                    row.append(fmt_mi(describe(rc["rj"])) if rc else "-")
                rows.append(row)
            summary += ["Relative change at the mutated residues, median (IQR) %:\n",
                        md_table(["site"] + mutants + [], rows), ""]
            # n and outliers
            rows = []
            for site in sites:
                row = [site]
                for m in mutants:
                    rc = store.get((site, m, field, mode))
                    d = describe(rc["rj"]) if rc else None
                    row.append("-" if not d else "%d / %d" % (d["n"], d["n_out"]))
                rows.append(row)
            summary += ["n / Tukey outliers:\n", md_table(["site"] + mutants, rows), ""]
            # Mann-Whitney: MUT1 vs each control and vs the pooled controls
            if "MUT1" in mutants:
                rows = []
                controls = [m for m in mutants if m != "MUT1"]
                for site in sites:
                    x = store.get((site, "MUT1", field, mode))
                    if x is None:
                        continue
                    row = [site]
                    for c in controls:
                        y = store.get((site, c, field, mode))
                        if y is None:
                            row.append("-")
                            continue
                        U, p, auc = mann_whitney(x["rj"], y["rj"])
                        row.append("p=%.2g (AUC %.2f)" % (p, auc))
                        mw_rows.append([field, mode, site, "MUT1 vs " + c, U, p, auc])
                    pooled = [store[(site, c, field, mode)]["rj"] for c in controls
                              if (site, c, field, mode) in store]
                    if pooled:
                        U, p, auc = mann_whitney(x["rj"], np.concatenate(pooled))
                        row.append("p=%.2g (AUC %.2f)" % (p, auc))
                        mw_rows.append([field, mode, site, "MUT1 vs pooled controls", U, p, auc])
                    rows.append(row)
                summary += ["Mann-Whitney U, MUT1 vs controls on all instances (these are NOT independent "
                            "observations: 60 copies of each position; see the collapsed test below):\n",
                            md_table(["site"] + ["vs " + c for c in controls] + ["vs pooled"], rows), ""]
            # collapsed to sequence positions
            rows = []
            for site in sites:
                row = [site]
                col = {}
                for m in mutants:
                    rc = store.get((site, m, field, mode))
                    if rc is None:
                        row.append("-")
                        continue
                    _, med = collapse_positions(rc)
                    col[m] = med
                    d = describe(med)
                    row.append("%+.2f (%.2f), n=%d" % (d["median"], d["iqr"], d["n"]))
                if "MUT1" in col:
                    pooled = [col[c] for c in col if c != "MUT1"]
                    if pooled:
                        _, p, _ = mann_whitney(col["MUT1"], np.concatenate(pooled))
                        row.append("p=%.2g" % p)
                        mw_rows.append([field, mode, site, "MUT1 vs pooled controls (position medians)",
                                        np.nan, p, np.nan])
                    else:
                        row.append("-")
                else:
                    row.append("-")
                rows.append(row)
            summary += ["Collapsed over protein copies (median of each sequence position; M (IQR), n = positions) "
                        "and Mann-Whitney MUT1 vs pooled controls on the positions:\n",
                        md_table(["site"] + mutants + ["MUT1 vs pooled"], rows), ""]
    with open(os.path.join(a.out_dir, "mannwhitney.csv"), "w", newline="") as fh:
        w = csv.writer(fh)
        w.writerow(["field", "mode", "site", "comparison", "U", "p_value", "auc"])
        w.writerows(mw_rows)
    # maxima CSV
    with open(os.path.join(a.out_dir, "maxima.csv"), "w", newline="") as fh:
        w = csv.writer(fh)
        w.writerow(["structure", "site", "max_disp_nm", "max_vm_mpa", "gates", "run_tag"])
        for (s, site), r in sorted(runs.items()):
            w.writerow([s, site, r.meta["max_disp_nm"], r.meta["max_vm_mpa"],
                        r.meta["validation"].get("status"), r.meta["tag"]])
    path = os.path.join(a.out_dir, "summary.md")
    with open(path, "w", encoding="utf-8") as fh:
        fh.write("\n".join(summary) + "\n")
    log("wrote %s and the CSV files in %s" % (path, a.out_dir))
    return 0


# --------------------------------------------------------------------------
# pair and tolerance: same structure, two runs, atom-by-atom
# --------------------------------------------------------------------------

def capsid_symmetry_ops(run):
    """The 60 rotations of the icosahedral group, recovered from the data: the
    rotation that carries the CA atoms of chain-A copy 0 onto those of copy j.
    Uses the original-frame coordinates.  Returns a list of 3x3 matrices."""
    sel = (run.names == "CA") & (run.chain == "A")
    prots = np.unique(run.prot[sel])
    coords = [run.xyz_orig[sel & (run.prot == p)] for p in prots]
    if len(coords) < 2 or len({c.shape[0] for c in coords}) != 1:
        die("cannot derive symmetry operations: chain-A copies differ in CA count")
    ops, worst = [], 0.0
    for c in coords:
        R, rms = procrustes_rotation(coords[0], c)
        worst = max(worst, rms)
        ops.append(R)
    if worst > 0.5:
        log("  WARNING: chain-A copies are not related by rigid rotations (worst rms %.2f A)" % worst)
    return ops


def original_frame(run):
    """Set run.xyz_orig and run.R_orig2rot from the run's own rotate_Z2F.mtx.

    The pipeline's step 5 computes original = M * rotated (apply-matrix.awk).
    Deriving the coordinates here makes `pair` independent of the *_back.pdb
    files, which were written with all-zero coordinates by some copies of
    run_capsim.sh.  The matrix is printed with 3 decimals, so it is first made
    exactly orthogonal.  If the file is missing, the coordinates stored at
    extraction time are used, provided they are a plausible rotation."""
    path = os.path.join(run.meta.get("atoms_from") or run.meta["run_dir"], "rotate_Z2F.mtx")
    if os.path.exists(path):
        with open(path) as fh:
            rows = [l.split()[:3] for l in fh if l.strip()][:3]
        M = np.array(rows, dtype=float)
        U, sv, Vt = np.linalg.svd(M)
        if M.shape != (3, 3) or np.abs(sv - 1).max() > 0.01 or np.linalg.det(U @ Vt) < 0:
            die("not a rotation matrix: " + path)
        M = U @ Vt
        run.xyz_orig = run.xyz_rot @ M.T
        run.R_orig2rot = M.T
        return
    rms = run.meta.get("rms_orig_to_rot")
    if rms is not None and np.isfinite(rms) and rms < 0.1:
        return
    die("no %s, and the original-frame coordinates stored in %s are not usable" % (path, run.path))


def map_atoms(A, B, no_symmetry=False):
    """Permutation `perm` such that atom i of run A corresponds to atom perm[i] of
    run B, plus a text describing how it was obtained.

    no_symmetry: identity (same site, same frame: e.g. different tolerances).
    Otherwise: the icosahedral operation S that sends the loading site of A to
    that of B (T = R_B S R_A^T must keep +z fixed), preferring operations for which T is a
    signed permutation of the axes: then the two meshes are the same discrete
    problem (identical grid), and differences are solver round-off only."""
    n = len(A.names)
    if no_symmetry:
        if not (np.array_equal(A.names, B.names) and np.array_equal(A.rid, B.rid)):
            die("runs do not list the same atoms")
        return np.arange(n), "identity (same site, same frame)"
    original_frame(A)
    original_frame(B)
    from scipy.spatial import cKDTree
    tree = cKDTree(B.xyz_orig)
    best = None
    notes = []
    for j, S in enumerate(capsid_symmetry_ops(A)):
        T = B.R_orig2rot @ S @ A.R_orig2rot.T
        keeps_z = np.abs(T @ np.array([0.0, 0.0, 1.0]) - np.array([0.0, 0.0, 1.0])).max() < 1e-3
        if not keeps_z:
            continue
        signed_perm = np.abs(np.abs(T) - np.round(np.abs(T))).max() < 1e-3
        d, idx = tree.query(A.xyz_orig @ S.T)
        match = (d < 0.1) & (B.names[idx] == A.names) & (B.resnum[idx] == A.resnum)
        frac = float(match.mean())
        notes.append("op %d: keeps z, grid-equivalent=%s, matched atoms %.4f" % (j, signed_perm, frac))
        if frac < 0.999:
            continue
        score = (signed_perm, frac)
        if best is None or score > best[0]:
            best = (score, idx, signed_perm, j)
    if best is None:
        die("the two sites are not related by an icosahedral rotation that keeps the load axis "
            "(candidates: %s)" % "; ".join(notes))
    kind = ("GRID-EQUIVALENT (same discrete problem: differences are solver round-off)"
            if best[2] else "symmetry-equivalent but NOT grid-equivalent (differences include discretisation)")
    return best[1], "icosahedral operation #%d; %s" % (best[3], kind)


def compare_runs(A, B, perm, fields, mutated_resnums=None):
    """Differences between run A and run B (atom i of A <-> atom perm[i] of B).
    Returns (list of rows, text).  Residue values are backbone means, so that the
    numbers refer to the same atoms in both runs.  Relative differences are
    100 |b - a| / |a| and skip residues with a == 0."""
    rows = []
    bb = np.isin(A.names, BACKBONE)
    for fld in fields:
        a, b = A.f[fld], B.f[fld][perm]
        scale = np.abs(a).max()
        d_atom = np.abs(b - a) / scale * 100.0
        ur, ma, _ = residue_means(A.rid, a, bb)
        _, mb, _ = residue_means(A.rid, b, bb)
        ok = np.isfinite(ma) & np.isfinite(mb) & (ma != 0)
        rel = 100.0 * np.abs(mb[ok] - ma[ok]) / np.abs(ma[ok])
        rows.append([fld, "all atoms, % of max", float(np.median(d_atom)), float(np.percentile(d_atom, 99)),
                     float(d_atom.max())])
        rows.append([fld, "residues (backbone mean), % of value", float(np.median(rel)),
                     float(np.percentile(rel, 99)), float(rel.max())])
        if mutated_resnums:
            sel = np.isin(ur[ok] % 100000, mutated_resnums)
            if sel.any():
                rows.append([fld, "mutated residues (backbone mean), % of value",
                             float(np.median(rel[sel])), float(np.percentile(rel[sel], 99)),
                             float(rel[sel].max())])
    return rows


def print_rows(title, rows, glob_rows=None):
    out = ["", title, ""]
    out.append(md_table(["field", "quantity", "median", "p99", "max"],
                        [[r[0], r[1], "%.3g" % r[2], "%.3g" % r[3], "%.3g" % r[4]] for r in rows]))
    if glob_rows:
        out += ["", md_table(["global quantity", "run A", "run B", "relative difference (%)"], glob_rows)]
    return "\n".join(out)


def global_rows(A, B):
    rows = []
    for key, lab in (("max_disp_nm", "max displacement (nm)"), ("max_vm_mpa", "max von Mises (MPa)")):
        x, y = A.meta[key], B.meta[key]
        rows.append([lab, "%.6g" % x, "%.6g" % y, "%+.3g" % (100 * (y - x) / x)])
    return rows


def cmd_pair(a):
    """Two runs of the same structure at two symmetry-equivalent sites."""
    A, B = Run(a.npz_a), Run(a.npz_b)
    perm, how = map_atoms(A, B, a.no_symmetry)
    log("mapping: " + how)
    mut = MUTANTS.get(A.meta["structure"])
    rows = compare_runs(A, B, perm, a.fields, mut)
    txt = ["# Pair comparison", "", "A: %s %s" % (A.meta["structure"], A.meta["site"]),
           "B: %s %s" % (B.meta["structure"], B.meta["site"]), "Mapping: " + how,
           "Differences are |B - A| with atoms matched through the mapping."]
    txt.append(print_rows("Differences", rows, global_rows(A, B)))
    text = "\n".join(txt) + "\n"
    print(text)
    if a.out:
        with open(a.out, "w", encoding="utf-8") as fh:
            fh.write(text)
        log("wrote " + a.out)
    return 0


def cmd_tolerance(a):
    """Runs of the same structure/site solved with different CG tolerances; the
    npz files are named tol__<structure>__<tag>.npz (tag e.g. e10-3)."""
    text = ["# Solver tolerance: differences with respect to the reference (%s)" % a.reference, "",
            "Residue values are backbone means (same atoms in every run).  'mutated residues' are "
            "the positions of that structure's mutation set.  p99 and max are over residues.", ""]
    for s in a.structures:
        ref = os.path.join(a.npz_dir, "tol__%s__%s.npz" % (s, a.reference))
        if not os.path.exists(ref):
            log("missing reference " + ref)
            continue
        R = Run(ref)
        text.append("## %s (site %s)\n" % (s, R.meta["site"]))
        for tag in a.tags:
            p = os.path.join(a.npz_dir, "tol__%s__%s.npz" % (s, tag))
            if tag == a.reference or not os.path.exists(p):
                continue
            Q = Run(p)
            perm, _ = map_atoms(R, Q, True)
            rows = compare_runs(R, Q, perm, a.fields, MUTANTS.get(s))
            text.append(print_rows("%s vs %s" % (tag, a.reference), rows, global_rows(R, Q)))
            text.append("")
    out = "\n".join(text) + "\n"
    print(out)
    if a.out:
        with open(a.out, "w", encoding="utf-8") as fh:
            fh.write(out)
        log("wrote " + a.out)
    return 0


# --------------------------------------------------------------------------
# find-run
# --------------------------------------------------------------------------

def cmd_find_run(a):
    """Newest complete run (steps up to 5, mesh2pdb PDB present) of a structure
    at a site.  Prints its path; the other candidates go to stderr."""
    found = []
    for mp in glob.glob(os.path.join(a.structure_dir, "runs", "*", "manifest.json")):
        d = os.path.dirname(mp)
        try:
            man = json.load(open(mp))
        except Exception:                                           # noqa: BLE001
            continue
        if site_of_manifest(man) != a.site or str(man.get("resolution")) != a.res:
            continue
        if not str(man.get("steps_spec", "")).split("-")[-1] == "5":
            continue
        need = [os.path.join(d, "octreemesh.post.res"), os.path.join(d, "capsid_rotated.pdb"),
                os.path.join(d, os.path.basename(man.get("pdb_results", "none")))]
        if not all(os.path.exists(p) for p in need):
            continue
        m = re.search(r"_B(\d{8}T\d{6}Z)_", man.get("run_tag", ""))
        found.append((m.group(1) if m else "", d))
    if not found:
        sys.stderr.write("no complete run for %s %s in %s\n" % (a.structure_dir, a.site, a.structure_dir))
        return 1
    found.sort()
    for _, d in found[:-1]:
        sys.stderr.write("(older complete run ignored: %s)\n" % d)
    print(found[-1][1])
    return 0


# --------------------------------------------------------------------------
# selftest
# --------------------------------------------------------------------------

def cmd_selftest(a):
    """Synthetic checks: text parser with carries, extraction on a 3x3x3 mesh
    against analytic values, nodal von Mises against a brute-force loop, and the
    statistics helpers."""
    fails = []

    def check(name, cond):
        print("%-60s %s" % (name, "ok" if cond else "FAIL"))
        if not cond:
            fails.append(name)

    tmp = tempfile.mkdtemp(prefix="resresp_selftest_")
    # 1. parse_block: records of 9 numbers over 8 lines, tiny chunks
    nrec = 50
    lines = []
    for e in range(nrec):
        lines.append("%d %.5e" % (e + 1, e + 0.5))
        lines += ["%.5e" % (e + 0.5 + 0.1 * g) for g in range(1, 8)]
    blob = ("\n".join(lines) + "\n").encode()
    path = os.path.join(tmp, "blk.txt")
    open(path, "wb").write(blob)
    f, mm = open_mm(path)
    arr = parse_block(mm, 0, len(blob), 9, chunk_bytes=37)
    mm.close()
    f.close()
    check("parse_block carries records across chunks",
          arr.shape == (nrec, 9) and np.allclose(arr[:, 0], np.arange(1, nrec + 1))
          and np.allclose(arr[:, 8], np.arange(nrec) + 0.5 + 0.7))

    path = os.path.join(tmp, "tail.bin")
    open(path, "wb").write(b"aaNEEDLEbbbbbNEEDLEcccccccccccc")
    with open(path, "rb") as fh:
        ok_tail = all(_rfind_tail(fh, b"NEEDLE", chunk=c) == 13 for c in range(1, 40))
        ok_tail &= _rfind_tail(fh, b"absent", chunk=4) == -1
    check("backward block search finds the last match at any block size", ok_tail)

    # 2. synthetic mesh: 3x3x3 unit cubes at an offset, random node numbering
    rng = np.random.RandomState(1)
    n1 = 4
    off = np.array([10.0, 20.0, 30.0])
    ids = rng.permutation(n1 ** 3)                      # node id of lattice point (i,j,k)
    def nid(i, j, k):
        return ids[(i * n1 + j) * n1 + k]
    X = np.zeros((n1 ** 3, 3))
    for i in range(n1):
        for j in range(n1):
            for k in range(n1):
                X[nid(i, j, k)] = off + (i, j, k)
    corners = [(0, 0, 0), (1, 0, 0), (1, 1, 0), (0, 1, 0), (0, 0, 1), (1, 0, 1), (1, 1, 1), (0, 1, 1)]
    conn = []
    for i in range(3):
        for j in range(3):
            for k in range(3):
                conn.append([nid(i + c[0], j + c[1], k + c[2]) for c in corners])
    conn = np.array(conn)
    n_nodes, n_el = len(X), len(conn)
    d_geo = os.path.join(tmp, "octreemesh.geometry.dat")
    with open(d_geo, "w") as fh:
        fh.write("; Geometry file\n\n{Nodes}\n3 ; Dimension\n%d ; Nodes count\n; X1 X2 ...\n" % n_nodes)
        for x in X:
            fh.write("%.10f %.10f %.10f\n" % tuple(x))
        fh.write("\n{Mesh}\n5 ; Element type\n8 ; Nodes per element\n%d ; Elements count\n; Material Node1 ...\n" % n_el)
        for c in conn:
            fh.write("1 " + " ".join(str(v + 1) for v in c) + "\n")
    # displacement ux = 0.5 (x - 10 + 1) (linear in x, positive), others zero
    ux = 0.5 * (X[:, 0] - 10.0 + 1.0)
    vm = np.array([[e * 10.0 + g for g in range(8)] for e in range(n_el)])
    d_res = os.path.join(tmp, "octreemesh.post.res")
    with open(d_res, "w") as fh:
        fh.write("GiD Post Result File 1.0\n\nGaussPoints \"G\" ElemType Hexahedra\nEnd GaussPoints\n\n")
        fh.write('Result "Displacement" "Solid" 1 Vector OnNodes\nValues\n')
        for n in range(n_nodes):
            fh.write("%d %.5e 0.0 0.0\n" % (n + 1, ux[n]))
        fh.write("End Values\n\nResult \"Strain\" \"Solid\" 1 Matrix OnGaussPoints \"G\"\nValues\n1 1 2 3\n4 5 6\nEnd Values\n\n")
        fh.write('Result "Von Mises" "Solid" 1 Scalar OnGaussPoints "G"\nValues\n')
        for e in range(n_el):
            fh.write("%d %.5e\n" % (e + 1, vm[e, 0]))
            for g in range(1, 8):
                fh.write("%.5e\n" % vm[e, g])
        fh.write("End Values\n")
    with open(os.path.join(tmp, "octreemesh.problem.dat"), "w") as fh:
        fh.write("; Problem file\n\n{Materials}\n2 ; Materials count\n; nu E rho t\n"
                 "0.3 0.0193 0 1 ; A\n0.3 0.0193 0.0001 1 ; Loaded\n\n{Displacement}\n0 ; count\n")
    atoms = [(10.0, 20.0, 30.0), (11.0, 21.0, 31.0), (10.25, 20.5, 30.75), (12.3, 22.9, 31.2), (11.5, 20.5, 31.5)]
    with open(os.path.join(tmp, "capsid_rotated.pdb"), "w") as fh:
        for i, p in enumerate(atoms):
            fh.write("ATOM  %5d  %-3s %3s %s%4d    %8.3f%8.3f%8.3f  1.00 20.00\n"
                     % (i + 1, "CA", "ALA", "A", i + 1, p[0], p[1], p[2]))
    out = os.path.join(tmp, "t.npz")
    ns = argparse.Namespace(run_dir=tmp, atoms_from=None, out=out, name="octreemesh", force=True,
                            young_mpa=193.0, site="2F0", structure="WT")
    cmd_extract(ns)
    R = Run(out)
    xs = np.array([p[0] for p in atoms])
    mag_expected = 0.5 * (xs - 10.0 + 1.0) * NM_PER_LENGTH_UNIT
    check("trilinear displacement is exact for a linear field", np.allclose(R.f["disp"], mag_expected, atol=1e-9))
    check("atoms on nodes/inside cells located (no fallback)", R.meta["validation"]["atoms_not_in_any_candidate_element"] == 0)
    # nodal von Mises brute force (the mesh2pdb rule)
    s = np.zeros(n_nodes)
    c = np.zeros(n_nodes)
    for e in range(n_el):
        for g in range(8):
            s[conn[e, LOCAL_REAL[g]]] += vm[e, g]
            c[conn[e, LOCAL_REAL[g]]] += 1
    brute = s / c
    check("nodal von Mises (vectorised) = brute-force loop", np.allclose(nodal_von_mises(conn, vm, n_nodes), brute))
    # atom 0 sits exactly on node (0,0,0): its value equals that node's value
    check("atom at a node takes the nodal von Mises (x1e4 MPa)",
          abs(R.f["vm"][0] - brute[nid(0, 0, 0)] * 193.0 / 0.0193) < 1e-6 * abs(brute[nid(0, 0, 0)] * 1e4) + 1e-9)
    check("MPa per stress unit = 1e4", abs(R.meta["mpa_per_stress_unit"] - 1.0e4) < 1e-6)
    check("max displacement matches", abs(R.meta["max_disp_nm"] - 0.5 * 4.0 * NM_PER_LENGTH_UNIT) < 1e-9)
    # legacy rescale at a node: ln(1 + 99 (d-dmin)/(dmax-dmin))
    m_all = np.abs(ux)
    leg = np.log((m_all - m_all.min()) / (m_all.max() - m_all.min()) * 99.0 + 1.0)
    check("legacy displacement at a node = rescaled ln", abs(R.f["legacy_disp"][0] - leg[nid(0, 0, 0)]) < 1e-9)

    # 3. statistics helpers
    x = np.arange(1.0, 101.0)
    d = describe(x)
    check("describe: median/IQR", abs(d["median"] - 50.5) < 1e-9 and abs(d["iqr"] - 49.5) < 1e-9)
    d2 = describe(np.r_[np.zeros(20), 100.0])
    check("describe: Tukey outlier counted", d2["n_out"] == 1)
    U, p, auc = mann_whitney(x, x)
    check("Mann-Whitney identical samples: p = 1", abs(p - 1.0) < 1e-9 and abs(auc - 0.5) < 1e-9)
    R3, rms = procrustes_rotation(np.array([[1., 0, 0], [0, 1, 0], [0, 0, 1], [1, 1, 0]]),
                                  np.array([[0., 1, 0], [-1, 0, 0], [0, 0, 1], [-1, 1, 0]]))
    check("procrustes recovers a 90 degree rotation", rms < 1e-9 and abs(R3[0, 1] + 1) < 1e-9)
    print("\n%s" % ("ALL CHECKS PASSED" if not fails else "FAILED: " + "; ".join(fails)))
    return 1 if fails else 0


# --------------------------------------------------------------------------
# command line
# --------------------------------------------------------------------------

def build_parser():
    p = argparse.ArgumentParser(
        prog="residue_response.py",
        description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = p.add_subparsers(dest="cmd", metavar="COMMAND")
    sub.required = True

    e = sub.add_parser("extract", help="one run directory -> one .npz of per-atom values",
                       description=cmd_extract.__doc__)
    e.add_argument("run_dir", help="run directory with octreemesh.geometry.dat, .post.res, .problem.dat")
    e.add_argument("--out", required=True, help="output .npz file")
    e.add_argument("--atoms-from", help="directory with capsid_rotated.pdb, manifest.json, the mesh2pdb PDB, "
                   "the _back PDB and extracted_sim_data.json (default: RUN_DIR). Use it for the tolerance "
                   "folders, whose own files are symbolic links or missing")
    e.add_argument("--name", default="octreemesh", help="solver file prefix (default: %(default)s)")
    e.add_argument("--structure", help="structure name stored in the file (default: from the path)")
    e.add_argument("--site", help="site name, e.g. 2F0 (default: from manifest.json)")
    e.add_argument("--young-mpa", type=float, default=DEFAULT_YOUNG_MPA,
                   help="Young's modulus in MPa that the model value E_model stands for "
                        "(default: %(default)s); sets the stress unit")
    e.add_argument("--force", action="store_true", help="overwrite an existing output")
    e.set_defaults(func=cmd_extract)

    c = sub.add_parser("compare", help="WT vs mutants: RJ statistics, tests, maxima",
                       description=cmd_compare.__doc__)
    c.add_argument("--npz-dir", required=True, help="folder with <structure>__<site>.npz")
    c.add_argument("--out-dir", required=True, help="folder for summary.md and the CSV files")
    c.add_argument("--structures", nargs="+", default=["WT", "MUT1", "MUT2", "MUT3", "MUT4", "SS"])
    c.add_argument("--sites", nargs="+", default=["2F0", "2F1", "3F0", "3F1", "5F0"])
    c.add_argument("--reference", default="WT")
    c.add_argument("--fields", nargs="+", default=["legacy_disp", "legacy_vm", "disp", "vm"], choices=FIELD_KEYS)
    c.add_argument("--modes", nargs="+", default=["all", "backbone"], choices=MODES)
    c.set_defaults(func=cmd_compare)

    pr = sub.add_parser("pair", help="two sites of the same structure related by symmetry (e.g. 3F0 vs 3F1)",
                        description=cmd_pair.__doc__)
    pr.add_argument("npz_a")
    pr.add_argument("npz_b")
    pr.add_argument("--no-symmetry", action="store_true",
                    help="do not search for a symmetry operation: atoms are matched one to one (same site)")
    pr.add_argument("--fields", nargs="+", default=["disp", "vm"], choices=FIELD_KEYS)
    pr.add_argument("--out", help="also write the report to this file")
    pr.set_defaults(func=cmd_pair)

    t = sub.add_parser("tolerance", help="same run at several solver tolerances",
                       description=cmd_tolerance.__doc__)
    t.add_argument("--npz-dir", required=True, help="folder with tol__<structure>__<tag>.npz")
    t.add_argument("--structures", nargs="+", default=["WT", "MUT1", "MUT2", "MUT3", "MUT4"])
    t.add_argument("--tags", nargs="+", default=["e10-3", "e10-5", "e10-7", "e10-9"])
    t.add_argument("--reference", default="e10-9", help="tightest tolerance (default: %(default)s)")
    t.add_argument("--fields", nargs="+", default=["disp", "vm"], choices=FIELD_KEYS)
    t.add_argument("--out", help="also write the report to this file")
    t.set_defaults(func=cmd_tolerance)

    f = sub.add_parser("find-run", help="print the newest complete run of a structure at a site",
                       description=cmd_find_run.__doc__)
    f.add_argument("structure_dir", help="e.g. /path/WT (the folder that holds runs/)")
    f.add_argument("site", help="e.g. 2F0, 3F1, 5F0")
    f.add_argument("--res", default="1.00", help="requested mesh resolution (default: %(default)s)")
    f.set_defaults(func=cmd_find_run)

    s = sub.add_parser("selftest", help="synthetic self-check (no data needed)", description=cmd_selftest.__doc__)
    s.set_defaults(func=cmd_selftest)
    return p


def main(argv=None):
    args = build_parser().parse_args(argv)
    return args.func(args)


if __name__ == "__main__":
    sys.exit(main())
