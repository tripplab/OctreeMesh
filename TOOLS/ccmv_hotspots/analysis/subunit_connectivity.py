#!/usr/bin/env python3
"""Inter-subunit connectivity of OctreeMesh capsid meshes.

The mesh file does not record which protein an element belongs to. This script
rebuilds the cubic cells from the atoms, following the OctreeMesh mesher
(OctreeMesh_dev01/MESHER), and keeps track of the protein and residue that
occupy every cell. It then measures how neighbouring proteins are joined.

Two subcommands:
  analyze   one structure (one run directory)
  compare   structures already analyzed, each against a reference (WT)

Mesher rules reproduced here
----------------------------
* Radius is chosen by element, from the first letter of the atom name.
* A new protein starts when the chain letter changes along the file.
* Percentage p = D / (2^r * res), where D is the longest extent of the atom
  CENTRES, res is the mesher's internal resolution (0.585 A for 1CWP at a
  requested 1.00 A) and r is the smallest integer giving p < 1.
* Coordinates are scaled by p / L, where L is the longest extent INCLUDING the
  mesher radii. Cell edge = L / (p * 2^r); the octree cube is centred on the
  box that includes the radii.
* Radii are scaled by 0.99 / L instead of p / L, so they act in space as
  radius * 0.99 / p (about 5.9 % larger). --no_radius_inflation disables this.
* A cell is kept if a sphere touches or overlaps it (distance <= radius).

The grid is ALWAYS the one given by the mesher radii, so that choosing another
radius set changes only the radii.

Connection measures, for every pair of proteins
-----------------------------------------------
  shared_nodes   mesh nodes belonging to cells of both proteins (main measure;
                 a node shared by three proteins counts once for each pair)
  contact_faces  cell faces between a cell of P that is not also Q's and a
                 face-adjacent cell of Q that is not also P's
  overlap_cells  cells occupied by both proteins
  area_A2        contact_faces * edge^2 (staircase area: it overestimates a
                 curved surface, so use it for relative changes only)

Interface names come from the rotation angle that superimposes the C-alpha
atoms of one protein on the other: pairs of the same chain are icosahedral
(2-fold, 3-fold, 5-fold), pairs of different chains are quasi-symmetric.
"""

import argparse
import csv
import json
import sys
from itertools import islice
from pathlib import Path

import numpy as np

# Van der Waals radii in Angstrom.
RADII = {
    "mesher": {"C": 1.78, "H": 1.60, "O": 1.60, "N": 1.80, "P": 1.83, "S": 1.20},
    "bondi": {"C": 1.70, "H": 1.20, "O": 1.52, "N": 1.55, "P": 1.80, "S": 1.80},
    "alvarez": {"C": 1.77, "H": 1.20, "O": 1.50, "N": 1.66, "P": 1.90, "S": 1.89},
}

MIN_AGREEMENT = 0.999   # below this, 'mesher' results carry a warning
PROT_BITS = 8           # up to 256 proteins
RES_BITS = 16           # up to 65536 residue instances


# --------------------------------------------------------------------------
# Input
# --------------------------------------------------------------------------
def read_atoms(path):
    """Read ATOM records.

    Returns a dict with xyz (n,3), element (n), res (residue instance of each
    atom) and residue tables res_prot, res_num, res_name, plus prot_chain and
    the C-alpha coordinates of each protein as {residue number: xyz}.
    """
    xyz, elem, atom_res = [], [], []
    res_prot, res_num, res_name, prot_chain, ca = [], [], [], [], []
    last_chain = last_res = None
    with open(path) as handle:
        for line in handle:
            if not line.startswith("ATOM"):
                continue
            name = line[12:16].strip()
            chain = line[21]
            number = int(line[22:26])
            if chain != last_chain:
                prot_chain.append(chain)
                ca.append({})
                last_chain, last_res = chain, None
            if (number, line[26]) != last_res:
                res_prot.append(len(prot_chain) - 1)
                res_num.append(number)
                res_name.append(line[17:20].strip())
                last_res = (number, line[26])
            point = (float(line[30:38]), float(line[38:46]), float(line[46:54]))
            xyz.append(point)
            elem.append(name[0])
            atom_res.append(len(res_prot) - 1)
            if name == "CA":
                ca[-1][number] = point
    if not xyz:
        sys.exit(f"ERROR: no ATOM records in {path}")
    if len(prot_chain) >= 1 << PROT_BITS or len(res_prot) >= 1 << RES_BITS:
        sys.exit("ERROR: too many proteins or residues for the key encoding")
    unknown = sorted(set(elem) - set(RADII["mesher"]))
    if unknown:
        sys.exit(f"ERROR: no radius for element(s) {unknown}")
    return {
        "xyz": np.array(xyz), "element": np.array(elem),
        "res": np.array(atom_res, dtype=np.int64),
        "res_prot": np.array(res_prot, dtype=np.int64),
        "res_num": np.array(res_num), "res_name": np.array(res_name),
        "prot_chain": np.array(prot_chain), "ca": ca,
    }


def mesher_grid(atoms, resolution):
    """Return the mesher's grid: (origin, edge, cells per axis, percentage)."""
    xyz = atoms["xyz"]
    radius = np.array([RADII["mesher"][e] for e in atoms["element"]])[:, None]
    centre_extent = (xyz.max(0) - xyz.min(0)).max()
    level = 0
    while centre_extent / (2 ** level * resolution) >= 1.0:
        level += 1
    percentage = centre_extent / (2 ** level * resolution)
    low = (xyz - radius).min(0)
    high = (xyz + radius).max(0)
    longest = (high - low).max()
    n_cells = 2 ** level
    edge = longest / (percentage * n_cells)
    origin = (low + high) / 2.0 - edge * n_cells / 2.0
    return origin, edge, n_cells, percentage


def _read_block(handle, count, width, dtype, chunk=500_000):
    """Read `count` lines of `width` numbers each."""
    out = np.empty((count, width), dtype=dtype)
    done = 0
    while done < count:
        lines = list(islice(handle, min(chunk, count - done)))
        if not lines:
            sys.exit("ERROR: geometry file ended early")
        values = np.fromstring("".join(lines), dtype=np.float64, sep=" ")
        out[done:done + len(lines)] = values.reshape(len(lines), width)
        done += len(lines)
    return out


def _count_line(handle, label):
    """Skip forward to the line '<number> ; <label>' and return the number."""
    for line in handle:
        if label in line and not line.lstrip().startswith(";"):
            return int(line.split(";")[0])
    sys.exit(f"ERROR: '{label}' not found in geometry file")


def read_mesh_cells(path, origin, edge, n_cells):
    """Return the sorted cell keys of all hexahedra in octreemesh.geometry.dat."""
    with open(path) as handle:
        n_nodes = _count_line(handle, "Nodes count")
        next(handle)                                    # column comment
        index = np.empty((n_nodes, 3), dtype=np.int16)
        worst = 0.0
        step = 1_000_000
        for start in range(0, n_nodes, step):
            count = min(step, n_nodes - start)
            position = (_read_block(handle, count, 3, np.float64) - origin) / edge
            rounded = np.rint(position)
            worst = max(worst, float(np.abs(position - rounded).max()))
            index[start:start + count] = rounded
        if worst > 0.05:
            sys.exit(f"ERROR: mesh nodes are off the computed grid by up to {worst:.3f} "
                     "cells; check --resolution and that the run used F2 id 0")
        n_elements = _count_line(handle, "Elements count")
        next(handle)                                    # column comment
        keys = np.empty(n_elements, dtype=np.int64)
        for start in range(0, n_elements, step):
            count = min(step, n_elements - start)
            nodes = _read_block(handle, count, 9, np.int64)[:, 1:] - 1
            corner = index[nodes].min(axis=1).astype(np.int64)
            keys[start:start + count] = cell_key(corner, n_cells)
    keys.sort()
    return keys, worst


# --------------------------------------------------------------------------
# Voxelization
# --------------------------------------------------------------------------
def cell_key(ijk, n):
    """Encode integer positions (m,3) in a grid with n points per axis."""
    return (ijk[..., 0] * n + ijk[..., 1]) * n + ijk[..., 2]


def key_to_ijk(key, n):
    """Inverse of cell_key."""
    return np.stack((key // (n * n), (key // n) % n, key % n), axis=-1)


def voxelize(atoms, radius, origin, edge, n_cells, chunk=2000):
    """Return sorted unique keys (cell << RES_BITS | residue instance)."""
    position = (atoms["xyz"] - origin) / edge           # in cell units
    reach = radius / edge
    parts, pending = [], []
    for element_radius in np.unique(reach):
        selected = np.flatnonzero(reach == element_radius)
        span = int(np.ceil(element_radius)) + 1
        axis = np.arange(-span, span + 1)
        offsets = np.stack(np.meshgrid(axis, axis, axis, indexing="ij"), -1).reshape(-1, 3)
        for start in range(0, len(selected), chunk):
            ids = selected[start:start + chunk]
            centre = position[ids][:, None, :]
            cells = np.floor(centre).astype(np.int64) + offsets[None, :, :]
            # distance from the sphere centre to the closest point of each cube
            gap = np.maximum(np.maximum(cells - centre, centre - cells - 1), 0.0)
            hit = (gap ** 2).sum(-1) <= element_radius ** 2
            hit &= ((cells >= 0) & (cells < n_cells)).all(-1)
            row, col = np.nonzero(hit)
            keys = (cell_key(cells[row, col], n_cells) << RES_BITS) | atoms["res"][ids[row]]
            pending.append(np.unique(keys))
            if len(pending) == 20:                      # keep memory bounded
                parts.append(np.unique(np.concatenate(pending)))
                pending = []
    parts.extend(pending)
    return np.unique(np.concatenate(parts))


def contains(sorted_array, values):
    """Boolean mask: which `values` are present in `sorted_array`."""
    where = np.searchsorted(sorted_array, values)
    where[where == len(sorted_array)] = 0
    return sorted_array[where] == values


def expand_ranges(start, stop):
    """For ranges [start_i, stop_i) return (i, position) for every member."""
    length = stop - start
    owner = np.repeat(np.arange(len(start)), length)
    first = np.repeat(np.cumsum(length) - length, length)
    return owner, np.repeat(start, length) + np.arange(length.sum()) - first


# --------------------------------------------------------------------------
# Connections between proteins
# --------------------------------------------------------------------------
def shared_nodes(cell_prot, n_cells, n_prot):
    """Return (node key, pair id) for every node shared by a protein pair.

    pair id = p * n_prot + q with p < q.
    """
    n_points = n_cells + 1
    corners = np.array([(i, j, k) for i in (0, 1) for j in (0, 1) for k in (0, 1)])
    ijk = key_to_ijk(cell_prot >> PROT_BITS, n_cells)
    prot = cell_prot & ((1 << PROT_BITS) - 1)
    node_prot = np.empty(0, dtype=np.int64)
    for corner in corners:
        keys = (cell_key(ijk + corner, n_points) << PROT_BITS) | prot
        node_prot = np.union1d(node_prot, keys)
    node = node_prot >> PROT_BITS
    prot = node_prot & ((1 << PROT_BITS) - 1)
    nodes_out, pairs_out = [], []
    offset = 1
    while offset < len(node):
        first = np.flatnonzero(node[offset:] == node[:-offset])
        if not len(first):
            break
        nodes_out.append(node[first])
        pairs_out.append(prot[first] * n_prot + prot[first + offset])
        offset += 1
    if not nodes_out:
        return np.empty(0, np.int64), np.empty(0, np.int64)
    return np.concatenate(nodes_out), np.concatenate(pairs_out)


def contact_faces(cell_prot, n_cells, n_prot, chunk=2_000_000):
    """Number of contact faces for every pair id."""
    counts = np.zeros(n_prot * n_prot, dtype=np.int64)
    mask = (1 << PROT_BITS) - 1
    for step in (n_cells * n_cells, n_cells, 1):        # +x, +y, +z
        for start in range(0, len(cell_prot), chunk):
            mine = cell_prot[start:start + chunk]
            cell, p = mine >> PROT_BITS, mine & mask
            other = cell + step
            low = np.searchsorted(cell_prot, other << PROT_BITS)
            high = np.searchsorted(cell_prot, (other + 1) << PROT_BITS)
            row, where = expand_ranges(low, high)
            q = cell_prot[where] & mask
            p, cell, other = p[row], cell[row], other[row]
            keep = p != q
            keep &= ~contains(cell_prot, (cell << PROT_BITS) | q)
            keep &= ~contains(cell_prot, (other << PROT_BITS) | p)
            a, b = np.minimum(p[keep], q[keep]), np.maximum(p[keep], q[keep])
            counts += np.bincount(a * n_prot + b, minlength=len(counts))
    return counts


def overlap_cells(cell_prot, n_prot):
    """Number of cells occupied by both proteins, for every pair id."""
    cell = cell_prot >> PROT_BITS
    prot = cell_prot & ((1 << PROT_BITS) - 1)
    counts = np.zeros(n_prot * n_prot, dtype=np.int64)
    offset = 1
    while offset < len(cell):
        first = np.flatnonzero(cell[offset:] == cell[:-offset])
        if not len(first):
            break
        counts += np.bincount(prot[first] * n_prot + prot[first + offset],
                              minlength=len(counts))
        offset += 1
    return counts


def rotation_angle(ca_p, ca_q):
    """Angle (degrees) of the best rotation superimposing protein p on q."""
    common = sorted(set(ca_p) & set(ca_q))
    p = np.array([ca_p[i] for i in common])
    q = np.array([ca_q[i] for i in common])
    p -= p.mean(0)
    q -= q.mean(0)
    u, _, vt = np.linalg.svd(p.T @ q)
    d = np.sign(np.linalg.det(u @ vt))
    rotation = u @ np.diag([1.0, 1.0, d]) @ vt
    return float(np.degrees(np.arccos(np.clip((np.trace(rotation) - 1) / 2, -1, 1))))


def interface_name(chain_p, chain_q, angle, tolerance=8.0):
    """Name a protein-protein interface from chains and rotation angle."""
    same = chain_p == chain_q
    for value, fold in ((180, 2), (120, 3), (72, 5), (60, 6)):
        if abs(angle - value) <= tolerance:
            return f"{fold}-fold" if same else f"quasi-{fold}"
    return f"other({angle:.0f}deg)"


def residues_at_nodes(nodes, pairs, cell_res, res_prot, n_cells, n_prot, chunk=200_000):
    """Residues occupying the cells around each (node, pair) record.

    Only residues of the two proteins of the pair are returned. Output is an
    array of unique (record index, residue instance) rows.
    """
    corners = np.array([(i, j, k) for i in (0, 1) for j in (0, 1) for k in (0, 1)])
    mask = (1 << RES_BITS) - 1
    found = [np.empty((0, 2), np.int64)]
    for start in range(0, len(nodes), chunk):
        ijk = key_to_ijk(nodes[start:start + chunk], n_cells + 1)
        pair = pairs[start:start + chunk]
        hits = []
        for corner in corners:
            cells = ijk - corner                        # the 8 cells at a node
            valid = ((cells >= 0) & (cells < n_cells)).all(1)
            ids = np.flatnonzero(valid)
            key = cell_key(cells[ids], n_cells)
            low = np.searchsorted(cell_res, key << RES_BITS)
            high = np.searchsorted(cell_res, (key + 1) << RES_BITS)
            row, where = expand_ranges(low, high)
            record = ids[row]
            residue = cell_res[where] & mask
            prot = res_prot[residue]
            keep = (prot == pair[record] // n_prot) | (prot == pair[record] % n_prot)
            hits.append(((record[keep] + start) << RES_BITS) | residue[keep])
        unique = np.unique(np.concatenate(hits))
        found.append(np.stack((unique >> RES_BITS, unique & mask), axis=1))
    return np.concatenate(found)


# --------------------------------------------------------------------------
# Output helpers
# --------------------------------------------------------------------------
def write_csv(path, header, rows, notes):
    """CSV with the warnings and labels as leading '#' lines."""
    with open(path, "w", newline="") as handle:
        for note in notes:
            handle.write(f"# {note}\n")
        writer = csv.writer(handle)
        writer.writerow(header)
        writer.writerows(rows)


def markdown_table(header, rows):
    lines = ["| " + " | ".join(header) + " |", "|" + "---|" * len(header)]
    lines += ["| " + " | ".join(str(v) for v in row) + " |" for row in rows]
    return "\n".join(lines)


def log(message):
    print(message, flush=True)


# --------------------------------------------------------------------------
# analyze
# --------------------------------------------------------------------------
def analyze(args):
    run_dir = Path(args.run_dir)
    out = Path(args.outdir)
    atoms_file = run_dir / args.atoms_file
    mesh_file = run_dir / "octreemesh.geometry.dat"
    for path in (atoms_file, mesh_file):
        if not path.is_file():
            sys.exit(f"ERROR: missing {path}")
    if (out / "contacts.npz").exists() and not args.force:
        sys.exit(f"ERROR: {out} already has results (use --force to overwrite)")

    log(f"[{args.name}] reading atoms: {atoms_file}")
    atoms = read_atoms(atoms_file)
    n_prot = len(atoms["prot_chain"])
    origin, edge, n_cells, percentage = mesher_grid(atoms, args.resolution)
    factor = 1.0 if args.no_radius_inflation else 0.99 / percentage
    radius = np.array([RADII[args.vdw_radii][e] for e in atoms["element"]]) * factor
    log(f"[{args.name}] {len(atoms['xyz'])} atoms, {n_prot} proteins; edge {edge:.6f} A, "
        f"{n_cells} cells/axis, percentage {percentage:.6f}, radius factor {factor:.4f}")

    log(f"[{args.name}] building cells ({args.vdw_radii} radii)")
    cell_res = voxelize(atoms, radius, origin, edge, n_cells)
    residue = cell_res & ((1 << RES_BITS) - 1)
    cells = np.unique(cell_res >> RES_BITS)
    cell_prot = np.unique(((cell_res >> RES_BITS) << PROT_BITS) | atoms["res_prot"][residue])

    log(f"[{args.name}] reading mesh for validation: {mesh_file}")
    mesh_cells, off_grid = read_mesh_cells(mesh_file, origin, edge, n_cells)
    common = len(np.intersect1d(cells, mesh_cells, assume_unique=True))
    in_file = common / len(mesh_cells)      # file elements that were rebuilt
    in_model = common / len(cells)          # rebuilt cells that are in the file
    log(f"[{args.name}] agreement: {100 * in_file:.4f}% of file elements rebuilt; "
        f"{100 * in_model:.4f}% of rebuilt cells are in the file")

    notes = [f"structure={args.name} vdw_radii={args.vdw_radii} "
             f"radius_inflation={'off' if args.no_radius_inflation else 'on'}"]
    if args.vdw_radii != "mesher" or args.no_radius_inflation:
        notes.append("SENSITIVITY ANALYSIS: this is not the mesh that was simulated")
    elif min(in_file, in_model) < MIN_AGREEMENT:
        notes.append(f"WARNING: reconstruction agrees with the simulated mesh below "
                     f"{100 * MIN_AGREEMENT}% ({100 * in_file:.3f}% / {100 * in_model:.3f}%)")
        log(f"[{args.name}] {notes[-1]}")

    log(f"[{args.name}] measuring connections")
    nodes, pairs = shared_nodes(cell_prot, n_cells, n_prot)
    n_shared = np.bincount(pairs, minlength=n_prot * n_prot)
    n_faces = contact_faces(cell_prot, n_cells, n_prot)
    n_overlap = overlap_cells(cell_prot, n_prot)

    pair_ids = np.flatnonzero(n_shared + n_faces + n_overlap)
    chain = atoms["prot_chain"]
    pair_type = {}
    pair_rows = []
    for pid in pair_ids:
        p, q = divmod(int(pid), n_prot)
        angle = rotation_angle(atoms["ca"][p], atoms["ca"][q])
        pair_type[int(pid)] = interface_name(chain[p], chain[q], angle)
        pair_rows.append([p + 1, chain[p], q + 1, chain[q], pair_type[int(pid)],
                          f"{angle:.1f}", n_shared[pid], n_faces[pid], n_overlap[pid],
                          f"{n_faces[pid] * edge ** 2:.2f}",
                          int(n_shared[pid] < args.min_nodes)])

    interface_rows = []
    for kind in sorted(set(pair_type.values())) + ["ALL"]:
        ids = np.array([i for i, t in pair_type.items() if kind in (t, "ALL")], dtype=int)
        interface_rows.append([
            kind, len(ids), int((n_shared[ids] < args.min_nodes).sum()),
            int(((n_faces[ids] + n_overlap[ids]) > 0).sum()),
            int(n_shared[ids].sum()), f"{n_shared[ids].mean():.1f}", f"{n_shared[ids].std():.1f}",
            int(n_faces[ids].sum()), int(n_overlap[ids].sum()),
            f"{n_faces[ids].sum() * edge ** 2:.1f}"])

    log(f"[{args.name}] assigning connections to residues")
    hits = residues_at_nodes(nodes, pairs, cell_res, atoms["res_prot"], n_cells, n_prot)
    totals = {}
    for record, res in hits:
        prot = atoms["res_prot"][res]
        key = (str(chain[prot]), int(atoms["res_num"][res]), str(atoms["res_name"][res]),
               pair_type[int(pairs[record])])
        totals[key] = totals.get(key, 0) + 1
    copies = {c: int((chain == c).sum()) for c in set(chain)}
    residue_rows = [[c, num, name, kind, count, f"{count / copies[c]:.2f}"]
                    for (c, num, name, kind), count in sorted(totals.items())]

    out.mkdir(parents=True, exist_ok=True)
    write_csv(out / "pairs.csv",
              ["protein_p", "chain_p", "protein_q", "chain_q", "interface", "angle_deg",
               "shared_nodes", "contact_faces", "overlap_cells", "area_A2", "below_min_nodes"],
              pair_rows, notes)
    write_csv(out / "interfaces.csv",
              ["interface", "pairs", "pairs_below_min_nodes", "pairs_face_connected",
               "shared_nodes_total", "shared_nodes_mean", "shared_nodes_sd",
               "contact_faces_total", "overlap_cells_total", "area_A2_total"],
              interface_rows, notes)
    write_csv(out / "residue_contacts.csv",
              ["chain", "residue_number", "residue_name", "interface",
               "shared_node_records", "per_copy"],
              residue_rows, notes)
    summary = {
        "name": args.name, "run_dir": str(run_dir.resolve()), "vdw_radii": args.vdw_radii,
        "radius_inflation": not args.no_radius_inflation, "radius_factor": factor,
        "edge_A": edge, "origin_A": origin.tolist(), "cells_per_axis": n_cells,
        "percentage": percentage, "node_offset_max_cells": off_grid,
        "atoms": len(atoms["xyz"]), "proteins": n_prot,
        "elements_in_file": len(mesh_cells), "cells_rebuilt": len(cells),
        "fraction_file_elements_rebuilt": in_file,
        "fraction_rebuilt_cells_in_file": in_model, "notes": notes,
    }
    (out / "summary.json").write_text(json.dumps(summary, indent=2) + "\n")
    # Written last: its presence marks a complete analysis.
    np.savez_compressed(
        out / "contacts.npz", nodes=nodes, pairs=pairs, cell_res=cell_res,
        pair_ids=pair_ids, pair_types=np.array([pair_type[int(i)] for i in pair_ids]),
        res_prot=atoms["res_prot"], res_num=atoms["res_num"], res_name=atoms["res_name"],
        prot_chain=chain, xyz_ca=np.array([c[k] for c in atoms["ca"] for k in sorted(c)]))
    log(f"[{args.name}] done: {out}")


# --------------------------------------------------------------------------
# compare
# --------------------------------------------------------------------------
def load(directory):
    directory = Path(directory)
    if not (directory / "contacts.npz").is_file():
        sys.exit(f"ERROR: {directory} has no finished analysis")
    with np.load(directory / "contacts.npz") as data:
        result = {key: data[key] for key in data.files}
    result["summary"] = json.loads((directory / "summary.json").read_text())
    with open(directory / "pairs.csv") as handle:
        rows = csv.DictReader(line for line in handle if not line.startswith("#"))
        result["pair_table"] = {
            tuple(sorted((int(row["protein_p"]) - 1, int(row["protein_q"]) - 1))): row
            for row in rows}
    with open(directory / "residue_contacts.csv") as handle:
        rows = csv.DictReader(line for line in handle if not line.startswith("#"))
        result["residue_table"] = {
            (row["chain"], int(row["residue_number"]), row["interface"]): float(row["per_copy"])
            for row in rows}
    result["type"] = dict(zip(result["pair_ids"].tolist(), result["pair_types"].tolist()))
    return result


def same_frame(a, b):
    """True if nodes and protein numbering can be matched one to one."""
    sa, sb = a["summary"], b["summary"]
    return (sa["cells_per_axis"] == sb["cells_per_axis"]
            and abs(sa["edge_A"] - sb["edge_A"]) < 1e-9
            and np.allclose(sa["origin_A"], sb["origin_A"], atol=1e-6)
            and np.array_equal(a["prot_chain"], b["prot_chain"])
            and a["xyz_ca"].shape == b["xyz_ca"].shape
            and np.allclose(a["xyz_ca"], b["xyz_ca"], atol=1e-3))


def match_proteins(ref, var, atoms_file, max_distance):
    """For each protein of `var`, the index of the same protein in `ref`.

    Proteins are matched by chain and by the position of their C-alpha centroid
    relative to the capsid centre (no rotation is applied), so structures whose
    proteins are listed in a different order, such as SS, can be compared.
    """
    centres = []
    for item in (ref, var):
        atoms = read_atoms(Path(item["summary"]["run_dir"]) / atoms_file)
        centre = np.array([np.mean(list(ca.values()), axis=0) for ca in atoms["ca"]])
        centres.append(centre - centre.mean(0))
    distance = np.linalg.norm(centres[1][:, None] - centres[0][None], axis=2)
    distance[var["prot_chain"][:, None] != ref["prot_chain"][None]] = np.inf
    mapping = distance.argmin(1)
    worst = distance[np.arange(len(mapping)), mapping].max()
    name = var["summary"]["name"]
    if (len(ref["prot_chain"]) != len(mapping) or len(set(mapping.tolist())) != len(mapping)
            or worst > max_distance):
        sys.exit(f"ERROR: cannot match the proteins of {name} to the reference one to one "
                 f"(largest centroid distance {worst:.2f} A)")
    log(f"[{name}] proteins matched to the reference; largest centroid distance {worst:.2f} A")
    return mapping


def residue_names(item, mapping=None):
    """{(reference protein, residue number): residue name}."""
    return {(int(p if mapping is None else mapping[p]), int(n)): str(name)
            for p, n, name in zip(item["res_prot"], item["res_num"], item["res_name"])}


def percent(new, old):
    return f"{100.0 * (new - old) / old:+.2f}" if old else "n/a"


MEASURES = ("shared_nodes", "contact_faces", "overlap_cells", "faces_plus_overlap")


def pair_values(row):
    """The MEASURES of one row of pairs.csv."""
    nodes, faces, overlap = (int(row[k]) for k in MEASURES[:3])
    return np.array([nodes, faces, overlap, faces + overlap])


def pair_class(row, major_nodes):
    """(interface, chain pair, size) of one row of pairs.csv."""
    chains = "-".join(sorted((row["chain_p"], row["chain_q"])))
    size = "large" if int(row["shared_nodes"]) >= major_nodes else "small"
    return row["interface"], chains, size


def class_totals(table, labels, major_nodes):
    """Totals per contact class: {class: [pairs, summed MEASURES]}.

    `labels` gives the class of known pairs (the reference's, so that a pair
    keeps its class when it shrinks); other pairs are classed by their own size.
    """
    totals = {}
    for key, row in table.items():
        kind = labels.get(key) or pair_class(row, major_nodes)
        for name in (kind, ("ALL", "", "")):
            entry = totals.setdefault(name, [0, np.zeros(len(MEASURES), dtype=np.int64)])
            entry[0] += 1
            entry[1] += pair_values(row)
    return totals


def compare(args):
    ref = load(args.reference)
    ref_name = ref["summary"]["name"]
    out = Path(args.outdir)
    if (out / "summary.md").exists() and not args.force:
        sys.exit(f"ERROR: {out} already has results (use --force to overwrite)")
    variants = [load(d) for d in args.variants]
    for var in variants:
        for key in ("vdw_radii", "radius_inflation"):
            if var["summary"][key] != ref["summary"][key]:
                sys.exit(f"ERROR: {var['summary']['name']} and {ref_name} differ in {key}")

    notes = []
    for item in [ref] + variants:
        for note in item["summary"]["notes"][1:]:
            notes.append(f"{item['summary']['name']}: {note}")

    ref_labels = {key: pair_class(row, args.major_nodes)
                  for key, row in ref["pair_table"].items()}
    ref_totals = class_totals(ref["pair_table"], ref_labels, args.major_nodes)
    var_totals = []
    change_rows, node_rows, residue_rows, remarks = [], [], [], []
    residue_change_rows = []
    ref_names = residue_names(ref)
    ref_chain = {p: str(c) for p, c in enumerate(ref["prot_chain"])}
    for var in variants:
        name = var["summary"]["name"]
        mapping = match_proteins(ref, var, args.atoms_file, args.max_match_distance)
        # Pair table of the variant in the reference's protein numbering.
        table = {tuple(sorted((int(mapping[a]), int(mapping[b])))): row
                 for (a, b), row in var["pair_table"].items()}
        totals = class_totals(table, ref_labels, args.major_nodes)
        var_totals.append(totals)
        for kind in sorted(set(ref_totals) | set(totals)):
            old_n, old = ref_totals.get(kind, (0, np.zeros(len(MEASURES), dtype=np.int64)))
            new_n, new = totals.get(kind, (0, np.zeros(len(MEASURES), dtype=np.int64)))
            # Spread of the change between equivalent pairs (matched pairs only).
            spread = []
            if kind[0] != "ALL":
                for key, label in ref_labels.items():
                    before = int(ref["pair_table"][key]["shared_nodes"])
                    if label == kind and before:
                        after = int(table.get(key, {}).get("shared_nodes", 0))
                        spread.append(100.0 * (after - before) / before)
            low, high = (f"{min(spread):+.2f}", f"{max(spread):+.2f}") if spread else ("", "")
            for i, measure in enumerate(MEASURES):
                change_rows.append(
                    [name, *kind, measure, old_n, new_n, old[i], new[i], new[i] - old[i],
                     percent(new[i], old[i])]
                    + ([low, high] if measure == "shared_nodes" else ["", ""]))
        # Residue names, by reference protein and residue number.
        var_names = residue_names(var, mapping)
        mutated = {(ref_chain[p], n) for (p, n), res in ref_names.items()
                   if var_names.get((p, n), res) != res}
        wt_name = {(ref_chain[p], n): res for (p, n), res in ref_names.items()}
        in_var = {(ref_chain[p], n) for p, n in var_names}
        only_var = sorted(in_var - set(wt_name))
        only_ref = sorted(set(wt_name) - in_var)
        for label, residues in ((f"only in {name}", only_var), (f"only in {ref_name}", only_ref)):
            if residues:
                remarks.append(f"{name}: residues {label}: "
                               + ", ".join(f"{c}:{n}" for c, n in residues))
        # Net change of each residue's shared-node records, per interface.
        for key in sorted(set(ref["residue_table"]) | set(var["residue_table"])):
            chain, number, kind = key
            old = ref["residue_table"].get(key, 0.0)
            new = var["residue_table"].get(key, 0.0)
            residue_change_rows.append(
                [name, chain, number, wt_name.get((chain, number), "absent"), kind,
                 int((chain, number) in mutated), int((chain, number) not in wt_name),
                 f"{old:.2f}", f"{new:.2f}", f"{new - old:+.2f}"])
        # Protein pairs that stop sharing any node, or start sharing one.
        remarks.append(f"{name}: {len(set(ref_labels) - set(table))} protein pairs fully "
                       f"disconnected, {len(set(table) - set(ref_labels))} newly connected "
                       "(by shared nodes).")
        if not same_frame(ref, var):
            remarks.append(f"{name}: different atomic coordinates from {ref_name}, so mesh nodes "
                           "cannot be matched one by one: it has no lost or gained node records. "
                           "All other comparisons include it.")
            continue

        log(f"[{name}] lost and gained connections against {ref_name}")
        n_prot = len(ref["prot_chain"])
        n_cells = ref["summary"]["cells_per_axis"]
        copies = {c: int((ref["prot_chain"] == c).sum()) for c in set(ref["prot_chain"])}
        # (node, pair) as a single integer
        base = n_prot * n_prot
        ref_keys = ref["nodes"] * base + ref["pairs"]
        var_keys = var["nodes"] * base + var["pairs"]
        for status, source, mine, theirs in (("lost", ref, ref_keys, var_keys),
                                             ("gained", var, var_keys, ref_keys)):
            only = np.setdiff1d(mine, theirs, assume_unique=True)
            nodes, pairs = only // base, only % base
            kinds = [source["type"][int(p)] for p in pairs]
            for kind in sorted(set(kinds)):
                node_rows.append([name, status, kind, kinds.count(kind)])
            node_rows.append([name, status, "ALL", len(kinds)])
            hits = residues_at_nodes(nodes, pairs, source["cell_res"], source["res_prot"],
                                     n_cells, n_prot)
            totals = {}
            for record, res in hits:
                prot = source["res_prot"][res]
                key = (str(source["prot_chain"][prot]), int(source["res_num"][res]),
                       kinds[record])
                totals[key] = totals.get(key, 0) + 1
            for (chain, number, kind), count in sorted(totals.items()):
                residue_rows.append([name, status, chain, number,
                                     wt_name.get((chain, number), "?"), kind,
                                     int((chain, number) in mutated), count,
                                     f"{count / copies[chain]:.2f}"])

    out.mkdir(parents=True, exist_ok=True)
    write_csv(out / "interface_changes.csv",
              ["variant", "interface", "chains", "size", "measure", f"{ref_name}_pairs",
               "variant_pairs", f"{ref_name}_total", "variant_total", "change",
               "change_percent", "pair_change_min_percent", "pair_change_max_percent"],
              change_rows, notes)
    write_csv(out / "residue_changes.csv",
              ["variant", "chain", "residue_number", f"{ref_name}_residue_name", "interface",
               "mutated_in_variant", f"absent_in_{ref_name}", f"{ref_name}_per_copy",
               "variant_per_copy", "change_per_copy"], residue_change_rows, notes)
    write_csv(out / "lost_gained_nodes.csv",
              ["variant", "status", "interface", "node_pair_records"], node_rows, notes)
    write_csv(out / "lost_gained_residues.csv",
              ["variant", "status", "chain", "residue_number", f"{ref_name}_residue_name",
               "interface", "mutated_in_variant", "records", "per_copy"], residue_rows, notes)

    # Markdown summary: totals only, so disconnected pairs count as zero.
    kinds = sorted(k for k in ref_totals if k[0] != "ALL")
    kinds += sorted({k for t in var_totals for k in t if k not in ref_totals})
    kinds.append(("ALL", "", ""))
    names = [v["summary"]["name"] for v in variants]
    empty = (0, np.zeros(len(MEASURES), dtype=np.int64))
    text = [f"# Inter-subunit connectivity ({ref['summary']['vdw_radii']} radii, "
            f"radius inflation {'on' if ref['summary']['radius_inflation'] else 'off'})", ""]
    text += [f"**{note}**" for note in notes] + ([""] if notes else [])
    text += ["## Reconstruction against the mesh files", "", markdown_table(
        ["structure", "file elements rebuilt %", "rebuilt cells in file %", "edge (A)"],
        [[s["summary"]["name"],
          f"{100 * s['summary']['fraction_file_elements_rebuilt']:.4f}",
          f"{100 * s['summary']['fraction_rebuilt_cells_in_file']:.4f}",
          f"{s['summary']['edge_A']:.5f}"] for s in [ref] + variants]), ""]
    text += [f"Contacts are split into large (at least {args.major_nodes} shared nodes per "
             f"pair in {ref_name}) and small ones.", ""]
    for title, measure in (("Shared nodes", "shared_nodes"),
                           ("Contact faces plus overlap cells", "faces_plus_overlap")):
        i = MEASURES.index(measure)
        rows = []
        for kind in kinds:
            pairs, old = ref_totals.get(kind, empty)
            rows.append([" ".join(kind).strip(), pairs, old[i],
                         f"{old[i] / pairs:.0f}" if pairs else "n/a"]
                        + [percent(t.get(kind, empty)[1][i], old[i]) for t in var_totals])
        text += [f"## {title}", "", f"{ref_name} total over all pairs of the class, then % change "
                 "of that total.", "", markdown_table(
                     ["contact class", "pairs", f"{ref_name} total", f"{ref_name} per pair"] + names,
                     rows), ""]
    text += ["## Connected protein pairs", "", markdown_table(
        ["contact class", ref_name] + names,
        [[" ".join(k).strip(), ref_totals.get(k, empty)[0]]
         + [t.get(k, empty)[0] for t in var_totals] for k in kinds]), ""]
    all_key = ("ALL", "", "")
    size_rows = []
    for var, totals in zip(variants, var_totals):
        removed = ref["summary"]["atoms"] - var["summary"]["atoms"]
        lost = ref_totals[all_key][1][0] - totals[all_key][1][0]
        size_rows.append([var["summary"]["name"], removed, -lost,
                          percent(totals[all_key][1][0], ref_totals[all_key][1][0]),
                          f"{lost / removed:.1f}" if removed > 0 and same_frame(ref, var) else "n/a"])
    text += ["## Change relative to the number of atoms removed", "", markdown_table(
        ["variant", "net atoms removed", "change in shared nodes (all pairs)", "change %",
         "shared nodes lost per removed atom"], size_rows), ""]
    if node_rows:
        text += ["## Lost and gained (node, protein pair) records", "",
                 markdown_table(["variant", "status", "interface", "records"], node_rows), ""]
    if remarks:
        text += ["## Remarks", ""] + [f"- {r}" for r in remarks] + [""]
    (out / "summary.md").write_text("\n".join(text))
    log(f"comparison written to {out}")


# --------------------------------------------------------------------------
# Command line
# --------------------------------------------------------------------------
def build_parser():
    radii_help = "; ".join(
        f"{name}: " + " ".join(f"{e} {r:.2f}" for e, r in table.items())
        for name, table in RADII.items())
    parser = argparse.ArgumentParser(
        description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter,
        epilog="Run '%(prog)s analyze -h' or '%(prog)s compare -h' for the options.")
    sub = parser.add_subparsers(dest="command", required=True)

    one = sub.add_parser("analyze", help="analyze one run directory",
                         description="Measure protein-protein connections in one mesh.")
    one.add_argument("run_dir", help="directory with octreemesh.geometry.dat and the atom file "
                                     "(an F2 id 0 run, where mesh and input share one frame)")
    one.add_argument("--name", required=True, help="label of the structure, e.g. WT")
    one.add_argument("--outdir", required=True, help="directory for this structure's results")
    one.add_argument("--vdw_radii", choices=sorted(RADII), default="mesher",
                     help=f"radius set in Angstrom (default: mesher). {radii_help}. "
                          "Bondi: DOI 10.1021/j100785a001; Alvarez: DOI 10.1039/c3dt50599e")
    one.add_argument("--no_radius_inflation", action="store_true",
                     help="use nominal radii instead of reproducing the mesher's 0.99/percentage "
                          "enlargement")
    one.add_argument("--resolution", type=float, default=0.585,
                     help="mesher internal resolution_ in Angstrom, as printed in batch_run.log "
                          "(default: 0.585)")
    one.add_argument("--min_nodes", type=int, default=10,
                     help="flag protein pairs sharing fewer nodes than this (default: 10); "
                          "they are kept in all totals")
    one.add_argument("--atoms_file", default="1cwp_full_ATOMS.vdb",
                     help="atom file inside run_dir (default: 1cwp_full_ATOMS.vdb)")
    one.add_argument("--force", action="store_true", help="overwrite existing results")
    one.set_defaults(func=analyze)

    two = sub.add_parser("compare", help="compare analyzed structures with a reference",
                         description="Compare 'analyze' results against a reference. Proteins "
                                     "are matched by position, so every variant (SS included) is "
                                     "compared pair by pair and residue by residue. Node-by-node "
                                     "lost and gained records additionally require the "
                                     "reference's grid and coordinates. The run directories used "
                                     "by 'analyze' must still exist.")
    two.add_argument("--reference", required=True, help="results directory of the reference (WT)")
    two.add_argument("variants", nargs="+", help="results directories of the variants")
    two.add_argument("--outdir", required=True, help="directory for the comparison")
    two.add_argument("--atoms_file", default="1cwp_full_ATOMS.vdb",
                     help="atom file inside each run directory (default: 1cwp_full_ATOMS.vdb)")
    two.add_argument("--max_match_distance", type=float, default=5.0,
                     help="largest accepted distance in Angstrom between matched protein "
                          "centroids (default: 5)")
    two.add_argument("--major_nodes", type=int, default=500,
                     help="a protein pair sharing at least this many nodes in the reference is a "
                          "'large' contact, otherwise 'small' (default: 500)")
    two.add_argument("--force", action="store_true", help="overwrite existing results")
    two.set_defaults(func=compare)
    return parser


def main():
    args = build_parser().parse_args()
    args.func(args)


if __name__ == "__main__":
    main()
