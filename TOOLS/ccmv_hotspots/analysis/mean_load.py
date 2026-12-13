#!/usr/bin/env python3
"""Mean displacement of the loaded elements in one run.  Prints one JSON line.

    python3 mean_load.py STRUCTURE SITE        e.g.  python3 mean_load.py MUT1 F3id2

Displacements are in Angstrom (mesh units), the total load in nN."""
import os
import sys,glob,json,numpy as np
HERE=os.path.dirname(os.path.abspath(__file__))
ROOT=os.path.dirname(HERE)
sys.path.insert(0,HERE)
import residue_response as rr


def find_run(structure, site):
    """Newest finished R1.00 run of a structure at a site (by the batch time stamp
    in the folder name); finished = the solver log reports the von Mises maximum."""
    runs = []
    for d in sorted(glob.glob(os.path.join(ROOT, structure, "runs", "*_%s_R1.00_B*/" % site))):
        out = os.path.join(d, "octreemesh_solver.out")
        if os.path.exists(d + "octreemesh.post.res") and os.path.exists(out):
            if "Maximum Von Mises" in open(out, errors="replace").read():
                runs.append(d)
    if not runs:
        sys.exit("no finished run for %s %s under %s" % (structure, site, ROOT))
    return runs[-1]


def load_density(run):
    """Density of the 'Loaded' material; the mesher sets a different value per site."""
    for line in open(run + "octreemesh.problem.dat", "rb").read(20000).decode("ascii", "replace").split("\n"):
        if line.rstrip().endswith("; Loaded"):
            return float(line.split()[2])
    sys.exit("no 'Loaded' material in " + run)

s,site=sys.argv[1],sys.argv[2]
d=find_run(s,site)
X,conn,mat=rr.read_geometry(d+"octreemesh.geometry.dat")
e=conn[mat==2]; n_nodes=len(X)
h=float(np.linalg.norm(X[conn[0,1]]-X[conn[0,0]]))   # element edge; the mesh may be rotated
del conn,X
dens=load_density(d)
f,mm=rr.open_mm(d+"octreemesh.post.res")
i=mm.find(b'Result "Displacement"'); v,end,_=rr._block(mm,i); rr._sequential(mm,v,end)
rows=rr.parse_block(mm,v,end,4)
assert len(rows)==n_nodes and rows[0,0]==1 and rows[-1,0]==n_nodes
u=rows[:,1:]
ue=np.zeros((len(e),3))
for k in range(8): ue+=u[e[:,k]]/8
mag=np.sqrt((u**2).sum(1))
print(json.dumps(dict(s=s,site=site,run=os.path.relpath(d,ROOT),n_loaded=len(e),load_nN=len(e)*h**3*dens*9.80665*0.1,
    mean_axial=float(-ue[:,2].mean()),mean_mag=float(np.sqrt((ue**2).sum(1)).mean()),median_axial=float(np.median(-ue[:,2])),max_disp=float(mag.max()))),flush=True)
