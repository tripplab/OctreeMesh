#!/usr/bin/env python3
"""Where the load and the supports sit in a wild-type run, and the stiffness that
follows.  Prints one JSON line.

    python3 load_region.py SITE        e.g.  python3 load_region.py F2id1

Lengths are in Angstrom, angles in degrees from the loading axis (+z)."""
import os
import sys,glob,json,numpy as np
HERE=os.path.dirname(os.path.abspath(__file__))
ROOT=os.path.dirname(HERE)
sys.path.insert(0,HERE)
import residue_response as rr
from scipy.sparse import coo_matrix
from scipy.sparse.csgraph import connected_components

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

site=sys.argv[1]
d=find_run("WT",site)
X,conn,mat=rr.read_geometry(d+"octreemesh.geometry.dat")
c=0.5*(X.min(0)+X.max(0))
h=float(np.linalg.norm(X[conn[0,1]]-X[conn[0,0]]))   # element edge; the mesh may be rotated
cen=np.zeros((len(conn),3),np.float32)
for k in range(8): cen+=(X[conn[:,k]]-c).astype(np.float32)/8
r=np.sqrt((cen**2).sum(1))
ang=np.degrees(np.arccos(np.clip(cen[:,2]/r,-1,1)))
L=mat==2
out={"site":site,"run":os.path.relpath(d,ROOT),"edge_A":float(h),"n_elem":len(conn),"n_loaded":int(L.sum())}
q=lambda v:[round(float(x),1) for x in np.percentile(v,[0,5,50,95,100])]
rho=np.hypot(cen[:,0],cen[:,1])
out["all_r"]=q(r); out["load_r"]=q(r[L]); out["load_ang"]=q(ang[L]); out["load_rho"]=q(rho[L])
out["load_frac_rho_le70"]=round(float((rho[L]<=70).mean()),3)
# fraction of viewing directions (equal solid angle bins about +z) inside the cone that carry load
def occ(sel):
    cz=np.clip((cen[sel,2]/r[sel]),-1,1); ph=np.arctan2(cen[sel,1],cen[sel,0])
    H,_,_=np.histogram2d(cz,ph,bins=[40,120],range=[[np.cos(np.radians(76.4)),1],[-np.pi,np.pi]])
    return H>0
m=occ((ang<=76.4)&(r>0)); l=occ(L)
out["cap_solid_angle_fraction_loaded"]=round(float(l.sum()/m.sum()),3)
# connected patches of loaded elements (shared nodes)
e=conn[L]; _,inv=np.unique(e,return_inverse=True); inv=inv.reshape(e.shape)
ne=len(e); nn=inv.max()+1
B=coo_matrix((np.ones(ne*8),(np.repeat(np.arange(ne),8),inv.ravel())),shape=(ne,nn)).tocsr()
ncomp,lab=connected_components(B@B.T,directed=False)
sz=np.sort(np.bincount(lab))[::-1]
out["patches"]=int(ncomp); out["largest_patches"]=sz[:8].tolist()
F=L.sum()*h**3*load_density(d)*9.80665*0.1
out["total_load_nN"]=round(float(F),4)
# fixed nodes
txt=open(d+"octreemesh.problem.dat","rb").read()
i=txt.index(b"Displacements count"); n=int(txt[txt.rfind(b"\n",0,i)+1:i].split()[0])
lines=txt[i:].split(b"\n")[1:]
ids=[]
for ln in lines:
    t=ln.split()
    if not t or t[0].startswith(b";"): continue
    ids.append(int(t[0]))
    if len(ids)==n: break
P=X[np.array(ids)-1]-c; pr=np.sqrt((P**2).sum(1))
out["n_fixed_nodes"]=n; out["fix_r"]=q(pr); out["fix_ang_from_minus_z"]=q(np.degrees(np.arccos(np.clip(-P[:,2]/pr,-1,1)))); out["fix_rho"]=q(np.hypot(P[:,0],P[:,1]))
del cen,txt
u,vm=rr.read_post_res(d+"octreemesh.post.res",len(X),len(conn))
del vm
ue=np.zeros(len(e))
for k in range(8): ue+=u[e[:,k],2]/8
mag=np.sqrt((u**2).sum(1)); j=int(mag.argmax()); p=X[j]-c
out["loaded_uz_A"]=q(ue); out["loaded_mean_uz_A"]=round(float(ue.mean()),4)
out["max_disp_A"]=round(float(mag[j]),4); out["max_node_ang"]=round(float(np.degrees(np.arccos(p[2]/np.linalg.norm(p)))),1); out["max_node_r"]=round(float(np.linalg.norm(p)),1); out["max_node_in_loaded"]=bool(np.isin(j,e))
out["k_max_Nm"]=round(float(F/(mag[j]*0.1)),2); out["k_meanload_Nm"]=round(float(F/(-ue.mean()*0.1)),2)
print(json.dumps(out))
