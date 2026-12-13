# Nanoindentation of CCMV capsid mutants

Scripts to build the glycine mutants of the CCMV capsid, mesh and indent them
with OctreeMesh, and compute the reported quantities. The figure-drawing scripts
are not included.

| File | Purpose |
|---|---|
| `mutate_vdb.py` | builds a Gly mutant from a capsid `.vdb` file |
| `1cwp_contacts.csv` | VIPERdb residue contact table of 1CWP |
| `mutants/select_controls.py` | selects control sets matched to MUT1 |
| `mutants/generate.sh` | builds the 20 control capsids |
| `mutants/random_sets_vs_mut1.csv` | residues of every set |
| `mutants/method.txt` | how the control sets were selected |
| `analysis/residue_response.py`, `run_residue_response.sh` | residue values, maxima, statistics, error checks |
| `analysis/subunit_connectivity.py`, `run_connectivity.sh` | connectivity between subunits |
| `analysis/load_region.py` | loaded and fixed regions |
| `analysis/mean_load.py` | mean displacement of the loaded elements |
| `analysis/max_locations.py` | positions of the largest displacement and stress |
| `analysis/tolerance_effect.py` | effect of the solver tolerance on the reported changes |

## Requirements

- OctreeMesh, branch `dev01`. Build from the repository root with `make`
  (needs `g++`, `gfortran` and OpenMP).
- Python 3 with NumPy and SciPy (used here: Python 3.12.3, NumPy 1.26.4,
  SciPy 1.11.4).
- Per simulation: about 80 GB of memory, 30 GB of disk and 1.5 to 4.3 hours
  with 20 to 30 threads. There are 30 simulations (6 structures, 5 sites).
- Per analysis extraction: about 35 GB of memory.

## Working folder

Copy this folder out of the repository and work in the copy. Below, `REPO` is
the OctreeMesh repository and all other paths are relative to the working folder.
The analysis scripts expect one folder per structure, each with its runs:

    WT/  MUT1/  MUT2/  MUT3/  MUT4/  SS/
      1cwp_full.vdb  run_capsim.sh  run_capsim_batch.sh  capsim_config.sh  runs/

## 1. Input data

| Data | Source | MD5 of the file used |
|---|---|---|
| CCMV wild type, 1CWP | https://viperdb.org/Info_Page.php?VDB=1cwp (Downloads, Full Capsid) | `73711775e26eb4119be1ae686b74c6e0` |
| Salt-stable K42R mutant, 1ZA7 | https://viperdb.org/Info_Page.php?VDB=1za7 (Downloads, Full Capsid) | `34a7ae35d1133d99a911ad2b070f96e5` |
| Contact table of 1CWP | https://viperdb.org/Contact_Tables.php?VDB=1cwp (first "Download CSV") | `56caa3a16ffd62e3c8732a6761f3a154` |

Compared with VIPERdb on 2026-12-12:

- The 1ZA7 file and the contact table are identical to the files used.
- The 1CWP file served by VIPERdb holds the same capsid in the same orientation
  (positions within 0.044 A) but lists the protein copies in a different order.
  To reproduce the runs exactly, use `REPO/HOW_TO/1cwp_full.vdb.gz`, which is
  identical to the file used.

Please cite VIPERdb when using these data.

    mkdir -p WT SS
    gunzip -c REPO/HOW_TO/1cwp_full.vdb.gz > WT/1cwp_full.vdb
    gunzip -c 1za7_full.vdb.gz > SS/1cwp_full.vdb    # the downloaded 1ZA7 file

The pipeline accepts only a few capsid names, so every structure, 1ZA7
included, is stored as `1cwp_full.vdb` and run as `1cwp`.

## 2. Mutants

Mutated residues are replaced by glycine in all 180 proteins.

    mkdir -p MUT1 MUT2 MUT3 MUT4
    python3 mutate_vdb.py --input WT/1cwp_full.vdb --out MUT1/1cwp_full.vdb \
        --mutate PRO99 PHE120 GLU176 ARG179 PRO188 VAL189
    python3 mutate_vdb.py --input WT/1cwp_full.vdb --out MUT2/1cwp_full.vdb \
        --mutate GLN40 GLU77 ARG90 VAL133 PHE142 ASP184

Do not add `--strict` for MUT2: residue 40 is not resolved in chain A.

MUT3 and MUT4 are two of the matched control sets (R28_10 and R25_01):

    (cd mutants && ./generate.sh)            # -n for a dry run
    cp mutants/R28_10/1cwp_full.vdb MUT3/
    cp mutants/R25_01/1cwp_full.vdb MUT4/

To repeat the selection of the control sets (needs `WT/1cwp_full.vdb`):

    (cd mutants && python3 select_controls.py --vdb ../WT/1cwp_full.vdb \
        --contacts ../1cwp_contacts.csv --out random_sets_vs_mut1.csv)

Protein atoms expected in each structure:

| WT | MUT1 | MUT2 | MUT3 | MUT4 | SS (1ZA7) |
|---|---|---|---|---|---|
| 214,440 | 209,400 | 209,160 | 209,400 | 209,940 | 216,900 |

## 3. Configure each structure folder

    for s in WT MUT1 MUT2 MUT3 MUT4 SS; do
        cp REPO/run_capsim.sh REPO/run_capsim_batch.sh REPO/capsim_config.sh $s/
    done

In each `capsim_config.sh` set `cone=76.40` (the default is 15.00) and keep
`load_ele=0.00`, `Young=0.0193` (193 MPa), `T=3`, `VDW=1` and `ref_lev=5`.
The resolution in this file is replaced by the `--res` option below.

`run_capsim.sh` must write the back-rotated PDB from the matrix in the run
folder: on the `apply-matrix.awk` line of step 5, use
`${RUN_DIR}/rotate_Z2F.mtx`, not `${SCRIPT_DIR}/rotate_Z2F.mtx`. Otherwise all
coordinates in `*_back.pdb` are zero.

## 4. Simulations

In each structure folder:

    cd WT
    ./run_capsim_batch.sh --pdb 1cwp --folds 2_0,2_1,3_0,3_1,5_0 --res 1 \
        --threads 20 --bin REPO/bin --vdb-dir . --strict-skips
    REPO/TOOLS/anal_capsim_batch.sh --work_dir runs --extract_sim_data
    cd ..

Each run goes through five steps:

| Step | Program | Result |
|---|---|---|
| 1 | `extract_ATOM` | protein atoms only; RNA and other records removed |
| 2 | `octree_mesh` | volumetric mesh, load, supports and solver files |
| 3 | `meshsolver` | displacements and stresses (`octreemesh.post.res`) |
| 4 | `mesh2pdb` | results written to a PDB file |
| 5 | `apply-matrix.awk` | PDB rotated back to the original frame |

The PDB values of step 4 are rescaled and logarithmic. They are not physical
values; the analysis below reads `octreemesh.post.res`.

| Site name | `--folds` | Run folder | Loading direction |
|---|---|---|---|
| 2F0 | 2_0 | F2id0 | (0, 0, 125.1), two-fold |
| 2F1 | 2_1 | F2id1 | (23.892, 38.658, 125.1), quasi two-fold |
| 3F0 | 3_0 | F3id0 | (47.784, 0, 125.1), three-fold |
| 3F1 | 3_1 | F3id1 | (-47.784, 0, 125.1), three-fold |
| 5F0 | 5_0 | F5id0 | (0, 77.316, 125.1), five-fold |

The mesh is turned so that the loading direction is +z. A total load of 1 nN is
applied along -z, as a uniform body force, to the outermost elements within 76.4
degrees of +z. The outer nodes within 76.4 degrees of -z are fixed. Poisson's
ratio is 0.3. The solver is conjugate gradient with Jacobi preconditioner and
tolerance 1e-5.

## 5. Analysis

The scripts take, for each structure and site, the newest complete run at
resolution 1.00. Keep test runs outside the `runs/` folders.

Run in this order, from the working folder:

    ./analysis/run_residue_response.sh --steps 0      # self-test
    ./analysis/run_residue_response.sh --steps 1      # check the runs listed
    ./analysis/run_residue_response.sh --steps 2,3    # extract, compare
    ./analysis/run_residue_response.sh --steps 4      # 3F0 against 3F1
    ./analysis/run_connectivity.sh
    python3 analysis/max_locations.py

`run_connectivity.sh` needs exactly one `F2id0` run at resolution 1.00 in each
structure folder.

Loaded region (wild type) and mean loaded displacement, one JSON line each:

    python3 analysis/load_region.py F2id0
    python3 analysis/mean_load.py MUT1 F2id0

## 6. Solver tolerance analysis

The simulations use a tolerance of 1e-5. To estimate the solver error, one run of
the wild type and of each mutant is solved again at 1e-3, 1e-7 and 1e-9, on the
same mesh (15 solves). The 1e-9 solution is the reference. The sites used were:

| Structure | WT | MUT1 | MUT2 | MUT3 | MUT4 |
|---|---|---|---|---|---|
| Site | 2F0 | 2F1 | 3F0 | 3F1 | 5F0 |

Set up the folders and solve, one run after another, from the working folder
(each solve needs about the same memory as a production run; the number of
solver iterations grows from about 1,500 at 1e-3 to 10,000 at 1e-9):

    for pair in WT:F2id0 MUT1:F2id1 MUT2:F3id0 MUT3:F3id1 MUT4:F5id0; do
        s=${pair%:*}
        run=$(ls -d "$PWD/$s"/runs/1CWP_${pair#*:}_R1.00_*/ | tail -1)
        mkdir -p tolerance/$s
        ln -sfn "${run%/}" tolerance/$s/e10-5          # the production run
        for e in 3 7 9; do
            d=tolerance/$s/e10-$e
            mkdir -p $d
            ln -sf "${run}octreemesh.geometry.dat" "${run}octreemesh.problem.dat" $d/
            sed "s/^1e-05 ; Tolerance/1e-0$e ; Tolerance/" \
                "${run}octreemesh.solver.dat" > $d/octreemesh.solver.dat
            (cd $d && REPO/bin/meshsolver octreemesh 2 > octreemesh_solver.out)
        done
    done

Then extract and compare (step 2 above must have been run first), and measure the
effect on the reported changes:

    ./analysis/run_residue_response.sh --steps 5,6
    python3 analysis/tolerance_effect.py

Values obtained with the runs of this study, relative to 1e-9 (largest over the
five structures):

| Tolerance | Largest change of a maximum (%) | Residue values: median (%) | Residue values: 99th percentile (%) |
|---|---|---|---|
| 1e-3 | 2.9 | 5.0 | 52 |
| 1e-5 (production) | 0.04 | 0.063 | 0.88 |
| 1e-7 | 0.0003 | 0.001 | 0.008 |

Replacing the wild-type or the mutant run of a comparison by its 1e-9 solution
moves the median change at the mutated residues by at most 0.09 percentage points
and the interquartile range by at most 0.37.

This analysis covers the solver error only, not the mesh discretization error.

## 7. Results

Under `analysis/results/`:

| File | Content |
|---|---|
| `residue_response/compare/maxima.csv` | largest displacement and von Mises stress of every run |
| `residue_response/compare/rj_stats.csv` | median and IQR of the change at the mutated residues |
| `residue_response/compare/rj_per_residue.csv` | change of every mutated residue |
| `residue_response/compare/mannwhitney.csv` | MUT1 against each control |
| `residue_response/pair/` | 3F0 against 3F1 |
| `residue_response/tolerance/tolerance.md` | differences between solver tolerances |
| `residue_response/tolerance/effect_on_changes.csv` | effect of the tolerance on the changes at mutated residues |
| `mesher/comparison/interface_changes.csv` | shared mesh nodes by interface type |
| `max_locations.json` | positions of the maxima |

In the tables, use the rows with field `disp` or `vm` and mode `backbone`.
Cliff's delta is `2 * auc - 1`, with `auc` from `mannwhitney.csv`.

No mesh convergence test was performed.
