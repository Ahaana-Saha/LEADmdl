#!/usr/bin/env python3
"""
LEADmdl MD analysis (1) — binding persistence and metal-model stability.

Reads solv.prmtop + prod.dcd and reports:
  1) ligand RMSD after aligning on the fibril (does it stay put?)
  2) minimum ligand-fibril distance (stays in contact or detaches?)
  3) per-residue contact occupancy within 4.5 A
  4) mean Fe-N distance over time (did the bonded metal model hold?)
and writes md_analysis.png (3-panel time course).

Requires: MDAnalysis, numpy, matplotlib.  (pip install MDAnalysis)
Paths use the Kaggle /kaggle/input and /kaggle/working layout.
"""
import MDAnalysis as mda
from MDAnalysis.analysis import rms
from MDAnalysis.analysis import distances
import numpy as np, glob
import matplotlib.pyplot as plt

PRM = (glob.glob('/kaggle/input/**/solv.prmtop',recursive=True)+glob.glob('solv.prmtop')+glob.glob('/kaggle/working/solv.prmtop'))[0]
DCD = (glob.glob('/kaggle/input/**/prod.dcd',recursive=True)+glob.glob('prod.dcd')+glob.glob('/kaggle/working/prod.dcd'))[0]
u = mda.Universe(PRM, DCD)
n = len(u.trajectory)
ns = np.linspace(0, 50*n/2500, n)   # 2500 frames = full 50 ns; scales if shorter
print(f'frames: {n}  (~{ns[-1]:.1f} ns)   atoms: {len(u.atoms)}')

lig = u.select_atoms('resname LIG')
print('ligand atoms:', len(lig))

# 1) ligand RMSD after aligning on the fibril (does it stay put?)
R = rms.RMSD(u, u, select='protein and name CA',
             groupselections=['resname LIG and not name H*']).run()
lig_rmsd = R.results.rmsd[:,3]

# 2) min ligand-fibril distance (does it stay in contact or detach?)
prot = u.select_atoms('protein')
mind = []
for ts in u.trajectory:
    mind.append(distances.distance_array(lig.positions, prot.positions).min())
mind = np.array(mind)

# 3) contact occupancy per residue (fraction of frames within 4.5 A)
occ = {}
for ts in u.trajectory:
    near = u.select_atoms('protein and around 4.5 resname LIG')
    for r in near.residues:
        occ[(r.resid, r.resname)] = occ.get((r.resid, r.resname), 0) + 1
occ = {k: v/n for k, v in sorted(occ.items(), key=lambda x:-x[1])}

# 4) Fe coordination stability (did the bonded model hold?)
fe = u.select_atoms('resname LIG and name FE')
coordN = u.select_atoms('resname LIG and type N') or u.select_atoms('resname LIG and name N*')
feN = []
for ts in u.trajectory:
    d = distances.distance_array(fe.positions, coordN.positions)[0]
    feN.append(np.sort(d)[:4].mean())   # mean of 4 nearest N
feN = np.array(feN)

# ---- report ----
print(f'\nLigand RMSD: start {lig_rmsd[0]:.2f}  mean {lig_rmsd.mean():.2f}  final {lig_rmsd[-1]:.2f}  max {lig_rmsd.max():.2f} A')
print(f'Min lig-fibril contact: mean {mind.mean():.2f}  max {mind.max():.2f} A  (small = stays bound)')
print(f'Mean Fe-N (should stay ~2.0): mean {feN.mean():.2f}  range {feN.min():.2f}-{feN.max():.2f} A')
print('\nTop contact residues (occupancy):')
for (rid,rn),o in list(occ.items())[:12]:
    print(f'  {rn}{rid}: {o*100:.0f}% of frames')

# ---- plots ----
fig,ax=plt.subplots(1,3,figsize=(15,4))
ax[0].plot(ns, lig_rmsd); ax[0].set(title='Ligand RMSD vs fibril', xlabel='ns', ylabel='RMSD (A)')
ax[1].plot(ns, mind, color='teal'); ax[1].set(title='Min ligand-fibril distance', xlabel='ns', ylabel='A')
ax[2].plot(ns, feN, color='firebrick'); ax[2].set(title='Mean Fe-N distance', xlabel='ns', ylabel='A'); ax[2].set_ylim(1.8,2.3)
plt.tight_layout(); plt.savefig('/kaggle/working/md_analysis.png', dpi=130); plt.show()
print('saved md_analysis.png')
