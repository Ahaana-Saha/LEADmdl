#!/usr/bin/env python3
"""
LEADmdl MD analysis (2) — fibril-core stability and GAVV capping.

Reads solv.prmtop + prod.dcd and reports:
  1) fibril-core backbone RMSD (did the protein stay folded?)
  2) ligand RMSD aligned on the LOCAL binding region (removes global fibril drift)
  3) number of GAVV-region contacts over time (does it stay capped?)
and writes md_clean.png (3-panel time course).

GAVV residues are the renumbered resids for Val66/70/71 and Thr72 across the
terminal chains of the truncated core; adjust the resid list to your topology.

Requires: MDAnalysis, numpy, matplotlib.  (pip install MDAnalysis)
"""
import numpy as np, glob
import matplotlib.pyplot as plt
import MDAnalysis as mda
from MDAnalysis.analysis import rms, distances

PRM=(glob.glob('/kaggle/input/**/solv.prmtop',recursive=True)+glob.glob('solv.prmtop'))[0]
DCD=(glob.glob('/kaggle/input/**/prod.dcd',recursive=True)+glob.glob('prod.dcd'))[0]
u=mda.Universe(PRM,DCD); n=len(u.trajectory); ns=np.arange(n)*0.01   # 10 ps/frame

lig=u.select_atoms('resname LIG')
# GAVV-region residues (renumbered): Val70/71, Thr72, Val66 across chains A,B,C
gavv=u.select_atoms('protein and resid 23 27 28 29 76 80 81 82 129 133 134 135')

# 1) fibril core stability (is the protein staying folded?)
Rf=rms.RMSD(u,u,select='protein and name CA').run()
fib_rmsd=Rf.results.rmsd[:,2]

# 2) ligand RMSD aligned on the LOCAL binding region (removes global fibril drift)
Rl=rms.RMSD(u,u,select='(protein and name CA and resid 20:35)',
            groupselections=['resname LIG and not name H*']).run()
lig_local=Rl.results.rmsd[:,3]

# 3) number of GAVV contacts over time
ngavv=[]
for ts in u.trajectory:
    near=u.select_atoms('(group g) and around 4.5 resname LIG', g=gavv)
    ngavv.append(len(near.residues))
ngavv=np.array(ngavv)

print(f'Fibril core RMSD: mean {fib_rmsd.mean():.2f} max {fib_rmsd.max():.2f} A  (<~4 = stayed folded)')
print(f'Ligand RMSD (local align): mean {lig_local.mean():.2f} final {lig_local[-1]:.2f} A')
print(f'GAVV contacts: mean {ngavv.mean():.1f}  min {ngavv.min()}  (stays >0 = stays capped)')

fig,ax=plt.subplots(1,3,figsize=(15,4))
ax[0].plot(ns,fib_rmsd); ax[0].set(title='Fibril core RMSD',xlabel='ns',ylabel='A')
ax[1].plot(ns,lig_local,color='teal'); ax[1].set(title='Ligand RMSD (local align)',xlabel='ns',ylabel='A')
ax[2].plot(ns,ngavv,color='firebrick'); ax[2].set(title='GAVV contacts',xlabel='ns',ylabel='# residues')
plt.tight_layout(); plt.savefig('/kaggle/working/md_clean.png',dpi=130); plt.show()
