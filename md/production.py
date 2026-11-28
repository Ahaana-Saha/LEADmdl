#!/usr/bin/env python3
"""
LEADmdl — 50 ns production MD (OpenMM) of the inhibitor-alpha-synuclein fibril complex.

Production-run script as executed (Kaggle, T4 GPU). Checkpoint-restartable: a
fresh start loads the equilibrated state (equil.xml); if prod.chk exists it
resumes, so the 50 ns can span several GPU sessions.

Upstream (not in this script):
  - solv.prmtop / solv.inpcrd : built in tleap (ff14SB protein + GAFF2 ligand +
    ../params/outputs/fe.frcmod metal parameters, TIP3P 10 A box, ~0.15 M NaCl).
  - equil.xml : minimized + 250 ps NPT-equilibrated state.

System: PME (1.0 nm cutoff), HBonds constrained, LangevinMiddle 310 K / 2 fs,
MonteCarlo barostat 1 bar.
Output: prod.dcd (10 ps/frame), prod.chk (0.5 ns), prod.log, prod_final.xml.

Paths use the Kaggle /kaggle/input and /kaggle/working layout.
"""
from openmm.app import *
from openmm import *
from openmm.unit import *
import glob, os, sys
def find(n): return (glob.glob(f'/kaggle/input/**/{n}',recursive=True)+glob.glob(n)+glob.glob(f'/kaggle/working/{n}'))[0]

prmtop = AmberPrmtopFile(find('solv.prmtop'))
system = prmtop.createSystem(nonbondedMethod=PME, nonbondedCutoff=1.0*nanometer, constraints=HBonds)
system.addForce(MonteCarloBarostat(1*bar, 310*kelvin))
integrator = LangevinMiddleIntegrator(310*kelvin, 1/picosecond, 0.002*picoseconds)
sim = Simulation(prmtop.topology, system, integrator)       # auto-picks the GPU (OpenCL)
print('platform:', sim.context.getPlatform().getName())

W='/kaggle/working'; ckpt=f'{W}/prod.chk'
if os.path.exists(ckpt):
    sim.loadCheckpoint(ckpt); print('resumed from checkpoint, step', sim.currentStep)
else:
    sim.loadState(find('equil.xml')); print('started from equilibrated state')

TOTAL = 25_000_000      # 50 ns @ 2 fs
sim.reporters.append(DCDReporter(f'{W}/prod.dcd', 5000, append=os.path.exists(f'{W}/prod.dcd')))  # frame /10 ps
sim.reporters.append(CheckpointReporter(ckpt, 250000))        # checkpoint /0.5 ns
sim.reporters.append(StateDataReporter(f'{W}/prod.log', 25000, step=True, time=True,
                     temperature=True, potentialEnergy=True, speed=True, progress=True, totalSteps=TOTAL))
sim.reporters.append(StateDataReporter(sys.stdout, 100000, step=True, temperature=True, speed=True,
                     progress=True, totalSteps=TOTAL))
sim.step(TOTAL - sim.currentStep)
sim.saveState(f'{W}/prod_final.xml')
print('=== 50 ns PRODUCTION DONE ===')
