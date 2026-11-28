# LEADmdl — bonded-metal MD of a porphyrin inhibitor on the α-synuclein fibril

Parameterization and molecular-dynamics code for **LEADmdl**, a neutral iron(III)
porphyrin designed to cap the α-synuclein fibril growth terminus at the
⁶⁸GAVVT⁷² steric zipper. The challenge this repo solves is MD of a transition-
metal complex for which no standard force field exists: the Fe(III) site is
described by a **bonded model** whose parameters come from a quantum Hessian via
the **Modified Seminario Method**, not from a library.

```
params/   metal-site force-field parameterization (Seminario / GFN2-xTB)
md/       OpenMM production run + trajectory analysis
```

## Full pipeline

```
cluster.xyz ─ xtb --ohess ─ hessian_opt ─ seminario.py ─ fe.frcmod ┐
                                                                    ├─ tleap ─ solv.prmtop
GAFF2 ligand (antechamber) + GFN2 charges ─ lig.mol2 ───────────────┘            │
                                                                                 │
                              equil.xml  ◄── minimize + 250 ps NPT equilibration ─┘
                                   │
                              production.py ── 50 ns ── prod.dcd
                                                           │
                              analyze_binding.py / analyze_stability.py ── plots + metrics
```

## 1. Metal-site parameters — `params/`

Bonded force constants for the Fe(III) coordination sphere by the Modified
Seminario Method (Seminario 1996; Allen, Payne, Cole, *JCTC* 2018).

1. Excise the metal cluster (Fe, 4 coordinating pyrrole N with rings, axial OH;
   meso bonds capped with H) → `inputs/cluster.xyz` (39 atoms, charge 0, doublet).
2. Optimize + analytical Hessian under GFN2-xTB:
   ```bash
   xtb cluster.xyz --ohess --chrg 0 --uhf 1     # -> xtbopt.xyz, hessian
   ```
   The Hessian must come from the optimized geometry; force constants at a
   non-stationary point (the raw docked pose) are meaningless.
3. Extract parameters:
   ```bash
   cd params && python seminario.py inputs/xtbopt.xyz inputs/hessian_opt
   ```

`seminario.py` reproduces the deposited `outputs/fe.frcmod`:

| term        | Seminario (raw) | `fe.frcmod` | note |
|-------------|-----------------|-------------|------|
| FE–n2 (r₀)  | 27.1 (2.00 Å)   | 28.0 (2.00) | kept |
| FE–oh (r₀)  | 127.1 (1.82 Å)  | 127.0 (1.82)| kept |
| FE–n2–c2    | 111.2 (127.0°)  | 111.0 (127.0)| kept |
| FE–oh–ho    | 24.6 (116.6°)   | 25.0 (116.6)| kept |
| n2–FE–n2    | 92.3 (89.8°)    | 40.0 (90.0) | **softened** |
| n2–FE–oh    | 55.9 (93.9°)    | 40.0 (94.0) | **softened** |

The two Fe-centred equatorial bends were softened to 40 kcal·mol⁻¹·rad⁻¹
deliberately: the rigid porphyrin macrocycle holds the equatorial geometry, and
an over-stiff N–Fe–N / N–Fe–O term fights the ring under dynamics. GFN2-xTB
underestimates metal–ligand stiffness relative to hybrid DFT, so the bond
constants are a working lower bound.

`outputs/`: `fe.frcmod` (metal params), `ligfull.charges` (GFN2 charges,
Fe = +0.664), `lig.mol2` (ligand with Fe reintroduced + explicit coordination
bonds). The organic scaffold is typed under GAFF2 with iron removed, then the
metal is added back with its own type and the parameters above supplied in tleap.

## 2. Molecular dynamics — `md/`

- **`production.py`** — 50 ns in OpenMM: PME (1.0 nm cutoff), HBonds constrained,
  LangevinMiddle 310 K / 2 fs, MonteCarlo barostat 1 bar. Checkpoint-restartable
  (loads `equil.xml`, resumes from `prod.chk`), so the run can span several GPU
  sessions. Writes `prod.dcd` (10 ps/frame), `prod.chk`, `prod.log`.
- **`analyze_binding.py`** — ligand RMSD on the fibril, min ligand–fibril
  distance, per-residue contact occupancy (4.5 Å), and mean Fe–N distance
  (bonded-model stability). → `md_analysis.png`.
- **`analyze_stability.py`** — fibril-core backbone RMSD, locally-aligned ligand
  RMSD, and GAVV-region contact count over time. → `md_clean.png`.

Upstream of `production.py` (not scripted here): the tleap system build
(ff14SB + GAFF2 + `fe.frcmod`, TIP3P 10 Å box, ~0.15 M NaCl → `solv.prmtop`) and
the minimize + 250 ps equilibration that writes `equil.xml`.

## Requirements

- Parameterization: `python ≥ 3.8`, `numpy`; `xtb` only to regenerate the Hessian.
- MD: `OpenMM` (GPU), `AmberTools` (tleap/antechamber) for the system build.
- Analysis: `MDAnalysis`, `numpy`, `matplotlib`.

Paths in the MD/analysis scripts use the Kaggle `/kaggle/input`, `/kaggle/working`
layout; adjust for your environment.
