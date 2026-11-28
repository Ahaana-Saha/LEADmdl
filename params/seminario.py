#!/usr/bin/env python3
"""
Modified Seminario Method — metal-site force constants from a GFN2-xTB Hessian.

Extracts AMBER-style bond and angle force constants for the Fe(III) coordination
sphere of the LEADmdl porphyrin, from the Cartesian Hessian of a GFN2-xTB
geometry optimization. This is the standard route to parameterizing a bonded
metal model where no library atom types exist (antechamber/GAFF has no iron).

Method:
  Seminario, J. M. Int. J. Quantum Chem. 1996, 60, 1271  (original)
  Allen, Payne, Cole, J. Chem. Theory Comput. 2018, 14, 274 (Modified Seminario:
  bidirectional averaging of each bond/angle sub-Hessian).

Pipeline that produced the inputs:
  1. Excise the metal-site cluster (Fe, 4 coordinating pyrrole N with rings,
     axial OH; meso bonds cut and capped with H) -> cluster.xyz
  2. xtb cluster.xyz --ohess --chrg 0 --uhf 1   (optimize + analytical Hessian)
     -> xtbopt.xyz (relaxed geometry) and `hessian` (Hartree/Bohr^2)
  3. This script -> bond/angle k and equilibrium values, written frcmod-style.

Force constants evaluated at a NON-stationary geometry are meaningless, which is
why the Hessian must come from the optimized cluster, not the raw docked pose.

Usage:
    python seminario.py xtbopt.xyz hessian_opt
"""
import sys
import numpy as np

# ---- physical constants -------------------------------------------------
BOHR = 0.52917721067            # Angstrom per Bohr
HARTREE2KCAL = 627.5094740631   # kcal/mol per Hartree
# bond:  Hartree/Bohr^2 -> kcal/mol/Angstrom^2
BOND_CONV = HARTREE2KCAL / BOHR**2          # = 2240.87...
# angle: Hartree/rad^2 -> kcal/mol/rad^2  (the Bohr^2 cancels against R^2 in Bohr)
ANGLE_CONV = HARTREE2KCAL
# AMBER uses E = K (x - x0)^2, so K = (second derivative) / 2
AMBER_HALF = 0.5

# coordination detection cutoffs (Angstrom)
FE_N_CUT = 2.6
FE_O_CUT = 2.3
BOND_CUT = 1.8      # for finding the C bonded to each coordinating N, and O-H


def read_xyz(path):
    lines = open(path).read().splitlines()
    n = int(lines[0].split()[0])
    els, xyz = [], []
    for ln in lines[2:2 + n]:
        p = ln.split()
        els.append(p[0])
        xyz.append([float(p[1]), float(p[2]), float(p[3])])
    return els, np.array(xyz)            # coords in Angstrom


def read_hessian(path, n_atoms):
    vals, started = [], False
    for ln in open(path):
        s = ln.strip()
        if s.startswith('$hessian'):
            started = True
            continue
        if started:
            if s.startswith('$'):
                break
            vals += s.split()
    H = np.array(vals, dtype=float)[:9 * n_atoms * n_atoms]
    return H.reshape(3 * n_atoms, 3 * n_atoms)   # Hartree/Bohr^2


def sub_block(H, a, b):
    """3x3 interaction block between atoms a and b, sign per Seminario (-k_AB)."""
    return -H[3 * a:3 * a + 3, 3 * b:3 * b + 3]


def _proj_sum(block, vec):
    """Sum_i lambda_i * |vec . eigvec_i| over the eigensystem of a 3x3 block."""
    w, v = np.linalg.eig(block)
    return float(sum(abs(w[i].real) * abs(np.dot(vec, v[:, i].real)) for i in range(3)))


def bond_k(H, xyz, a, b):
    """Modified Seminario bond force constant (kcal/mol/A^2) and length (A)."""
    r = xyz[b] - xyz[a]
    length = np.linalg.norm(r)
    u = r / length
    k_ab = _proj_sum(sub_block(H, a, b), u)     # project A->B block
    k_ba = _proj_sum(sub_block(H, b, a), -u)    # project B->A block
    k = 0.5 * (k_ab + k_ba) * BOND_CONV         # bidirectional average
    return AMBER_HALF * k, length


def angle_k(H, xyz, a, b, c):
    """Modified Seminario angle force constant (kcal/mol/rad^2) and angle (deg).
    b is the central atom."""
    rba = (xyz[a] - xyz[b]) / BOHR             # work in Bohr so units cancel
    rbc = (xyz[c] - xyz[b]) / BOHR
    Rba, Rbc = np.linalg.norm(rba), np.linalg.norm(rbc)
    uba, ubc = rba / Rba, rbc / Rbc
    un = np.cross(ubc, uba)
    un /= np.linalg.norm(un)
    upa = np.cross(un, uba)                    # in-plane perpendiculars
    upc = np.cross(ubc, un)
    sa = _proj_sum(sub_block(H, a, b), upa)
    sc = _proj_sum(sub_block(H, c, b), upc)
    inv = 1.0 / (Rba**2 * sa) + 1.0 / (Rbc**2 * sc)
    k = (1.0 / inv) * ANGLE_CONV
    theta = np.degrees(np.arccos(np.clip(np.dot(uba, ubc), -1, 1)))
    return AMBER_HALF * k, theta


def neighbors(xyz, i, cut, els=None, only=None):
    out = []
    for j in range(len(xyz)):
        if j == i:
            continue
        if only and els[j] not in only:
            continue
        if np.linalg.norm(xyz[j] - xyz[i]) < cut:
            out.append(j)
    return out


def main(xyz_path, hess_path):
    els, xyz = read_xyz(xyz_path)
    H = read_hessian(hess_path, len(els))

    fe = els.index('Fe')
    Ns = [j for j in neighbors(xyz, fe, FE_N_CUT, els, {'N'})]
    Os = [j for j in neighbors(xyz, fe, FE_O_CUT, els, {'O'})]
    print(f"# Fe = atom {fe};  coordinating N = {Ns};  axial O = {Os}\n")

    # ---- Fe-N and Fe-O bonds ----
    feN = [bond_k(H, xyz, fe, n) for n in Ns]
    feO = [bond_k(H, xyz, fe, o) for o in Os]
    kN = np.mean([k for k, _ in feN]); rN = np.mean([r for _, r in feN])
    kO = np.mean([k for k, _ in feO]); rO = np.mean([r for _, r in feO])

    print("BOND            k(kcal/mol/A^2)   r0(A)")
    print(f"  FE-n2  (avg of {len(Ns)})   {kN:8.1f}      {rN:5.2f}")
    print(f"  FE-oh               {kO:8.1f}      {rO:5.2f}\n")

    # ---- angles ----
    print("ANGLE                 k(kcal/mol/rad^2)  theta0(deg)")
    # N-Fe-N (cis only, ~90)
    cis = []
    for i in range(len(Ns)):
        for j in range(i + 1, len(Ns)):
            k, t = angle_k(H, xyz, Ns[i], fe, Ns[j])
            if t < 135:                      # cis
                cis.append((k, t))
    if cis:
        print(f"  n2-FE-n2 (cis)        {np.mean([k for k,_ in cis]):8.1f}     "
              f"{np.mean([t for _,t in cis]):6.1f}")
    # N-Fe-O
    nfo = [angle_k(H, xyz, n, fe, o) for n in Ns for o in Os]
    if nfo:
        print(f"  n2-FE-oh             {np.mean([k for k,_ in nfo]):8.1f}     "
              f"{np.mean([t for _,t in nfo]):6.1f}")
    # Fe-N-C (C bonded to each coordinating N)
    fnc = []
    for n in Ns:
        for c in neighbors(xyz, n, BOND_CUT, els, {'C'}):
            fnc.append(angle_k(H, xyz, fe, n, c))
    if fnc:
        print(f"  FE-n2-c2             {np.mean([k for k,_ in fnc]):8.1f}     "
              f"{np.mean([t for _,t in fnc]):6.1f}")
    # Fe-O-H
    foh = []
    for o in Os:
        for h in neighbors(xyz, o, BOND_CUT, els, {'H'}):
            foh.append(angle_k(H, xyz, fe, o, h))
    if foh:
        print(f"  FE-oh-ho             {np.mean([k for k,_ in foh]):8.1f}     "
              f"{np.mean([t for _,t in foh]):6.1f}")


if __name__ == "__main__":
    xyz = sys.argv[1] if len(sys.argv) > 1 else "xtbopt.xyz"
    hess = sys.argv[2] if len(sys.argv) > 2 else "hessian_opt"
    main(xyz, hess)
