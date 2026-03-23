#!/usr/bin/env python3
"""
YANG-MILLS MASS GAP -- 4D TRANSFER MATRIX
==========================================
Paper 9: The mass gap is a 3D/4D phenomenon (cube attractor level).

The 2D Eisenstein torus gap closes because mass is NOT a 2D observable.
The mass gap lives in the CUBE level -- the 3D standing wave that forms
when the Eisenstein substrate locks. The correct operator is on the
4D hypercubic (tesseract) lattice with 4-spinor (C^4) Hopf pairs.

This script builds:
  1. The 4D hypercubic torus (tesseract torus) of side L
  2. The merkabit operator M_4D using 4-spinor geometric assignment
     with cross-coupling between upper/lower sectors
  3. The transfer matrix T = exp(-M_4D)
  4. The spectral gap Delta = -log(lam2/lam1)
  5. Finite-size scaling to extract Delta_inf

Tests whether Delta_inf matches:
  - 4   = |assoc|^2 per non-Fano triple
  - 1/4 = inverse of above
  - 1/48 = 1/(4 * h(E6)) in Coxeter-normalised units
  - 1/12 = 1/h(E6)
  - 1/56 = 1/dim(E7_fund)
"""
import numpy as np
from scipy import linalg as sla
import time

# Architecture constants
r_E6 = 6; h_E6 = 12; n_gates = 5; xi = 3; Phi = 1/6
threshold = 4/3; R_inf = 1.4793
DIM = 4  # 4-component spinors

candidates_4d = {
    "4 = |assoc|^2/triple":       4.0,
    "1/4":                         0.25,
    "1/48 = 1/(4*h)":             1/48,
    "1/12 = 1/h(E6)":             1/12,
    "1/56 = 1/dim(E7_fund)":      1/56,
    "1/168 = 1/|PSL(2,7)|":       1/168,
    "1/3 = zero-point":           1/3,
    "4/3 = threshold":            4/3,
    "1/6 = Phi":                  1/6,
    "1/24 = 1/(2h)":              1/24,
    "1/2 = r/h":                  1/2,
}

def best_match(value, cands=None):
    if cands is None: cands = candidates_4d
    best_name, best_diff = None, 1e10
    for name, val in cands.items():
        d = abs(value - val)
        if d < best_diff:
            best_diff = d
            best_name = name
    return best_name, best_diff

# ============================================================================
# 4D HYPERCUBIC TORUS
# ============================================================================
class HypercubicTorus4D:
    """4D torus with side length L. N = L^4 sites."""
    def __init__(self, L):
        self.L = L
        self.ndim = 4
        self.num_nodes = L**4
        self.nodes = []
        self.node_index = {}
        idx = 0
        for a in range(L):
            for b in range(L):
                for c in range(L):
                    for d in range(L):
                        self.nodes.append((a, b, c, d))
                        self.node_index[(a, b, c, d)] = idx
                        idx += 1
        # 4D nearest neighbours: +/- along each of 4 axes
        self.directions = []
        for dim in range(4):
            for sign in [+1, -1]:
                delta = [0, 0, 0, 0]
                delta[dim] = sign
                self.directions.append(tuple(delta))
        # Build edge list (undirected)
        self.edges = []
        edge_set = set()
        self.neighbours = {i: [] for i in range(self.num_nodes)}
        for i, node in enumerate(self.nodes):
            for delta in self.directions:
                nb = tuple((node[d] + delta[d]) % L for d in range(4))
                j = self.node_index[nb]
                self.neighbours[i].append(j)
                edge = (min(i, j), max(i, j))
                if edge not in edge_set and i != j:
                    edge_set.add(edge)
                    self.edges.append(edge)
        # Sublattice: (a+b+c+d) mod 2 for bipartite; mod 3 for Z3
        self.sublattice_z3 = [(sum(n) % 3) for n in self.nodes]
        self.chirality = [0 if s == 0 else (+1 if s == 1 else -1)
                          for s in self.sublattice_z3]

# ============================================================================
# 4-SPINOR GEOMETRIC ASSIGNMENT
# ============================================================================
def assign_spinors_4d(torus):
    """
    Assign 4-component (C^4) Hopf-paired spinors geometrically.

    The 4-spinor decomposes as upper (u[:2]) and lower (u[2:]) 2-spinors.
    Upper encodes position in the 2D Eisenstein base.
    Lower encodes the 3D/4D extension (cube/tesseract level).
    The cross-coupling between them IS the dimensional crossing.
    """
    N = torus.num_nodes
    L = torus.L
    u = np.zeros((N, DIM), dtype=complex)
    v = np.zeros((N, DIM), dtype=complex)

    for i, (a, b, c, d) in enumerate(torus.nodes):
        # Phase from lattice position (Coxeter encoding)
        # Use all 4 coordinates: theta encodes 2D base, phi encodes 4D extension
        theta_base = np.pi * (a - b) / 6.0  # Eisenstein-like base phase
        theta_ext = np.pi * (c - d) / 6.0   # Extension phase

        # Radial coordinate in 4D
        r_base = np.sqrt(a**2 + b**2) / (L + 1e-10)
        r_ext = np.sqrt(c**2 + d**2) / (L + 1e-10)
        r_base = min(r_base, 1.0)
        r_ext = min(r_ext, 1.0)

        # Upper 2-spinor: encodes base position
        phase_base = np.exp(1j * theta_base)
        u_upper = phase_base * np.array([
            np.cos(np.pi * r_base / 2),
            1j * np.sin(np.pi * r_base / 2)
        ], dtype=complex)

        # Lower 2-spinor: encodes extension
        phase_ext = np.exp(1j * theta_ext)
        u_lower = phase_ext * np.array([
            np.cos(np.pi * r_ext / 2),
            1j * np.sin(np.pi * r_ext / 2)
        ], dtype=complex)

        u_i = np.concatenate([u_upper, u_lower])
        u_i /= np.linalg.norm(u_i)

        # SU(4) Hopf antipode: v from u
        # For C^4, the antipodal map is: v_k = (-1)^k * conj(u_{DIM-1-k})
        v_i = np.zeros(DIM, dtype=complex)
        for k in range(DIM):
            v_i[k] = (-1)**k * np.conj(u_i[DIM - 1 - k])
        v_i /= np.linalg.norm(v_i)

        u[i] = u_i
        v[i] = v_i

    return u, v

# ============================================================================
# BUILD 4D OPERATOR M
# ============================================================================
def build_M_4d(torus, u, v, cross_strength=0.3):
    """
    Build the merkabit operator on the 4D hypercubic torus.

    Coupling = decay * Peierls * spinor_overlap * cross_factor

    The cross_factor weights contributions from upper-lower mixing,
    which is the dimensional crossing term.
    """
    N = torus.num_nodes
    L = torus.L
    M = np.zeros((N, N), dtype=complex)
    decay = np.exp(-1.0 / xi)

    for (i, j) in torus.edges:
        ni, nj = torus.nodes[i], torus.nodes[j]

        # Displacement vector (with PBC wrapping)
        delta = []
        for d in range(4):
            dd = nj[d] - ni[d]
            if dd > L // 2: dd -= L
            if dd < -(L // 2): dd += L
            delta.append(dd)

        # Peierls phase: generalise the 2D Landau gauge to 4D
        # A_ij = Phi * sum over pairs (mu, nu) with mu < nu
        A_ij = 0.0
        for mu in range(4):
            for nu in range(mu + 1, 4):
                A_ij += Phi * (2 * ni[mu] + delta[mu]) / 2.0 * delta[nu]
        peierls = np.exp(2j * np.pi * A_ij)

        # Full 4-spinor overlap: u_i^dag v_j
        overlap_full = np.vdot(u[i], v[j])

        # Also compute cross-sector overlap (upper_i with lower_j and vice versa)
        cross_ul = np.vdot(u[i][:2], v[j][2:])
        cross_lu = np.vdot(u[i][2:], v[j][:2])
        cross_overlap = (cross_ul + cross_lu) * cross_strength

        coupling = decay * peierls * (overlap_full + cross_overlap)
        M[i, j] = coupling
        M[j, i] = np.conj(coupling)

    # Hermitise
    M = (M + M.conj().T) / 2.0
    return M

# ============================================================================
# TRANSFER MATRIX GAP COMPUTATION
# ============================================================================
def compute_transfer_gap(M_real):
    """Compute Delta = -log(lam2/lam1) from T = expm(-M)."""
    T = sla.expm(-M_real)
    eigs_T = np.sort(np.linalg.eigvalsh(T))[::-1]
    lam1, lam2 = eigs_T[0], eigs_T[1]
    if lam1 > 0 and lam2 > 0:
        delta = -np.log(lam2 / lam1)
    else:
        delta = float('inf')
    return lam1, lam2, delta, eigs_T

# ============================================================================
# MAIN COMPUTATION
# ============================================================================
print("=" * 70)
print("YANG-MILLS MASS GAP -- 4D TRANSFER MATRIX")
print("Hypercubic (tesseract) torus with 4-spinor Hopf pairs")
print("=" * 70)
print(f"  dim = 4, spinor_dim = {DIM}")
print(f"  xi = {xi}, Phi = {Phi}, h(E6) = {h_E6}")

# L values: keep small because N = L^4 grows fast
# L=3: N=81, L=4: N=256, L=5: N=625, L=6: N=1296, L=7: N=2401
lattice_sizes = [3, 4, 5, 6, 7]

# Try to extend
extended = [8]  # N=4096

# ---- STAGE 1: Raw transfer matrix gap ----
print("\n" + "=" * 70)
print("STAGE 1: Transfer matrix gap Delta = -log(lam2/lam1)")
print("  T = exp(-M_4D) on hypercubic torus")
print("=" * 70)

cross_strengths = [0.0, 0.3, 0.5]

for cross in cross_strengths:
    print(f"\n  Cross-coupling strength = {cross}")
    print(f"  {'L':>4} {'N=L^4':>7} {'lam1':>14} {'lam2':>14} {'Delta':>12} {'R(L)':>10} {'Time':>7}")
    print("  " + "-" * 70)

    gaps = {}
    radii = {}

    for L in lattice_sizes:
        t0 = time.time()
        N = L**4
        torus = HypercubicTorus4D(L)
        u_sp, v_sp = assign_spinors_4d(torus)
        M = build_M_4d(torus, u_sp, v_sp, cross_strength=cross)
        M_real = np.real(M)

        # Spectral radius
        eigs_M = np.linalg.eigvalsh(M_real)
        R_L = np.max(np.abs(eigs_M))
        radii[L] = R_L

        # Transfer matrix gap
        lam1, lam2, delta, _ = compute_transfer_gap(M_real)
        gaps[L] = delta
        dt = time.time() - t0

        print(f"  {L:>4} {N:>7} {lam1:>14.8f} {lam2:>14.8f} {delta:>12.8f} {R_L:>10.6f} {dt:>6.1f}s")

    # Try extended sizes
    for L in extended:
        N = L**4
        if N > 5000:
            print(f"  {L:>4} {N:>7} -- skipping (N={N} too large for dense expm)")
            continue
        try:
            t0 = time.time()
            torus = HypercubicTorus4D(L)
            u_sp, v_sp = assign_spinors_4d(torus)
            M = build_M_4d(torus, u_sp, v_sp, cross_strength=cross)
            M_real = np.real(M)
            eigs_M = np.linalg.eigvalsh(M_real)
            R_L = np.max(np.abs(eigs_M))
            radii[L] = R_L
            lam1, lam2, delta, _ = compute_transfer_gap(M_real)
            gaps[L] = delta
            dt = time.time() - t0
            print(f"  {L:>4} {N:>7} {lam1:>14.8f} {lam2:>14.8f} {delta:>12.8f} {R_L:>10.6f} {dt:>6.1f}s")
        except Exception as e:
            print(f"  {L:>4} {N:>7} -- ERROR: {e}")

    # Finite-size scaling
    Ls = np.array(sorted(gaps.keys()))
    deltas = np.array([gaps[L] for L in Ls])
    valid = np.isfinite(deltas) & (deltas > 0)

    if valid.sum() >= 3:
        inv_L = 1.0 / Ls[valid]
        coeffs = np.polyfit(inv_L, deltas[valid], 1)
        Delta_inf = coeffs[1]

        log_L = np.log(Ls[valid])
        log_d = np.log(deltas[valid])
        slope, _ = np.polyfit(log_L, log_d, 1)

        print(f"\n  Finite-size scaling (cross={cross}):")
        print(f"    Delta_inf = {Delta_inf:.8f}")
        print(f"    Power law: Delta ~ L^{slope:.4f}")

        # Delta * N = Delta * L^4
        print(f"\n    Delta * N convergence:")
        for L in Ls:
            N = L**4
            dN = gaps[L] * N
            print(f"      L={L}: Delta*N = {dN:.4f}")

        # Candidate matches
        name, diff = best_match(Delta_inf)
        print(f"\n    Best architectural match: {name} (diff = {diff:.6f})")

        # Coxeter-normalised: Delta * h(E6)
        Delta_coxeter = Delta_inf * h_E6
        print(f"    Delta_inf * h(E6) = {Delta_coxeter:.8f}")
        name_c, diff_c = best_match(Delta_coxeter)
        print(f"    Coxeter-normalised match: {name_c} (diff = {diff_c:.6f})")

# ---- STAGE 2: Spectral-radius-normalised gap ----
print("\n" + "=" * 70)
print("STAGE 2: Normalised operator M/R(L)")
print("=" * 70)

cross = 0.3  # Use the architectural cross-coupling
print(f"  Cross-coupling = {cross}")
print(f"  {'L':>4} {'N':>7} {'Delta_raw':>12} {'R(L)':>10} {'Delta_norm':>12} {'Delta*N':>10} {'D_n*N':>10}")
print("  " + "-" * 65)

gaps_raw = {}
gaps_norm = {}

for L in lattice_sizes:
    N = L**4
    torus = HypercubicTorus4D(L)
    u_sp, v_sp = assign_spinors_4d(torus)
    M = build_M_4d(torus, u_sp, v_sp, cross_strength=cross)
    M_real = np.real(M)

    eigs_M = np.linalg.eigvalsh(M_real)
    R_L = np.max(np.abs(eigs_M))

    # Raw gap
    _, _, delta_raw, _ = compute_transfer_gap(M_real)
    gaps_raw[L] = delta_raw

    # Normalised: M / R(L)
    M_norm = M_real / R_L
    _, _, delta_norm, _ = compute_transfer_gap(M_norm)
    gaps_norm[L] = delta_norm

    print(f"  {L:>4} {N:>7} {delta_raw:>12.8f} {R_L:>10.6f} {delta_norm:>12.8f} "
          f"{delta_raw*N:>10.4f} {delta_norm*N:>10.4f}")

# Extrapolate both
for label, gaps_dict in [("Raw", gaps_raw), ("Normalised", gaps_norm)]:
    Ls = np.array(sorted(gaps_dict.keys()))
    deltas = np.array([gaps_dict[L] for L in Ls])
    valid = np.isfinite(deltas) & (deltas > 0)
    if valid.sum() >= 3:
        inv_L = 1.0 / Ls[valid]
        coeffs = np.polyfit(inv_L, deltas[valid], 1)
        Delta_inf = coeffs[1]
        log_L = np.log(Ls[valid])
        log_d = np.log(deltas[valid])
        slope, _ = np.polyfit(log_L, log_d, 1)
        print(f"\n  {label}: Delta_inf = {Delta_inf:.8f}, power law ~ L^{slope:.4f}")
        print(f"    Delta_inf * h(E6) = {Delta_inf * h_E6:.8f}")
        name, diff = best_match(Delta_inf)
        print(f"    Match: {name} (diff = {diff:.6f})")
        name_c, diff_c = best_match(Delta_inf * h_E6)
        print(f"    Coxeter match: {name_c} (diff = {diff_c:.6f})")

# ---- STAGE 3: Spectrum structure ----
print("\n" + "=" * 70)
print("STAGE 3: Spectrum structure of M_4D at L=5")
print("=" * 70)

L_analysis = 5
torus = HypercubicTorus4D(L_analysis)
u_sp, v_sp = assign_spinors_4d(torus)
M = build_M_4d(torus, u_sp, v_sp, cross_strength=0.3)
M_real = np.real(M)
eigs = np.linalg.eigvalsh(M_real)

abs_eigs = np.abs(eigs)
pos_eigs = eigs[eigs > 1e-10]
neg_eigs = eigs[eigs < -1e-10]
near_zero = np.sum(abs_eigs < 1e-6)

print(f"  N = {L_analysis**4}")
print(f"  Eigenvalue count: {len(eigs)}")
print(f"  Positive: {len(pos_eigs)}")
print(f"  Negative: {len(neg_eigs)}")
print(f"  Near zero (|lam|<1e-6): {near_zero}")
print(f"  Spectral radius R = {np.max(abs_eigs):.8f}")
print(f"  Min positive: {np.min(pos_eigs):.8f}" if len(pos_eigs) > 0 else "  No positive eigs")
print(f"  Max negative: {np.max(neg_eigs):.8f}" if len(neg_eigs) > 0 else "  No negative eigs")

# Eigenvalue density near zero
print(f"\n  Eigenvalue density near zero:")
for threshold_val in [0.01, 0.05, 0.1, 0.2]:
    count = np.sum(abs_eigs < threshold_val)
    print(f"    |lam| < {threshold_val}: {count} ({count/len(eigs)*100:.1f}%)")

# Top/bottom 10 eigenvalues
print(f"\n  Top 10 eigenvalues: {np.sort(eigs)[-10:][::-1]}")
print(f"  Bottom 10 eigenvalues: {np.sort(eigs)[:10]}")

# ---- STAGE 4: Pure 4D cube operator (no Eisenstein base) ----
print("\n" + "=" * 70)
print("STAGE 4: Pure 3D cube torus (the actual cube level)")
print("  This is the standing wave level where mass lives")
print("=" * 70)

class CubicTorus3D:
    """3D cubic torus with side L. N = L^3."""
    def __init__(self, L):
        self.L = L; self.ndim = 3; self.num_nodes = L**3
        self.nodes = []; self.node_index = {}
        idx = 0
        for a in range(L):
            for b in range(L):
                for c in range(L):
                    self.nodes.append((a, b, c))
                    self.node_index[(a, b, c)] = idx
                    idx += 1
        self.directions = []
        for dim in range(3):
            for sign in [+1, -1]:
                delta = [0, 0, 0]; delta[dim] = sign
                self.directions.append(tuple(delta))
        self.edges = []; edge_set = set()
        self.neighbours = {i: [] for i in range(self.num_nodes)}
        for i, node in enumerate(self.nodes):
            for delta in self.directions:
                nb = tuple((node[d] + delta[d]) % L for d in range(3))
                j = self.node_index[nb]
                self.neighbours[i].append(j)
                edge = (min(i, j), max(i, j))
                if edge not in edge_set and i != j:
                    edge_set.add(edge)
                    self.edges.append(edge)

def assign_spinors_3d_cube(torus):
    """4-spinor assignment on 3D cube. Upper=base, Lower=height."""
    N = torus.num_nodes; L = torus.L
    u = np.zeros((N, DIM), dtype=complex)
    v = np.zeros((N, DIM), dtype=complex)
    for i, (a, b, c) in enumerate(torus.nodes):
        theta_ab = np.pi * (a - b) / 6.0
        r_ab = np.sqrt(a**2 + b**2) / (L + 1e-10)
        r_ab = min(r_ab, 1.0)
        r_c = c / (L + 1e-10)
        phase = np.exp(1j * theta_ab)
        u_upper = phase * np.array([np.cos(np.pi*r_ab/2), 1j*np.sin(np.pi*r_ab/2)])
        u_lower = np.exp(1j * np.pi * c / 6.0) * np.array([
            np.cos(np.pi*r_c/2), 1j*np.sin(np.pi*r_c/2)])
        u_i = np.concatenate([u_upper, u_lower])
        u_i /= np.linalg.norm(u_i)
        v_i = np.zeros(DIM, dtype=complex)
        for k in range(DIM):
            v_i[k] = (-1)**k * np.conj(u_i[DIM-1-k])
        v_i /= np.linalg.norm(v_i)
        u[i] = u_i; v[i] = v_i
    return u, v

def build_M_3d(torus, u, v, cross_strength=0.3):
    N = torus.num_nodes; L = torus.L
    M = np.zeros((N, N), dtype=complex)
    decay = np.exp(-1.0 / xi)
    for (i, j) in torus.edges:
        ni, nj = torus.nodes[i], torus.nodes[j]
        delta = []
        for d in range(3):
            dd = nj[d] - ni[d]
            if dd > L//2: dd -= L
            if dd < -(L//2): dd += L
            delta.append(dd)
        A_ij = 0.0
        for mu in range(3):
            for nu in range(mu+1, 3):
                A_ij += Phi * (2*ni[mu] + delta[mu]) / 2.0 * delta[nu]
        peierls = np.exp(2j * np.pi * A_ij)
        overlap = np.vdot(u[i], v[j])
        cross_ul = np.vdot(u[i][:2], v[j][2:])
        cross_lu = np.vdot(u[i][2:], v[j][:2])
        cross_ov = (cross_ul + cross_lu) * cross_strength
        coupling = decay * peierls * (overlap + cross_ov)
        M[i, j] = coupling; M[j, i] = np.conj(coupling)
    M = (M + M.conj().T) / 2.0
    return M

# 3D cube sizes: L=3->27, L=4->64, L=5->125, L=6->216, L=7->343,
#                L=8->512, L=9->729, L=10->1000, L=12->1728
cube_sizes = [3, 4, 5, 6, 7, 8, 9, 10, 12]

print(f"\n  3D cubic torus with 4-spinor Hopf pairs, cross={0.3}")
print(f"  {'L':>4} {'N=L^3':>7} {'lam1':>14} {'lam2':>14} {'Delta':>12} {'R(L)':>10} {'Time':>7}")
print("  " + "-" * 70)

gaps_3d = {}
radii_3d = {}

for L in cube_sizes:
    N = L**3
    t0 = time.time()
    try:
        torus = CubicTorus3D(L)
        u_sp, v_sp = assign_spinors_3d_cube(torus)
        M = build_M_3d(torus, u_sp, v_sp, cross_strength=0.3)
        M_real = np.real(M)
        eigs_M = np.linalg.eigvalsh(M_real)
        R_L = np.max(np.abs(eigs_M))
        radii_3d[L] = R_L
        lam1, lam2, delta, _ = compute_transfer_gap(M_real)
        gaps_3d[L] = delta
        dt = time.time() - t0
        print(f"  {L:>4} {N:>7} {lam1:>14.8f} {lam2:>14.8f} {delta:>12.8f} {R_L:>10.6f} {dt:>6.1f}s")
    except Exception as e:
        print(f"  {L:>4} {N:>7} -- ERROR: {e}")
        break

# Finite-size scaling for 3D
Ls_3d = np.array(sorted(gaps_3d.keys()))
deltas_3d = np.array([gaps_3d[L] for L in Ls_3d])
valid = np.isfinite(deltas_3d) & (deltas_3d > 0)

if valid.sum() >= 3:
    inv_L = 1.0 / Ls_3d[valid]
    coeffs = np.polyfit(inv_L, deltas_3d[valid], 1)
    Delta_inf_3d = coeffs[1]
    log_L = np.log(Ls_3d[valid])
    log_d = np.log(deltas_3d[valid])
    slope_3d, _ = np.polyfit(log_L, log_d, 1)

    print(f"\n  3D Cube finite-size scaling:")
    print(f"    Delta_inf = {Delta_inf_3d:.8f}")
    print(f"    Power law: Delta ~ L^{slope_3d:.4f}")
    print(f"    Delta_inf * h(E6) = {Delta_inf_3d * h_E6:.8f}")

    name, diff = best_match(Delta_inf_3d)
    print(f"    Match: {name} (diff = {diff:.6f})")
    name_c, diff_c = best_match(Delta_inf_3d * h_E6)
    print(f"    Coxeter match: {name_c} (diff = {diff_c:.6f})")

    # Delta * L^3
    print(f"\n    Delta * N convergence:")
    for L in Ls_3d:
        N = L**3
        dN = gaps_3d[L] * N
        print(f"      L={L}: Delta*L^3 = {dN:.4f}, /56 = {dN/56:.4f}, /168 = {dN/168:.6f}")

# ---- VERDICT ----
print("\n" + "=" * 70)
print("VERDICT: 4D/3D Transfer Matrix Mass Gap")
print("=" * 70)

print(f"""
  The mass gap is tested on THREE lattice geometries:
  1. 2D Eisenstein torus (Paper 9 original) -- gap ~ L^(-1), EXTENSIVE
  2. 4D Hypercubic torus (tesseract level)
  3. 3D Cubic torus (cube attractor level)

  If the mass gap is a 3D/4D phenomenon, the 3D or 4D gap should
  converge to a NONZERO value while the 2D gap closes.
""")

# Print comparison
if 'Delta_inf_3d' in dir() and np.isfinite(Delta_inf_3d):
    print(f"  3D Cube gap (Delta_inf):        {Delta_inf_3d:.8f}")
    print(f"  3D Cube gap * h(E6):            {Delta_inf_3d * h_E6:.8f}")
    print(f"  3D Cube scaling exponent:        L^{slope_3d:.4f}")

    if Delta_inf_3d > 0.01:
        print(f"\n  MASS GAP FOUND in 3D cube level")
        name, diff = best_match(Delta_inf_3d)
        print(f"  Best match: {name} (diff = {diff:.6f})")
    elif slope_3d > -1.5:
        print(f"\n  Gap closing SLOWLY -- may persist at larger L")
    else:
        print(f"\n  Gap closing -- no mass gap at this operator level")

# Save
result_file = "C:/Users/selin/merkabit_results/yang_mills/yang_mills_4d_results.txt"
with open(result_file, 'w') as f:
    f.write("YANG-MILLS 4D TRANSFER MATRIX RESULTS\n")
    f.write(f"Date: {time.strftime('%Y-%m-%d %H:%M:%S')}\n\n")
    if 'Delta_inf_3d' in dir():
        f.write(f"3D Cube Delta_inf = {Delta_inf_3d:.10f}\n")
        f.write(f"3D Cube slope = {slope_3d:.4f}\n")
    for L in sorted(gaps_3d.keys()):
        f.write(f"3D L={L}: Delta = {gaps_3d[L]:.10f}\n")
    for L in sorted(gaps_raw.keys()):
        f.write(f"Stage2 raw L={L}: Delta = {gaps_raw[L]:.10f}\n")

print(f"\n  Results saved to: {result_file}")
print("=" * 70)
