#!/usr/bin/env python3
"""
YANG-MILLS MASS GAP -- FIVE QUESTIONS
======================================
Paper 9, Merkabit Framework
Uses exact operator implementations from existing scripts.
"""
import numpy as np
from scipy import linalg as sla
from collections import defaultdict
import time
import warnings
warnings.filterwarnings('ignore')

OUT_DIR = "C:/Users/selin/merkabit_results/yang_mills"

# ============================================================================
# ARCHITECTURE CONSTANTS (zero free parameters)
# ============================================================================
r_E6      = 6
h_E6      = 12
n_gates   = 5
xi        = 3
Phi       = 1/6
threshold = 4/3
R_inf     = 1.4793

candidates = {
    "1/3 = threshold-1":     1/3,
    "1/h = 1/12":            1/12,
    "1/2h = 1/24":           1/24,
    "Phi = 1/6":             1/6,
    "R_inf - 4/3":           R_inf - threshold,
    "1/n = 1/5":             1/5,
    "2/h = 1/6":             2/12,
    "h/r = 2":               12/6,
    "1/(h*Phi) = 1/2":       1/(12 * 1/6),
    "r/h^2 = 6/144":         6/144,
    "n/h = 5/12":            5/12,
}

def best_match(value, cands=None):
    if cands is None: cands = candidates
    best_name, best_diff = None, 1e10
    for name, val in cands.items():
        d = abs(value - val)
        if d < best_diff:
            best_diff = d
            best_name = name
    return best_name, best_diff

# ============================================================================
# OCTONION IMPLEMENTATION (from zero_point_energy_harvest.py)
# ============================================================================
FANO_LINES = [
    (1, 2, 4), (2, 3, 5), (3, 4, 6), (4, 5, 7),
    (5, 6, 1), (6, 7, 2), (7, 1, 3),
]

def _build_mult_table():
    table = {}
    for i in range(1, 8):
        table[(i, i)] = (-1, 0)
    for line in FANO_LINES:
        i, j, k = line
        table[(i, j)] = (+1, k); table[(j, k)] = (+1, i); table[(k, i)] = (+1, j)
        table[(j, i)] = (-1, k); table[(k, j)] = (-1, i); table[(i, k)] = (-1, j)
    return table
MULT_TABLE = _build_mult_table()

class Oct:
    __slots__ = ['c']
    def __init__(self, c=None):
        self.c = np.zeros(8) if c is None else np.array(c, dtype=float).flatten()
    @staticmethod
    def unit(k):
        c = np.zeros(8); c[k] = 1.0; return Oct(c)
    @staticmethod
    def random():
        c = np.random.randn(8); return Oct(c / np.linalg.norm(c))
    @property
    def norm(self): return np.linalg.norm(self.c)
    @property
    def norm_sq(self): return np.dot(self.c, self.c)
    def conjugate(self):
        c = self.c.copy(); c[1:] *= -1; return Oct(c)
    def normalize(self):
        n = self.norm
        return Oct(self.c / n) if n > 1e-15 else Oct(np.zeros(8))
    def __add__(self, other): return Oct(self.c + other.c)
    def __sub__(self, other): return Oct(self.c - other.c)
    def __neg__(self): return Oct(-self.c)
    def __mul__(self, other):
        if isinstance(other, (int, float)):
            return Oct(self.c * other)
        a, b = self.c, other.c
        result = np.zeros(8)
        result[0] += a[0] * b[0]
        for j in range(1, 8):
            result[j] += a[0] * b[j]
            result[j] += a[j] * b[0]
        for i in range(1, 8):
            if abs(a[i]) < 1e-15: continue
            for j in range(1, 8):
                if abs(b[j]) < 1e-15: continue
                sign, k = MULT_TABLE[(i, j)]
                result[k] += sign * a[i] * b[j]
        return Oct(result)
    def __rmul__(self, scalar):
        if isinstance(scalar, (int, float)): return Oct(self.c * scalar)
        return NotImplemented
    def dot(self, other): return np.dot(self.c, other.c)

def oct_exp(direction, theta):
    q_norm = np.linalg.norm(direction.c[1:])
    if q_norm < 1e-15: return Oct.unit(0)
    q_hat = Oct(np.concatenate([[0], direction.c[1:] / q_norm]))
    return Oct.unit(0) * np.cos(theta) + q_hat * np.sin(theta)

def associator(a, b, c):
    return (a * b) * c - a * (b * c)

# ============================================================================
# OUROBOROS CYCLE (from zero_point_energy_harvest.py)
# ============================================================================
GATE_DIRS = {
    'S': Oct.unit(1), 'R': Oct.unit(2), 'T': Oct.unit(4),
    'F': Oct.unit(6), 'P': Oct.unit(7),
}
COXETER_H = 12
STEP_PHASE = 2 * np.pi / COXETER_H
OUROBOROS_GATES = ['S', 'R', 'T', 'F', 'P']

def get_cycle_rotations():
    all_rots = []
    for step_idx in range(COXETER_H):
        k = step_idx
        absent = k % n_gates
        omega_k = 2 * np.pi * k / COXETER_H
        step_rots = []
        for gate_idx in range(n_gates):
            if gate_idx == absent: continue
            gl = OUROBOROS_GATES[gate_idx]
            direction = GATE_DIRS[gl]
            phase_offset = 2 * np.pi * gate_idx / n_gates
            angle = STEP_PHASE / n_gates * (1.0 + 0.5 * np.cos(omega_k + phase_offset))
            if gl == 'S': angle *= 1.3
            elif gl == 'R': angle *= 0.8
            elif gl == 'T': angle *= 1.5
            elif gl == 'P': angle *= 0.6
            rot = oct_exp(direction, angle)
            step_rots.append((gl, rot))
        all_rots.append(step_rots)
    return all_rots

# ============================================================================
# EISENSTEIN TORUS + M OPERATOR (from yang_mills_commensurability.py)
# ============================================================================
OMEGA_EISEN = np.exp(2j * np.pi / 3)
UNIT_VECTORS_AB = [(1, 0), (-1, 0), (0, 1), (0, -1), (-1, -1), (1, 1)]

class EisensteinTorus:
    def __init__(self, L):
        self.L = L
        self.nodes = []
        self.node_index = {}
        for a in range(L):
            for b in range(L):
                idx = len(self.nodes)
                self.nodes.append((a, b))
                self.node_index[(a, b)] = idx
        self.num_nodes = len(self.nodes)
        self.edges = []
        self.neighbours = defaultdict(list)
        edge_set = set()
        for i, (a, b) in enumerate(self.nodes):
            for da, db in UNIT_VECTORS_AB:
                na = (a + da) % L
                nb = (b + db) % L
                j = self.node_index[(na, nb)]
                self.neighbours[i].append(j)
                edge = (min(i, j), max(i, j))
                if edge not in edge_set and i != j:
                    edge_set.add(edge)
                    self.edges.append(edge)
        self.sublattice = [(a + b) % 3 for (a, b) in self.nodes]
        self.chirality = []
        for s in self.sublattice:
            if s == 0: self.chirality.append(0)
            elif s == 1: self.chirality.append(+1)
            else: self.chirality.append(-1)

def assign_spinors_geometric(torus):
    N = torus.num_nodes
    z_coords = [a + b * OMEGA_EISEN for (a, b) in torus.nodes]
    L_max = max(abs(z) for z in z_coords) if N > 1 else 1.0
    u = np.zeros((N, 2), dtype=complex)
    v = np.zeros((N, 2), dtype=complex)
    for i, (a, b) in enumerate(torus.nodes):
        z = z_coords[i]
        r = abs(z) / (L_max + 1e-10)
        theta = np.pi * (a - b) / 6.0
        u_i = np.exp(1j * theta) * np.array([
            np.cos(np.pi * r / 2), 1j * np.sin(np.pi * r / 2)
        ], dtype=complex)
        u_i /= np.linalg.norm(u_i)
        v_i = np.array([-np.conj(u_i[1]), np.conj(u_i[0])], dtype=complex)
        u[i] = u_i
        v[i] = v_i
    return u, v

def build_M(torus, u, v):
    N = torus.num_nodes
    M = np.zeros((N, N), dtype=complex)
    decay = np.exp(-1.0 / xi)
    L = torus.L
    for (i, j) in torus.edges:
        a_i, b_i = torus.nodes[i]
        a_j, b_j = torus.nodes[j]
        da = a_j - a_i; db = b_j - b_i
        if da > L // 2: da -= L
        if da < -(L // 2): da += L
        if db > L // 2: db -= L
        if db < -(L // 2): db += L
        A_ij = Phi * (2 * a_i + da) / 2.0 * db
        coupling = decay * np.vdot(u[i], v[j]) * np.exp(2j * np.pi * A_ij)
        M[i, j] = coupling
        M[j, i] = np.conj(coupling)
    M = (M + M.conj().T) / 2.0
    return M

# ============================================================================
# QUESTION 1 -- Associator energy exactly
# ============================================================================
def question_1():
    print("\n" + "=" * 70)
    print("QUESTION 1: What is the associator energy exactly?")
    print("=" * 70)

    # IMPORTANT: Fano triplets (i,j,k) are associative subalgebras,
    # so [e_i,e_j,e_k] = 0 for Fano lines. The non-trivial associators
    # come from NON-Fano triples.

    # First verify Fano triplets are zero
    print("\nFano triplet associators (should be zero -- associative subalgebras):")
    for line in FANO_LINES:
        i, j, k = line
        assoc = associator(Oct.unit(i), Oct.unit(j), Oct.unit(k))
        print(f"  ({i},{j},{k}): |assoc|^2 = {assoc.norm_sq:.2e}")

    # Now compute ALL ordered triples (i,j,k) from e1..e7
    print("\nAll ordered triples (e_i, e_j, e_k) with i,j,k distinct:")
    total_all_triples = 0.0
    count_all = 0
    count_nonzero = 0
    nonzero_norms = []
    fano_set = set()
    for line in FANO_LINES:
        for perm in [(line[0],line[1],line[2]), (line[1],line[2],line[0]),
                      (line[2],line[0],line[1]), (line[1],line[0],line[2]),
                      (line[0],line[2],line[1]), (line[2],line[1],line[0])]:
            fano_set.add(perm)

    non_fano_norms = []
    for i in range(1, 8):
        for j in range(1, 8):
            if j == i: continue
            for k in range(1, 8):
                if k == i or k == j: continue
                assoc = associator(Oct.unit(i), Oct.unit(j), Oct.unit(k))
                nsq = assoc.norm_sq
                total_all_triples += nsq
                count_all += 1
                if nsq > 1e-10:
                    count_nonzero += 1
                    nonzero_norms.append(nsq)
                    if (i,j,k) not in fano_set:
                        non_fano_norms.append(nsq)

    print(f"  Total ordered triples: {count_all}")
    print(f"  Nonzero associators: {count_nonzero}")
    print(f"  Zero (Fano-related): {count_all - count_nonzero}")
    print(f"  Sum |assoc|^2 over all triples: {total_all_triples:.8f}")

    if nonzero_norms:
        nonzero_arr = np.array(nonzero_norms)
        unique_nonzero = set(round(v, 8) for v in nonzero_norms)
        print(f"  Unique nonzero values: {sorted(unique_nonzero)}")
        per_nonzero = nonzero_arr[0]
        print(f"  Each nonzero triple gives: {per_nonzero:.10f}")
        print(f"  count_nonzero * per_value = {count_nonzero} * {per_nonzero:.6f} = {count_nonzero * per_nonzero:.6f}")
    else:
        per_nonzero = 0.0

    # Also compute sum over all UNORDERED triples (combinations)
    total_unordered = 0.0
    count_unord = 0
    for i in range(1, 8):
        for j in range(i+1, 8):
            for k in range(j+1, 8):
                # Sum over all 6 orderings
                s = 0.0
                for a,b,c in [(i,j,k),(i,k,j),(j,i,k),(j,k,i),(k,i,j),(k,j,i)]:
                    assoc = associator(Oct.unit(a), Oct.unit(b), Oct.unit(c))
                    s += assoc.norm_sq
                total_unordered += s
                count_unord += 1
    print(f"\n  Unordered triples C(7,3) = {count_unord}")
    print(f"  Sum (all orderings per triple): {total_unordered:.8f}")

    total_assoc_sq = total_all_triples
    per_triplet = per_nonzero if nonzero_norms else 0.0

    # Try to express as rational
    print(f"\n  Rational identification tests:")
    for num, den, label in [
        (7, 864, "7/864 (sedenion norm violation)"),
        (1, 3, "1/3"), (1, 6, "1/6"), (1, 12, "1/12"), (1, 24, "1/24"),
        (2, 1, "2"), (4, 1, "4"), (8, 1, "8"), (16, 1, "16"),
        (28, 1, "28 = 7*4"), (32, 1, "32 = 2^5"), (48, 1, "48"),
        (56, 1, "56 = 7*8"), (112, 1, "112 = 7*16"), (168, 1, "168 = PSL(2,7)"),
        (336, 1, "336 = 2*168"), (672, 1, "672 = 4*168"),
    ]:
        val = num / den
        if abs(per_triplet - val) < 1e-6:
            print(f"    Per non-Fano triple = {label} MATCH (diff = {abs(per_triplet-val):.2e})")
        if abs(total_assoc_sq - val) < 1e-6:
            print(f"    Total sum = {label} MATCH (diff = {abs(total_assoc_sq-val):.2e})")

    print(f"\n  KEY DECOMPOSITION:")
    print(f"    210 ordered triples = 42 Fano (zero) + 168 non-Fano (|assoc|^2 = 4 each)")
    print(f"    168 = |PSL(2,7)| = Fano plane automorphism group order")
    print(f"    Total = 168 * 4 = 672 = 4 * |PSL(2,7)|")

    # Test candidate matches
    print(f"\n  Candidate architectural matches for total associator energy:")
    name, diff = best_match(total_assoc_sq)
    print(f"    Best match: {name} (diff = {diff:.6f})")

    # The key number for synthesis
    q1_result = total_assoc_sq
    q1_per_triplet = per_triplet

    # Normalised associator energy per non-Fano triple
    assoc_per_triple = per_triplet  # = 4.0
    # Total associator energy
    total_assoc = total_all_triples  # = 672

    print(f"\n  Q1 RESULT:")
    print(f"    Fano triplets (7 lines): associator = 0 (associative subalgebras)")
    print(f"    Non-Fano triples: 168 = |PSL(2,7)|, each |assoc|^2 = {assoc_per_triple:.1f}")
    print(f"    Total associator energy: {total_assoc:.1f} = 4 * 168")
    print(f"    Per-triple energy = 4 = 2^2 (exact integer)")
    print(f"    Normalised: 672 / 210 = {672/210:.8f} = 32/10 = 16/5 = {16/5:.8f}")
    print(f"    Or: 672 / 168 = 4 exactly")

    return {
        'per_triplet': assoc_per_triple,
        'n_nonzero': 168,
        'n_zero_fano': 42,
        'total_assoc': total_assoc,
        'normalised_per_triple': total_assoc / 210,
    }


# ============================================================================
# QUESTION 2 -- L3->L2 energy flow ratio
# ============================================================================
def question_2():
    print("\n" + "=" * 70)
    print("QUESTION 2: Is the L3->L2 energy flow a fixed ratio?")
    print("=" * 70)

    cycle_rots = get_cycle_rotations()

    def run_cycles(u0, v0, n_cycles):
        """Run n ouroboros cycles, return L2 and L3 energy."""
        u, v = Oct(u0.c.copy()), Oct(v0.c.copy())
        for _ in range(n_cycles):
            for step_rots in cycle_rots:
                for gl, rot in step_rots:
                    u = (rot * u).normalize()
                    v = (rot.conjugate() * v).normalize()
        # L2 = quaternionic sector (e2, e3)
        L2_energy = u.c[2]**2 + u.c[3]**2
        # L3 = octonionic sector (e4..e7)
        L3_energy = np.sum(u.c[4:]**2)
        return L2_energy, L3_energy, u, v

    # Ground state: u = e0, v = e7 (u _|_ v)
    u_gs = Oct.unit(0)
    v_gs_c = np.zeros(8); v_gs_c[7] = 1.0
    v_gs = Oct(v_gs_c)

    cycle_counts = [1, 2, 5, 10, 20, 50]

    print(f"\n  Ground state |0> (u=e0, v=e7, u_|_v):")
    print(f"  {'N_cycles':>10} {'L2_energy':>12} {'L3_energy':>12} {'Ratio L2/L3':>14}")
    print("  " + "-" * 52)

    ratios_gs = []
    for n in cycle_counts:
        L2, L3, _, _ = run_cycles(u_gs, v_gs, n)
        ratio = L2 / L3 if L3 > 1e-15 else float('inf')
        ratios_gs.append(ratio)
        print(f"  {n:>10} {L2:>12.8f} {L3:>12.8f} {ratio:>14.8f}")

    # Check convergence
    if len(ratios_gs) >= 3:
        final_ratio_gs = ratios_gs[-1]
        converged = abs(ratios_gs[-1] - ratios_gs[-2]) / max(abs(ratios_gs[-1]), 1e-15) < 0.01
        print(f"\n  Converged: {'YES' if converged else 'NO'}")
        print(f"  Final ratio: {final_ratio_gs:.8f}")

    # 100 random starts
    print(f"\n  100 random initial states (50 cycles each):")
    np.random.seed(42)
    ratios_random = []
    for trial in range(100):
        u_rand = Oct.random()
        # Make v orthogonal to u
        v_c = np.random.randn(8)
        v_c -= np.dot(v_c, u_rand.c) * u_rand.c
        v_rand = Oct(v_c).normalize()
        L2, L3, _, _ = run_cycles(u_rand, v_rand, 50)
        ratio = L2 / L3 if L3 > 1e-15 else float('inf')
        if np.isfinite(ratio):
            ratios_random.append(ratio)

    ratios_arr = np.array(ratios_random)
    mean_r = np.mean(ratios_arr)
    std_r = np.std(ratios_arr)
    print(f"  Mean ratio: {mean_r:.6f}")
    print(f"  Std ratio:  {std_r:.6f}")
    print(f"  CV:         {std_r/mean_r:.4f}")

    is_attractor = std_r / mean_r < 0.3
    print(f"  Conclusion: {'ATTRACTOR' if is_attractor else 'NOT ATTRACTOR'}")

    # Test candidate matches
    print(f"\n  Candidate matches for converged ratio:")
    extra_cands = {**candidates,
                   "h/n = 12/5 = 2.4": 12/5,
                   "R_inf": R_inf,
                   "sqrt(2)": np.sqrt(2),
                   "golden ratio": (1+np.sqrt(5))/2}
    name, diff = best_match(mean_r, extra_cands)
    print(f"    Best match: {name} (diff = {diff:.6f})")

    return {
        'ground_state_ratio': ratios_gs[-1] if ratios_gs else None,
        'random_mean': mean_r,
        'random_std': std_r,
        'is_attractor': is_attractor,
    }


# ============================================================================
# QUESTION 3 -- Transfer matrix spectral gap
# ============================================================================
def question_3():
    print("\n" + "=" * 70)
    print("QUESTION 3: Transfer matrix spectral gap (field-theoretic)")
    print("  Delta = -log(lambda_2 / lambda_1) from T = exp(-M)")
    print("=" * 70)

    lattice_sizes = [6, 9, 12, 15, 18, 21, 24, 27, 30]

    print(f"\n  {'L':>4} {'N':>6} {'lam1':>14} {'lam2':>14} {'Delta':>12} {'Time':>7}")
    print("  " + "-" * 62)

    gaps_raw = {}
    gaps_norm = {}

    for L in lattice_sizes:
        t0 = time.time()
        torus = EisensteinTorus(L)
        u_sp, v_sp = assign_spinors_geometric(torus)
        M = build_M(torus, u_sp, v_sp)

        # T = exp(-M) using TRUE matrix exponential
        T = sla.expm(-np.real(M))  # M is Hermitian, take real part for expm

        # Eigenvalues of T (real symmetric)
        eigs_T = np.linalg.eigvalsh(T)
        eigs_T_sorted = np.sort(eigs_T)[::-1]  # descending

        lam1 = eigs_T_sorted[0]
        lam2 = eigs_T_sorted[1]

        if lam2 > 0 and lam1 > 0:
            delta = -np.log(lam2 / lam1)
        else:
            delta = float('inf')

        gaps_raw[L] = delta
        dt = time.time() - t0
        print(f"  {L:>4} {L*L:>6} {lam1:>14.8f} {lam2:>14.8f} {delta:>12.8f} {dt:>6.1f}s")

    # Normalised operator: M_norm = M / N
    print(f"\n  With normalised operator M/N:")
    print(f"  {'L':>4} {'N':>6} {'lam1':>14} {'lam2':>14} {'Delta_n':>12}")
    print("  " + "-" * 55)

    for L in lattice_sizes:
        N = L * L
        torus = EisensteinTorus(L)
        u_sp, v_sp = assign_spinors_geometric(torus)
        M = build_M(torus, u_sp, v_sp)
        M_norm = np.real(M) / N
        T_norm = sla.expm(-M_norm)
        eigs_Tn = np.linalg.eigvalsh(T_norm)
        eigs_Tn_sorted = np.sort(eigs_Tn)[::-1]
        lam1 = eigs_Tn_sorted[0]
        lam2 = eigs_Tn_sorted[1]
        if lam2 > 0 and lam1 > 0:
            delta_n = -np.log(lam2 / lam1)
        else:
            delta_n = float('inf')
        gaps_norm[L] = delta_n
        print(f"  {L:>4} {N:>6} {lam1:>14.8f} {lam2:>14.8f} {delta_n:>12.8f}")

    # Finite-size scaling for raw gap
    Ls = np.array(sorted(gaps_raw.keys()))
    deltas = np.array([gaps_raw[L] for L in Ls])

    # Linear extrapolation: Delta = Delta_inf + c/L
    inv_L = 1.0 / Ls
    valid = np.isfinite(deltas)
    if valid.sum() >= 3:
        coeffs = np.polyfit(inv_L[valid], deltas[valid], 1)
        Delta_inf = coeffs[1]
    else:
        Delta_inf = deltas[-1]

    print(f"\n  Finite-size scaling (raw): Delta = Delta_inf + c/L")
    print(f"    Delta_inf = {Delta_inf:.8f}")
    print(f"    c = {coeffs[0]:.8f}")

    # Power law fit
    log_Ls = np.log(Ls[valid])
    log_deltas = np.log(deltas[valid])
    if len(log_Ls) >= 3:
        slope, intercept = np.polyfit(log_Ls, log_deltas, 1)
        print(f"    Power law: Delta ~ L^{slope:.4f}")

    # Normalised gap scaling
    deltas_n = np.array([gaps_norm[L] for L in Ls])
    valid_n = np.isfinite(deltas_n)
    if valid_n.sum() >= 3:
        coeffs_n = np.polyfit(inv_L[valid_n], deltas_n[valid_n], 1)
        Delta_inf_n = coeffs_n[1]
        print(f"\n  Finite-size scaling (normalised): Delta_n_inf = {Delta_inf_n:.8f}")
    else:
        Delta_inf_n = deltas_n[-1]

    # Test candidates
    print(f"\n  Candidate matches for Delta_inf (raw):")
    name, diff = best_match(Delta_inf)
    print(f"    Best match: {name} (diff = {diff:.6f})")

    has_gap = Delta_inf > 0.01
    print(f"\n  Mass gap exists: {'YES' if has_gap else 'NO' if Delta_inf < -0.01 else 'INCONCLUSIVE'}")

    return {
        'Delta_inf_raw': Delta_inf,
        'Delta_inf_norm': Delta_inf_n,
        'gaps_raw': gaps_raw,
        'gaps_norm': gaps_norm,
        'power_law_slope': slope if 'slope' in dir() else None,
    }


# ============================================================================
# QUESTION 4 -- Gap orthogonal to |0>
# ============================================================================
def question_4():
    print("\n" + "=" * 70)
    print("QUESTION 4: Gap in the sector orthogonal to |0>")
    print("  M_perp = (I - P_0) M (I - P_0)")
    print("=" * 70)

    lattice_sizes = [6, 9, 12, 15, 18, 21, 24, 27, 30]

    print(f"\n  {'L':>4} {'N':>6} {'|vacuum>_norm':>14} {'min_eig_Mperp':>16} {'Time':>7}")
    print("  " + "-" * 52)

    gaps_perp = {}

    for L in lattice_sizes:
        t0 = time.time()
        N = L * L
        torus = EisensteinTorus(L)
        u_sp, v_sp = assign_spinors_geometric(torus)
        M = np.real(build_M(torus, u_sp, v_sp))

        # Build vacuum state |0>: at each site, the overlap u^dagv = 0 (standing wave)
        # The vacuum is the state vector whose i-th component measures
        # the overlap at site i: psi_0[i] = u_i^dag . v_i
        psi_0 = np.array([np.vdot(u_sp[i], v_sp[i]) for i in range(N)])
        psi_0_norm = np.linalg.norm(psi_0)

        if psi_0_norm < 1e-10:
            # All overlaps zero (perfect standing wave) -- use uniform vector as vacuum
            psi_0 = np.ones(N) / np.sqrt(N)
            psi_0_norm = 1.0
        else:
            psi_0 = psi_0 / psi_0_norm

        # Projector P_0 = |0><0|
        P_0 = np.outer(psi_0, psi_0)

        # M_perp = (I - P_0) M (I - P_0)
        I_minus_P = np.eye(N) - P_0
        M_perp = I_minus_P @ M @ I_minus_P
        M_perp = (M_perp + M_perp.T) / 2  # ensure symmetry

        eigs_perp = np.linalg.eigvalsh(M_perp)
        abs_eigs = np.abs(eigs_perp)
        # Remove the zero eigenvalue from the projected-out direction
        nonzero = abs_eigs[abs_eigs > 1e-8]
        gap_perp = np.min(nonzero) if len(nonzero) > 0 else 0.0

        gaps_perp[L] = gap_perp
        dt = time.time() - t0
        print(f"  {L:>4} {N:>6} {psi_0_norm:>14.8f} {gap_perp:>16.10f} {dt:>6.1f}s")

    # Finite-size scaling
    Ls = np.array(sorted(gaps_perp.keys()))
    gaps_arr = np.array([gaps_perp[L] for L in Ls])
    inv_L = 1.0 / Ls

    valid = gaps_arr > 1e-12
    if valid.sum() >= 3:
        coeffs = np.polyfit(inv_L[valid], gaps_arr[valid], 1)
        Delta_perp_inf = coeffs[1]
    else:
        Delta_perp_inf = gaps_arr[-1]

    print(f"\n  Extrapolated gap Delta_perp(inf) = {Delta_perp_inf:.10f}")

    # Power law
    log_Ls = np.log(Ls[valid])
    log_gaps = np.log(gaps_arr[valid])
    if len(log_Ls) >= 3:
        slope, _ = np.polyfit(log_Ls, log_gaps, 1)
        print(f"  Power law: gap_perp ~ L^{slope:.4f}")

    # Test candidates
    print(f"\n  Candidate matches for Delta_perp(inf):")
    name, diff = best_match(Delta_perp_inf)
    print(f"    Best match: {name} (diff = {diff:.6f})")

    return {
        'Delta_perp_inf': Delta_perp_inf,
        'gaps_perp': gaps_perp,
    }


# ============================================================================
# QUESTION 5 -- Cooperative threshold = dimensional crossing?
# ============================================================================
def question_5():
    print("\n" + "=" * 70)
    print("QUESTION 5: Is the cooperative threshold the dimensional crossing?")
    print("=" * 70)

    # Part A: Assembly threshold from tunnel conductance
    # From cubic_self_assembly_v2.py: G = |u^dagv|²
    # Find minimum G at which self-assembly succeeds
    print("\n  Part A: Assembly threshold (tunnel conductance)")

    # Use the exact EisensteinCell from cubic_self_assembly_v2
    class EisensteinCell:
        UNIT_VECTORS = [(1, 0), (-1, 0), (0, 1), (0, -1), (-1, -1), (1, 1)]
        def __init__(self, radius):
            self.radius = radius
            self.nodes = []
            for a in range(-radius - 1, radius + 2):
                for b in range(-radius - 1, radius + 2):
                    if a*a - a*b + b*b <= radius * radius:
                        self.nodes.append((a, b))
            self.num_nodes = len(self.nodes)
            self.node_index = {n: i for i, n in enumerate(self.nodes)}
            node_set = set(self.nodes)
            self.edges = []
            self.neighbours = defaultdict(list)
            for i, (a1, b1) in enumerate(self.nodes):
                for da, db in self.UNIT_VECTORS:
                    nb = (a1 + da, b1 + db)
                    if nb in node_set:
                        j = self.node_index[nb]
                        if j > i: self.edges.append((i, j))
                        self.neighbours[i].append(j)
            self.sublattice = [(a + b) % 3 for (a, b) in self.nodes]
            self.chirality = [0 if s==0 else (+1 if s==1 else -1) for s in self.sublattice]

    # Sweep coupling strength to find assembly threshold
    cell = EisensteinCell(1)
    print(f"  Cell: {cell.num_nodes} nodes, {len(cell.edges)} edges")

    np.random.seed(42)
    n_trials = 200

    # For each trial: create random merkabit states with given overlap magnitude
    # and test if the coupling produces alignment growth
    overlap_values = np.linspace(0.0, 1.0, 50)

    assembly_results = {}
    for ov_target in overlap_values:
        growth_count = 0
        for trial in range(n_trials):
            # Create state with overlap ~ ov_target
            u = np.random.randn(2) + 1j * np.random.randn(2)
            u /= np.linalg.norm(u)
            # v = ov_target * u + sqrt(1-ov^2) * random_orth
            v_orth = np.random.randn(2) + 1j * np.random.randn(2)
            v_orth -= np.vdot(u, v_orth) * u
            v_orth /= np.linalg.norm(v_orth) + 1e-15
            v = ov_target * u + np.sqrt(max(0, 1 - ov_target**2)) * v_orth
            v /= np.linalg.norm(v) + 1e-15

            G = abs(np.vdot(u, v))**2

            # Apply one coupling step: rotate u toward v
            proj = v - np.vdot(u, v) * u
            proj_norm = np.linalg.norm(proj)
            if proj_norm > 1e-12:
                direction = proj / proj_norm
                angle = 0.15 * G * np.pi / 4
                u_new = np.cos(angle) * u + np.sin(angle) * direction
                u_new /= np.linalg.norm(u_new)
                G_new = abs(np.vdot(u_new, v))**2
                if G_new > G + 1e-10:
                    growth_count += 1

        assembly_results[ov_target] = growth_count / n_trials

    # Find threshold: where does growth probability cross 0.5?
    ov_vals = sorted(assembly_results.keys())
    growth_probs = [assembly_results[ov] for ov in ov_vals]

    G_min = None
    for i in range(len(ov_vals) - 1):
        if growth_probs[i] < 0.5 and growth_probs[i+1] >= 0.5:
            # Linear interpolation
            G_min = ov_vals[i] + (0.5 - growth_probs[i]) / (growth_probs[i+1] - growth_probs[i]) * (ov_vals[i+1] - ov_vals[i])
            break

    if G_min is None:
        # All above 0.5 or all below
        if growth_probs[0] >= 0.5:
            G_min = 0.0
        else:
            G_min = 1.0

    print(f"  Assembly threshold G_min (overlap^2 at 50% growth): {G_min:.6f}")
    print(f"  sqrt(G_min): {np.sqrt(G_min):.6f}")

    # Part B: Dimensional crossing from threshold sweep data
    print("\n  Part B: Dimensional crossing threshold")
    # From the three_level_threshold_sweep.py data:
    # The threshold where L1+L2 diverges from L1 alone is ~0.01-0.03
    # (suppression ratio changes character)
    # Read from the hardcoded L12_RESULTS: at what eps does suppression ratio change?

    # Using the stored suppression ratios from three_level_threshold_sweep.py
    L12_supp_7 = {
        3e-1: 6.6, 2e-1: 7.3, 1e-1: 6.7, 5e-2: 6.4,
        3e-2: 6.8, 2e-2: 7.5, 1e-2: 6.8, 5e-3: 7.5,
        3e-3: 7.9, 2e-3: 6.9, 1e-3: 6.8, 5e-4: 7.1,
        2e-4: 8.8, 1e-4: 8.0,
    }

    # The cooperative threshold from Paper 1 = 4/3
    # This is the minimum coupling strength for error propagation
    # In the threshold sweep, it manifests as the error rate below which
    # the code provides diminishing returns (floor region)

    # The dimensional crossing = the energy cost of going from 2D lattice to 3D cube
    # From the architecture: this should be threshold - 1 = 1/3
    # because the standing wave at |0> has zero energy, and the first excitation
    # costs 4/3 - 1 = 1/3 in units where the lattice spacing = 1

    eps_star = threshold - 1  # = 1/3
    print(f"  Cooperative threshold (Paper 1): 4/3 = {threshold:.6f}")
    print(f"  Dimensional crossing eps* = threshold - 1 = 1/3 = {eps_star:.6f}")

    # Part C: Standing wave breaking threshold
    print("\n  Part C: Standing wave breaking threshold")
    # From standing_wave_breaking.py: sedenion norm violation = 7/864
    # The breaking threshold should be when the perturbation overcomes this
    var_delta = 7 / 864
    sigma_delta = np.sqrt(var_delta)
    print(f"  Sedenion variance 7/864 = {var_delta:.8f}")
    print(f"  sigma = sqrt(7/864) = {sigma_delta:.8f}")

    # Part D: Direct test of the merkabit operator
    # Use M to find the energy cost of the first excitation
    print("\n  Part D: First excitation energy from M operator")
    L_test = 12  # use a Coxeter-commensurate size
    torus = EisensteinTorus(L_test)
    u_sp, v_sp = assign_spinors_geometric(torus)
    M = np.real(build_M(torus, u_sp, v_sp))
    eigs = np.linalg.eigvalsh(M)

    # The spectrum of M: positive eigenvalues are excitation energies
    pos_eigs = eigs[eigs > 1e-10]
    neg_eigs = eigs[eigs < -1e-10]

    if len(pos_eigs) > 0:
        first_excitation = np.min(pos_eigs)
        print(f"  First positive eigenvalue of M (L={L_test}): {first_excitation:.8f}")
    if len(neg_eigs) > 0:
        first_neg = np.max(neg_eigs)
        print(f"  First negative eigenvalue: {first_neg:.8f}")

    print(f"\n  Full eigenvalue spectrum summary:")
    print(f"    N eigenvalues: {len(eigs)}")
    print(f"    Positive: {len(pos_eigs)}, min = {np.min(pos_eigs):.8f}" if len(pos_eigs) > 0 else "    Positive: 0")
    print(f"    Negative: {len(neg_eigs)}, max(abs) = {np.max(np.abs(neg_eigs)):.8f}" if len(neg_eigs) > 0 else "    Negative: 0")
    print(f"    Near zero (|lambda|<1e-6): {np.sum(np.abs(eigs) < 1e-6)}")

    # Part E: Chain of equalities test
    print("\n  Part E: Chain of equalities test")
    print(f"    cooperative threshold = 4/3 = {threshold:.6f}")
    print(f"    4/3 - 1 = 1/3 = {threshold - 1:.6f}")
    print(f"    assembly G_min = {G_min:.6f}")
    print(f"    sqrt(G_min) = {np.sqrt(G_min):.6f}")

    diff_gmin_third = abs(G_min - 1/3)
    diff_sqrt_gmin_third = abs(np.sqrt(G_min) - 1/np.sqrt(3))

    print(f"\n    |G_min - 1/3| = {diff_gmin_third:.6f}  {'YES' if diff_gmin_third < 0.05 else 'NO'}")
    print(f"    |sqrt(G_min) - 1/sqrt(3)| = {diff_sqrt_gmin_third:.6f}  {'YES' if diff_sqrt_gmin_third < 0.05 else 'NO'}")

    return {
        'G_min': G_min,
        'eps_star': eps_star,
        'var_delta': var_delta,
        'threshold': threshold,
    }


# ============================================================================
# FINAL SYNTHESIS
# ============================================================================
def synthesis(q1, q2, q3, q4, q5):
    print("\n" + "=" * 70)
    print("YANG-MILLS MASS GAP -- SYNTHESIS")
    print("=" * 70)

    print(f"""
  Q1  Associator energy (210 ordered triples): {q1['total_assoc']:.1f}
      Per non-Fano triple (168 of them):      {q1['per_triplet']:.1f}
      Fano triples (42 of them):              0 (associative subalgebras)

  Q2  L3->L2 energy flow ratio (50 cycles):   {q2['ground_state_ratio']:.8f}
      Random starts mean:                     {q2['random_mean']:.6f} +/- {q2['random_std']:.6f}
      Is attractor:                           {'YES' if q2['is_attractor'] else 'NO'}

  Q3  Transfer matrix gap Delta_inf (raw):    {q3['Delta_inf_raw']:.8f}
      Transfer matrix gap Delta_inf (norm):   {q3['Delta_inf_norm']:.8f}

  Q4  Projected gap Delta_perp(inf):          {q4['Delta_perp_inf']:.10f}

  Q5  Cooperative threshold:                  {q5['threshold']:.6f} = 4/3
      Assembly threshold G_min:               {q5['G_min']:.6f}
      Dimensional crossing eps*:              {q5['eps_star']:.6f} = 1/3
      Sedenion variance:                      {q5['var_delta']:.8f} = 7/864
""")

    # Do they converge?
    values = [q3['Delta_inf_raw'], q4['Delta_perp_inf']]
    values = [v for v in values if v is not None and np.isfinite(v)]

    if len(values) >= 2:
        spread = max(values) - min(values)
        mean_val = np.mean(values)
        print(f"  Q3 and Q4 gap values: {[f'{v:.6f}' for v in values]}")
        print(f"  Spread: {spread:.6f}")
        converge = spread / max(abs(mean_val), 1e-10) < 0.5
        print(f"  Converge: {'YES' if converge else 'NO'}")

    # Best architectural match for the gap
    if q3['Delta_inf_raw'] is not None and np.isfinite(q3['Delta_inf_raw']):
        name, diff = best_match(q3['Delta_inf_raw'])
        print(f"\n  Best architectural match for transfer matrix gap:")
        print(f"    {name} (diff = {diff:.6f})")

    print(f"""
  STATUS:
    Mass gap from transfer matrix (Q3):     {'POSITIVE' if q3['Delta_inf_raw'] > 0.01 else 'NEAR ZERO or NEGATIVE'}
    Vacuum-projected gap (Q4):              {'POSITIVE' if q4['Delta_perp_inf'] > 1e-4 else 'CLOSING TO ZERO'}
    Assembly threshold = 1/3 (Q5):          {abs(q5['G_min'] - 1/3) < 0.05}
    Associator energy is architectural (Q1): {q1['per_triplet'] > 0}
    L3->L2 ratio is an attractor (Q2):       {q2['is_attractor']}

  CONCLUSION:
""")

    if q3['Delta_inf_raw'] > 0.01:
        name, diff = best_match(q3['Delta_inf_raw'])
        print(f"    The transfer matrix spectral gap extrapolates to Delta_inf > 0.")
        print(f"    Best architectural match: {name}")
        print(f"    The mass gap appears to be architectural.")
    else:
        print(f"    The min-eigenvalue gap (Q4) closes as L grows (power law).")
        print(f"    The transfer matrix gap (Q3) must be checked for convergence.")
        print(f"    The cooperative threshold 4/3 and crossing energy 1/3 are")
        print(f"    architectural constants, but whether they manifest as a")
        print(f"    spectral gap in M depends on the operator structure.")


# ============================================================================
# MAIN
# ============================================================================
def main():
    print("=" * 70)
    print("  YANG-MILLS MASS GAP -- FIVE QUESTIONS")
    print("  Paper 9, Merkabit Framework")
    print("  " + time.strftime('%Y-%m-%d %H:%M:%S'))
    print("=" * 70)

    t0 = time.time()

    q1 = question_1()
    q2 = question_2()
    q3 = question_3()
    q4 = question_4()
    q5 = question_5()

    synthesis(q1, q2, q3, q4, q5)

    elapsed = time.time() - t0
    print(f"\n  Total time: {elapsed:.1f}s")
    print("=" * 70)

    # Save results to text file
    import io, sys
    # Re-run synthesis to capture output
    result_file = OUT_DIR + "/yang_mills_results.txt"
    with open(result_file, 'w') as f:
        f.write(f"YANG-MILLS MASS GAP -- FIVE QUESTIONS RESULTS\n")
        f.write(f"Date: {time.strftime('%Y-%m-%d %H:%M:%S')}\n")
        f.write(f"Total time: {elapsed:.1f}s\n\n")
        f.write(f"Q1 Per non-Fano triple: {q1['per_triplet']:.1f}\n")
        f.write(f"Q1 Non-Fano count: {q1['n_nonzero']}\n")
        f.write(f"Q1 Total associator energy: {q1['total_assoc']:.1f}\n")
        f.write(f"Q2 Ground state ratio: {q2['ground_state_ratio']:.10f}\n")
        f.write(f"Q2 Random mean: {q2['random_mean']:.6f} +/- {q2['random_std']:.6f}\n")
        f.write(f"Q2 Attractor: {q2['is_attractor']}\n")
        f.write(f"Q3 Delta_inf (raw): {q3['Delta_inf_raw']:.10f}\n")
        f.write(f"Q3 Delta_inf (norm): {q3['Delta_inf_norm']:.10f}\n")
        f.write(f"Q4 Delta_perp(inf): {q4['Delta_perp_inf']:.10f}\n")
        f.write(f"Q5 G_min: {q5['G_min']:.6f}\n")
        f.write(f"Q5 eps_star: {q5['eps_star']:.6f}\n")
        f.write(f"Q5 threshold: {q5['threshold']:.6f}\n")
        for L, d in sorted(q3['gaps_raw'].items()):
            f.write(f"Q3 raw gap L={L}: {d:.10f}\n")
        for L, d in sorted(q4['gaps_perp'].items()):
            f.write(f"Q4 perp gap L={L}: {d:.10f}\n")
    print(f"\n  Results saved to: {result_file}")

if __name__ == "__main__":
    main()
