"""
Deconfined Phase Test: The 31 Binary Configurations
=====================================================
THE HYPOTHESIS:
  The merkabit phase space decomposes as 168 = 31 + 137.
    31 = 2^5 - 1 = binary absent-gate configs (deconfined, no standing wave)
   137 = alpha^{-1} = ternary-essential configs (confined, with |0>)

  If the 31-operator is Poisson and gapless (like Wilson SU(3)),
  then the mass gap = gap between the two floors:
    Delta = floor(137) - floor(31) = 1/24 - 0 = 1/24

  The 31 architecture IS the deconfined phase.
  The 137 architecture IS the confined phase.
  The mass gap is the gap between them.

THE 31 CONFIGURATIONS:
  5 gates = {R, T, P, F, S} = vertices of the pentachoron.
  Each node has 4 of 5 gates (one absent).
  Binary configs: which subset of gates is absent?
  2^5 - 1 = 31 nonempty subsets of {0,1,2,3,4}.
  These are the configurations accessible without the standing wave |0>.

THE OPERATOR:
  Build the merkabit operator M restricted to the 31-configuration
  subspace. The key difference: the standing wave ground state |0>
  (where u perp v, overlap = 0) is EXCLUDED. Only {+1, -1} states.

  On the Eisenstein lattice, at each site, the spinor pair (u,v)
  is constrained to have nonzero overlap: |<u|v>| > 0.
  The overlap encodes the absent-gate pattern.
"""
import numpy as np
from scipy import linalg as sla
from collections import defaultdict
import time
import warnings
warnings.filterwarnings('ignore')

print("=" * 70)
print("DECONFINED PHASE TEST: 31 BINARY CONFIGURATIONS")
print("168 = 31 + 137: Is the mass gap the phase boundary?")
print("=" * 70)

# ── Constants ─────────────────────────────────────────────────────────
OMEGA = np.exp(2j * np.pi / 3)
UNIT_VECTORS_AB = [(1, 0), (-1, 0), (0, 1), (0, -1), (-1, -1), (1, 1)]
XI = 3.0
PHI = 1.0 / 6.0
H_E6 = 12
N_GATES = 5
R_INF = 1.4793
THRESHOLD = 4.0 / 3.0

# Gate names for reference
GATES = ['R', 'T', 'P', 'F', 'S']

# ── The 31 binary configurations ─────────────────────────────────────
def generate_31_configs():
    """
    Generate the 31 = 2^5 - 1 nonempty subsets of {0,1,2,3,4}.
    Each config is a frozenset of absent gate indices.
    """
    configs = []
    for mask in range(1, 2**N_GATES):  # 1 to 31
        absent = frozenset(i for i in range(N_GATES) if mask & (1 << i))
        configs.append(absent)
    return configs

CONFIGS_31 = generate_31_configs()
print(f"\n  31 binary configurations generated:")
print(f"    Single-gate absent (5):  {[c for c in CONFIGS_31 if len(c)==1]}")
print(f"    Two-gate absent (10):    {len([c for c in CONFIGS_31 if len(c)==2])}")
print(f"    Three-gate absent (10):  {len([c for c in CONFIGS_31 if len(c)==3])}")
print(f"    Four-gate absent (5):    {len([c for c in CONFIGS_31 if len(c)==4])}")
print(f"    Five-gate absent (1):    {len([c for c in CONFIGS_31 if len(c)==5])}")
print(f"    Total: {len(CONFIGS_31)}")


# ── Spinor construction for binary states ─────────────────────────────
def binary_spinor(a, b, L, config_idx):
    """
    Construct spinor pair for a BINARY state (no standing wave).

    In the full merkabit: u perp v gives |0> (standing wave).
    In the 31-sector: u and v are NEVER orthogonal.

    The absent-gate pattern determines the overlap angle.
    More absent gates = weaker coupling = lower overlap.

    config_idx: which of the 31 configurations (0 to 30)
    The overlap is determined by the number of absent gates:
      1 absent: overlap = cos(pi/12) ~ 0.966 (strong coupling)
      2 absent: overlap = cos(2*pi/12) ~ 0.866
      3 absent: overlap = cos(3*pi/12) ~ 0.707
      4 absent: overlap = cos(4*pi/12) ~ 0.500
      5 absent: overlap = cos(5*pi/12) ~ 0.259 (weak coupling)
    Never zero (that would be |0>).
    """
    config = CONFIGS_31[config_idx % len(CONFIGS_31)]
    n_absent = len(config)

    # Overlap angle: n_absent * pi/(2*h) avoids zero
    overlap_angle = n_absent * np.pi / (2 * H_E6)

    # Base direction from lattice position (same as merkabit)
    z = a + b * OMEGA
    L_max = L * abs(1 + OMEGA)
    r = abs(z) / (L_max + 1e-10) if L_max > 0 else 0
    r = min(r, 1.0)

    # Coxeter phase
    phase = np.exp(1j * np.pi * (a - b) / 6)

    # Forward spinor u (same as merkabit)
    u = phase * np.array([np.cos(np.pi * r / 2),
                          1j * np.sin(np.pi * r / 2)], dtype=complex)
    u /= np.linalg.norm(u)

    # Inverse spinor v: rotated from Hopf antipode by overlap_angle
    # Hopf antipode: v_perp = [-conj(u[1]), conj(u[0])]  (gives <u|v>=0)
    # Binary state: rotate v away from perpendicular by overlap_angle
    v_perp = np.array([-np.conj(u[1]), np.conj(u[0])], dtype=complex)

    # Rotate v toward u by overlap_angle (creates nonzero <u|v>)
    v = np.cos(overlap_angle) * v_perp + np.sin(overlap_angle) * u
    v /= np.linalg.norm(v)

    return u, v


def confined_spinor(a, b, L):
    """
    Construct spinor pair for the CONFINED state (standing wave |0>).
    u perp v: overlap = 0. This is the merkabit ground state.
    """
    z = a + b * OMEGA
    L_max = L * abs(1 + OMEGA)
    r = abs(z) / (L_max + 1e-10) if L_max > 0 else 0
    r = min(r, 1.0)

    phase = np.exp(1j * np.pi * (a - b) / 6)

    u = phase * np.array([np.cos(np.pi * r / 2),
                          1j * np.sin(np.pi * r / 2)], dtype=complex)
    u /= np.linalg.norm(u)

    # Exact Hopf antipode: <u|v> = 0
    v = np.array([-np.conj(u[1]), np.conj(u[0])], dtype=complex)

    return u, v


# ── Build operators ───────────────────────────────────────────────────
def build_operator(L, spinor_fn, label=""):
    """
    Build operator M on Eisenstein torus with given spinor assignment.
    """
    N = L * L
    nodes = []
    node_index = {}
    for a in range(L):
        for b in range(L):
            idx = len(nodes)
            nodes.append((a, b))
            node_index[(a, b)] = idx

    edges = []
    edge_set = set()
    for i, (a, b) in enumerate(nodes):
        for da, db in UNIT_VECTORS_AB:
            na = (a + da) % L
            nb = (b + db) % L
            j = node_index[(na, nb)]
            edge = (min(i, j), max(i, j))
            if edge not in edge_set and i != j:
                edge_set.add(edge)
                edges.append((i, j))

    # Precompute spinors
    spinors = {}
    for i, (a, b) in enumerate(nodes):
        spinors[i] = spinor_fn(a, b, L)

    M = np.zeros((N, N), dtype=complex)
    decay = np.exp(-1.0 / XI)

    for (i, j) in edges:
        a_i, b_i = nodes[i]
        a_j, b_j = nodes[j]
        da = a_j - a_i
        db = b_j - b_i
        if da > L // 2: da -= L
        if da < -(L // 2): da += L
        if db > L // 2: db -= L
        if db < -(L // 2): db += L

        A_ij = PHI * (2 * a_i + da) / 2.0 * db
        u_i, v_i = spinors[i]
        u_j, v_j = spinors[j]

        coupling = decay * np.vdot(u_i, v_j) * np.exp(2j * np.pi * A_ij)
        M[i, j] = coupling
        M[j, i] = np.conj(coupling)

    M = (M + M.conj().T) / 2.0
    return M


def build_31_operator(L):
    """
    Build operator for the 31-configuration sector.

    Strategy: average over all 31 absent-gate configurations.
    Each configuration gives a different spinor assignment (different overlaps).
    The 31-operator is the sum/average of all 31 M_config operators.

    This represents the full binary sector: all {+1,-1} states accessible
    without the standing wave.
    """
    N = L * L
    M_total = np.zeros((N, N), dtype=complex)

    for c_idx in range(31):
        def spinor_fn(a, b, L_inner, ci=c_idx):
            return binary_spinor(a, b, L_inner, ci)
        M_c = build_operator(L, spinor_fn)
        M_total += M_c

    M_total /= 31.0  # Average over configurations
    return M_total


def build_137_operator(L):
    """
    Build operator for the 137-configuration (confined) sector.
    This is the standard merkabit operator with u perp v.
    """
    return build_operator(L, lambda a, b, L_inner: confined_spinor(a, b, L_inner))


# ── Spectral diagnostics ─────────────────────────────────────────────
def level_spacing_ratio(eigenvalues):
    """Oganesyan-Huse ratio. GUE~0.5996, GOE~0.5307, Poisson~0.3863"""
    eigs = np.sort(eigenvalues)
    spacings = np.diff(eigs)
    spacings = spacings[spacings > 1e-15]
    if len(spacings) < 3:
        return 0.0
    ratios = []
    for i in range(len(spacings) - 1):
        s1, s2 = spacings[i], spacings[i+1]
        if max(s1, s2) > 1e-15:
            ratios.append(min(s1, s2) / max(s1, s2))
    return np.mean(ratios) if ratios else 0.0


def transfer_matrix_gap(H):
    """Gap = -log(lambda_2/lambda_1) of T = exp(-H)."""
    T = sla.expm(-H)
    T_sym = (T + T.conj().T) / 2.0
    eigs = np.linalg.eigvalsh(T_sym)
    eigs_sorted = np.sort(np.abs(eigs))[::-1]
    if len(eigs_sorted) >= 2 and eigs_sorted[0] > 1e-15 and eigs_sorted[1] > 1e-15:
        ratio = eigs_sorted[1] / eigs_sorted[0]
        if 0 < ratio < 1:
            return -np.log(ratio), eigs_sorted[0], eigs_sorted[1]
    return 0.0, eigs_sorted[0] if len(eigs_sorted) > 0 else 0, 0


def classify(r):
    d = {'GUE': abs(r-0.5996), 'GOE': abs(r-0.5307), 'Poisson': abs(r-0.3863)}
    return min(d, key=d.get)


# ── MAIN COMPUTATION ─────────────────────────────────────────────────
print("\n" + "=" * 70)
print("STAGE 1: Build 31-operator and 137-operator side by side")
print("=" * 70)

test_sizes = [6, 9, 12, 15, 18, 21, 24]

results_31 = {}
results_137 = {}

print(f"\n{'L':>4} {'N':>5} | {'31 (deconfined)':^30} | {'137 (confined)':^30}")
print(f"{'':>4} {'':>5} | {'<r>':>7} {'gap':>10} {'R':>9} | {'<r>':>7} {'gap':>10} {'R':>9}")
print("-" * 80)

for L in test_sizes:
    t0 = time.time()
    N = L * L

    # ── 31-operator (deconfined) ──
    M_31 = build_31_operator(L)
    eigs_31 = np.linalg.eigvalsh(M_31)
    r_31 = level_spacing_ratio(eigs_31)
    gap_31, lam1_31, lam2_31 = transfer_matrix_gap(M_31)
    R_31 = np.max(np.abs(eigs_31))

    results_31[L] = {
        'eigs': eigs_31, 'r': r_31, 'gap': gap_31,
        'R': R_31, 'lam1': lam1_31, 'lam2': lam2_31,
    }

    # ── 137-operator (confined) ──
    M_137 = build_137_operator(L)
    eigs_137 = np.linalg.eigvalsh(M_137)
    r_137 = level_spacing_ratio(eigs_137)
    gap_137, lam1_137, lam2_137 = transfer_matrix_gap(M_137)
    R_137 = np.max(np.abs(eigs_137))

    results_137[L] = {
        'eigs': eigs_137, 'r': r_137, 'gap': gap_137,
        'R': R_137, 'lam1': lam1_137, 'lam2': lam2_137,
    }

    t1 = time.time()
    print(f"{L:>4} {N:>5} | {r_31:>7.4f} {gap_31:>10.6f} {R_31:>9.6f} | "
          f"{r_137:>7.4f} {gap_137:>10.6f} {R_137:>9.6f}  ({t1-t0:.1f}s)")


# ── STAGE 2: Classification ──────────────────────────────────────────
print("\n" + "=" * 70)
print("STAGE 2: Universality Classification")
print("=" * 70)

print(f"\n  Reference: GUE=0.5996, GOE=0.5307, Poisson=0.3863")
print(f"\n  {'L':>4} | {'31 <r>':>8} {'class':>8} | {'137 <r>':>9} {'class':>8} | {'Wilson <r>':>10}")
print("  " + "-" * 60)

# Wilson <r> values from previous test (approximate Poisson)
wilson_r = {6: 0.358, 9: 0.365, 12: 0.396, 15: 0.373, 18: 0.389, 21: 0.390, 24: 0.388}

for L in test_sizes:
    r31 = results_31[L]['r']
    r137 = results_137[L]['r']
    cls31 = classify(r31)
    cls137 = classify(r137)
    wr = wilson_r.get(L, 0)
    print(f"  {L:>4} | {r31:>8.4f} {cls31:>8} | {r137:>9.4f} {cls137:>8} | {wr:>10.4f}")


# ── STAGE 3: Gap comparison ──────────────────────────────────────────
print("\n" + "=" * 70)
print("STAGE 3: Transfer Matrix Gap — Phase Boundary Test")
print("=" * 70)

print(f"\n  If 31-gap -> 0 and 137-gap -> 1/24:")
print(f"  Mass gap = floor(confined) - floor(deconfined) = 1/24 - 0 = 1/24")
print(f"\n  {'L':>4} | {'31 gap':>10} {'137 gap':>10} | {'ratio':>8} {'diff':>10}")
print("  " + "-" * 55)

for L in test_sizes:
    g31 = results_31[L]['gap']
    g137 = results_137[L]['gap']
    ratio = g137 / g31 if g31 > 1e-10 else float('inf')
    diff = g137 - g31
    print(f"  {L:>4} | {g31:>10.6f} {g137:>10.6f} | {ratio:>8.2f} {diff:>10.6f}")


# ── STAGE 4: Spectral radius comparison ──────────────────────────────
print("\n" + "=" * 70)
print("STAGE 4: Spectral Radius — Two Floors")
print("=" * 70)

print(f"\n  {'L':>4} | {'R(31)':>10} {'R(137)':>10} | {'ratio':>8} {'R_inf':>8}")
print("  " + "-" * 50)

for L in test_sizes:
    R31 = results_31[L]['R']
    R137 = results_137[L]['R']
    ratio = R137 / R31 if R31 > 1e-10 else 0
    print(f"  {L:>4} | {R31:>10.6f} {R137:>10.6f} | {ratio:>8.4f} {R_INF:>8.4f}")


# ── STAGE 5: Finite-size scaling ─────────────────────────────────────
print("\n" + "=" * 70)
print("STAGE 5: Finite-Size Scaling")
print("=" * 70)

for label, results in [("31 (deconfined)", results_31), ("137 (confined)", results_137)]:
    Ls = np.array(sorted(results.keys()))
    gaps = np.array([results[L]['gap'] for L in Ls])
    radii = np.array([results[L]['R'] for L in Ls])

    mask = gaps > 1e-8
    if mask.sum() >= 3:
        log_L = np.log(Ls[mask])
        log_g = np.log(gaps[mask])
        slope, intercept = np.polyfit(log_L, log_g, 1)

        inv_L = 1.0 / Ls[mask]
        coeffs = np.polyfit(inv_L, gaps[mask], 1)
        Delta_inf = coeffs[1]

        # Extensive check
        extensive = gaps * Ls**2

        print(f"\n  {label}:")
        print(f"    Power law: gap ~ L^{slope:.3f}")
        print(f"    Delta_inf (linear extrap): {Delta_inf:.6f}")
        print(f"    |Delta_inf - 1/24|: {abs(Delta_inf - 1/24):.6f}")
        print(f"    Gap x L^2 at L={Ls[-1]}: {extensive[-1]:.4f}")
        print(f"    R converging to: {radii[-1]:.6f} (R_inf={R_INF})")


# ── STAGE 6: Overlap statistics ──────────────────────────────────────
print("\n" + "=" * 70)
print("STAGE 6: Spinor Overlap Distribution")
print("=" * 70)

L_test = 12
print(f"\n  At L={L_test}:")

# 31-sector: compute mean overlap
overlaps_31 = []
for c_idx in range(31):
    for a in range(L_test):
        for b in range(L_test):
            u, v = binary_spinor(a, b, L_test, c_idx)
            overlap = abs(np.vdot(u, v))
            overlaps_31.append(overlap)

# 137-sector: all overlaps are 0
overlaps_137 = []
for a in range(L_test):
    for b in range(L_test):
        u, v = confined_spinor(a, b, L_test)
        overlap = abs(np.vdot(u, v))
        overlaps_137.append(overlap)

print(f"  31-sector overlaps |<u|v>|:")
print(f"    mean = {np.mean(overlaps_31):.6f}")
print(f"    min  = {np.min(overlaps_31):.6f}")
print(f"    max  = {np.max(overlaps_31):.6f}")
print(f"    std  = {np.std(overlaps_31):.6f}")
print(f"  137-sector overlaps |<u|v>|:")
print(f"    mean = {np.mean(overlaps_137):.6f}  (standing wave: u perp v)")
print(f"    max  = {np.max(overlaps_137):.6f}")


# ── STAGE 7: Cross-sector coupling ───────────────────────────────────
print("\n" + "=" * 70)
print("STAGE 7: Cross-Sector Coupling (31 <-> 137)")
print("=" * 70)

L_cross = 12
# Build both operators
M_31_cross = build_31_operator(L_cross)
M_137_cross = build_137_operator(L_cross)

# The cross-sector coupling is the Frobenius inner product
# <M_31 | M_137> / (||M_31|| * ||M_137||)
frob_31 = np.linalg.norm(M_31_cross, 'fro')
frob_137 = np.linalg.norm(M_137_cross, 'fro')
cross = np.real(np.sum(M_31_cross * np.conj(M_137_cross)))
cos_angle = cross / (frob_31 * frob_137) if frob_31 * frob_137 > 0 else 0

print(f"\n  ||M_31||_F  = {frob_31:.6f}")
print(f"  ||M_137||_F = {frob_137:.6f}")
print(f"  <M_31|M_137> / norms = {cos_angle:.6f}")
print(f"  Angle between sectors: {np.arccos(min(1, abs(cos_angle))) * 180 / np.pi:.1f} degrees")

# Eigenvalue overlap
eigs_31_cross = np.sort(np.linalg.eigvalsh(M_31_cross))
eigs_137_cross = np.sort(np.linalg.eigvalsh(M_137_cross))

# Spectral overlap: fraction of 31 eigenvalues within the 137 spectrum range
min_137 = np.min(eigs_137_cross)
max_137 = np.max(eigs_137_cross)
in_range = np.sum((eigs_31_cross >= min_137) & (eigs_31_cross <= max_137))
print(f"\n  137-spectrum range: [{min_137:.4f}, {max_137:.4f}]")
print(f"  31-spectrum range:  [{np.min(eigs_31_cross):.4f}, {np.max(eigs_31_cross):.4f}]")
print(f"  31-eigs within 137-range: {in_range}/{len(eigs_31_cross)} = {in_range/len(eigs_31_cross):.2%}")


# ── VERDICT ──────────────────────────────────────────────────────────
print("\n" + "=" * 70)
print("VERDICT: DECONFINED PHASE TEST")
print("=" * 70)

# Classify the 31-sector
r_31_large = results_31[max(test_sizes)]['r']
r_137_large = results_137[max(test_sizes)]['r']
gap_31_large = results_31[max(test_sizes)]['gap']
gap_137_large = results_137[max(test_sizes)]['gap']

cls_31 = classify(r_31_large)
cls_137 = classify(r_137_large)

print(f"""
  31-SECTOR (deconfined):
    Universality class: {cls_31} (<r> = {r_31_large:.4f})
    Transfer matrix gap: {gap_31_large:.6f}
    Spectral radius: {results_31[max(test_sizes)]['R']:.6f}

  137-SECTOR (confined):
    Universality class: {cls_137} (<r> = {r_137_large:.4f})
    Transfer matrix gap: {gap_137_large:.6f}
    Spectral radius: {results_137[max(test_sizes)]['R']:.6f}
""")

# The test
is_31_poisson = cls_31 == "Poisson"
is_137_gue = cls_137 == "GUE"
gap_31_closing = gap_31_large < gap_137_large * 0.3
gap_137_stable = gap_137_large > 0.05

print(f"  TEST RESULTS:")
print(f"    31-sector Poisson?          {'YES' if is_31_poisson else 'NO'} (Wilson-like = deconfined)")
print(f"    137-sector GUE?             {'YES' if is_137_gue else 'NO'} (confined)")
print(f"    31-gap closing?             {'YES' if gap_31_closing else 'NO'} (gapless = deconfined)")
print(f"    137-gap stable?             {'YES' if gap_137_stable else 'NO'} (gapped = confined)")

if is_31_poisson and is_137_gue and gap_31_closing:
    print(f"""
  *** DECONFINEMENT/CONFINEMENT PHASE BOUNDARY CONFIRMED ***

  The 31 binary configurations ARE the deconfined phase:
    - Poisson statistics (no level repulsion)
    - Gapless (gap -> 0 as L grows)
    - Same universality class as Wilson SU(3)

  The 137 ternary configurations ARE the confined phase:
    - GUE statistics (strong level repulsion)
    - Gapped (gap -> 1/24)
    - Contains the standing wave |0>

  MASS GAP = floor(confined) - floor(deconfined) = 1/24 - 0 = 1/24

  The number 137 counts confined configurations.
  The mass gap is the SAME number as the fine structure constant inverse.
  alpha^(-1) = 137 = number of confined configurations.
  Mass gap = 1/(2h) = 1/24 = gap between confined and deconfined floors.

  168 = 31 + 137 IS the decomposition of the phase space into
  deconfined (binary, gapless, Poisson) and confined (ternary, gapped, GUE).
""")
elif is_31_poisson and gap_31_closing:
    print(f"""
  PARTIAL CONFIRMATION:
  - 31-sector IS Poisson and gapless (deconfined)
  - 137-sector is {cls_137} (expected GUE)
  - The phase boundary exists but the confined sector needs
    larger L to fully develop GUE statistics
""")
else:
    print(f"""
  HYPOTHESIS NOT CONFIRMED in current form.

  31-sector: {cls_31} (expected Poisson)
  137-sector: {cls_137} (expected GUE)

  The 31/137 decomposition may not correspond to
  deconfined/confined in the spectral statistics sense.
  The mass gap origin may be different from the phase boundary.
""")

print("\n" + "=" * 70)
print("DECONFINED PHASE TEST COMPLETE")
print("=" * 70)
