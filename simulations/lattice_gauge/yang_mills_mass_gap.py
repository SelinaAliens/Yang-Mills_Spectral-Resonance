"""
Paper 9: Yang-Mills Mass Gap Investigation
===========================================
Spectral gap of the merkabit operator M on the Eisenstein lattice.
Uses the EXACT operator from analysis_35 (stress test) which validated R_inf = 1.4793.
"""
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from collections import defaultdict
import time
import warnings
warnings.filterwarnings('ignore')

print("=" * 70)
print("YANG-MILLS MASS GAP INVESTIGATION")
print("Merkabit Operator M on the Eisenstein Lattice")
print("Exact operator from analysis_35 (R_inf = 1.4793)")
print("=" * 70)

# ── Architecture Constants (zero free parameters) ────────────────────
OMEGA_EISEN = np.exp(2j * np.pi / 3)
UNIT_VECTORS_AB = [(1, 0), (-1, 0), (0, 1), (0, -1), (-1, -1), (1, 1)]
XI = 3.0
PHI = 1.0 / 6.0
COXETER_H = 12
R_INF = 1.4793
THRESHOLD = 4.0 / 3.0

print(f"\nArchitecture constants:")
print(f"  XI = {XI}, PHI = {PHI:.6f} = 1/6")
print(f"  h(E6) = {COXETER_H}, threshold = {THRESHOLD:.6f} = 4/3")
print(f"  R_inf = {R_INF} (from analysis_35)")
print(f"  Unit vectors: {UNIT_VECTORS_AB}")

OUT = "C:/Users/selin/merkabit_results/yang_mills"


# ── EisensteinTorus (exact copy from analysis_35) ────────────────────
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
            if s == 0:
                self.chirality.append(0)
            elif s == 1:
                self.chirality.append(+1)
            else:
                self.chirality.append(-1)


def assign_spinors_geometric(torus):
    N = torus.num_nodes
    z_coords = [a + b * OMEGA_EISEN for (a, b) in torus.nodes]
    L_max = max(abs(z) for z in z_coords) if N > 1 else 1.0
    u = np.zeros((N, 2), dtype=complex)
    v = np.zeros((N, 2), dtype=complex)
    omega = np.zeros(N)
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
        omega[i] = torus.chirality[i] * 1.0
    return u, v, omega


def build_M(torus, u, v, omega):
    N = torus.num_nodes
    M = np.zeros((N, N), dtype=complex)
    decay = np.exp(-1.0 / XI)
    L = torus.L
    for (i, j) in torus.edges:
        a_i, b_i = torus.nodes[i]
        a_j, b_j = torus.nodes[j]
        da = a_j - a_i
        db = b_j - b_i
        if da > L // 2: da -= L
        if da < -(L // 2): da += L
        if db > L // 2: db -= L
        if db < -(L // 2): db += L
        A_ij = PHI * (2 * a_i + da) / 2.0 * db
        coupling = decay * np.vdot(u[i], v[j]) * np.exp(2j * np.pi * A_ij)
        M[i, j] = coupling
        M[j, i] = np.conj(coupling)
    M = (M + M.conj().T) / 2.0
    return M


def compute_eigenvalues(L):
    print(f"  L={L:3d} (N={L*L:5d})...", end=" ", flush=True)
    t0 = time.time()
    torus = EisensteinTorus(L)
    u, v, omega = assign_spinors_geometric(torus)
    M = build_M(torus, u, v, omega)
    t_build = time.time() - t0
    print(f"built ({t_build:.1f}s),", end=" ", flush=True)
    t0 = time.time()
    eigs = np.linalg.eigvalsh(M)
    t_eig = time.time() - t0
    print(f"eigs ({t_eig:.1f}s)")
    return eigs


# ── STAGE 1: Spectral gap vs L ──────────────────────────────────────
print("\n" + "=" * 70)
print("STAGE 1: Spectral Gap vs Lattice Size L")
print("=" * 70)

lattice_sizes = [6, 9, 12, 15, 18, 21, 24, 27, 30]
gap_results = {}
spectral_radius_results = {}
all_eigenvalues = {}

print(f"\n{'L':>4} {'N':>6} {'Min|lam|':>12} {'Gap':>12} "
      f"{'R(L)':>12} {'#near0':>8}")
print("-" * 60)

for L in lattice_sizes:
    eigs = compute_eigenvalues(L)
    abs_eigs = np.abs(eigs)
    nonzero = abs_eigs[abs_eigs > 1e-10]
    gap = np.min(nonzero) if len(nonzero) > 0 else 0.0
    R_L = np.max(abs_eigs)
    n_near0 = np.sum(abs_eigs < 0.01)

    gap_results[L] = gap
    spectral_radius_results[L] = R_L
    all_eigenvalues[L] = eigs

    print(f"{L:>4} {L*L:>6} {np.min(abs_eigs):>12.8f} {gap:>12.8f} "
          f"{R_L:>12.6f} {n_near0:>8}")

# ── STAGE 2: Finite-Size Scaling ────────────────────────────────────
print("\n" + "=" * 70)
print("STAGE 2: Finite-Size Scaling")
print("=" * 70)

Ls = np.array(sorted(gap_results.keys()))
gaps = np.array([gap_results[L] for L in Ls])
radii = np.array([spectral_radius_results[L] for L in Ls])

# Spectral radius scaling
print(f"\nSpectral radius convergence (should -> {R_INF}):")
for L, R in zip(Ls, radii):
    print(f"  L={L:3d}: R = {R:.6f}  (R_inf - R = {R_INF - R:.6f})")

# Gap scaling
inv_L = 1.0 / Ls
mask = gaps > 1e-12
if mask.sum() >= 3:
    coeffs = np.polyfit(inv_L[mask], gaps[mask], 1)
    gap_inf_linear = coeffs[1]
    print(f"\nLinear extrapolation (gap = Delta_inf + c/L):")
    print(f"  Delta_inf = {gap_inf_linear:.8f}")
    print(f"  c = {coeffs[0]:.8f}")

    # Power law in log space
    log_L = np.log(Ls[mask])
    log_gap = np.log(gaps[mask])
    slope, intercept = np.polyfit(log_L, log_gap, 1)
    print(f"\nPower law (gap ~ L^alpha):")
    print(f"  alpha = {slope:.4f}")
    if slope > -0.5:
        print(f"  -> Gap closing SLOWLY or stabilising")
    elif slope > -2:
        print(f"  -> Gap closing as power law")
    else:
        print(f"  -> Gap closing rapidly (exponential-like)")
else:
    gap_inf_linear = 0
    slope = 0

# Quadratic extrapolation
if mask.sum() >= 3:
    coeffs2 = np.polyfit(inv_L[mask], gaps[mask], 2)
    gap_inf_quad = coeffs2[2]
    print(f"\nQuadratic extrapolation (gap = a + b/L + c/L^2):")
    print(f"  Delta_inf = {gap_inf_quad:.8f}")

# ── STAGE 3: Spectral Density Near Zero ─────────────────────────────
print("\n" + "=" * 70)
print("STAGE 3: Spectral Density Near Zero")
print("=" * 70)

L_large = max(lattice_sizes)
eigs_large = all_eigenvalues[L_large]
abs_large = np.abs(eigs_large)
sorted_abs = np.sort(abs_large)

print(f"\nL={L_large} (N={L_large**2}):")
print(f"  Spectral radius: {np.max(abs_large):.6f}")
print(f"  10 smallest |eigenvalues|:")
for k in range(min(10, len(sorted_abs))):
    print(f"    [{k}] {sorted_abs[k]:.10f}")

thresholds = [0.01, 0.05, 0.1, 0.2, 0.5, 1.0, THRESHOLD]
print(f"\n  Cumulative eigenvalue count:")
for t in thresholds:
    n = np.sum(abs_large < t)
    print(f"    |lam| < {t:8.4f}: {n:5d} ({100*n/len(abs_large):.1f}%)")

n_above_thresh = np.sum(abs_large > THRESHOLD)
print(f"    |lam| > 4/3:     {n_above_thresh:5d} ({100*n_above_thresh/len(abs_large):.1f}%)")
n_above_Rinf = np.sum(abs_large > R_INF)
print(f"    |lam| > R_inf:   {n_above_Rinf:5d}")

# Signed spectrum analysis
print(f"\n  Signed spectrum:")
print(f"    Min eigenvalue: {np.min(eigs_large):.6f}")
print(f"    Max eigenvalue: {np.max(eigs_large):.6f}")
print(f"    Mean: {np.mean(eigs_large):.8f}")
print(f"    Std: {np.std(eigs_large):.6f}")

# ── STAGE 4: Candidate Mass Gap Values ──────────────────────────────
print("\n" + "=" * 70)
print("STAGE 4: Candidate Mass Gap Expressions")
print("=" * 70)

# Use the gap at the largest L as reference
gap_ref = gap_results[L_large]
R_ref = spectral_radius_results[L_large]

candidates = {
    "1/3 (threshold - 1)": 1.0/3,
    "1/h = 1/12": 1.0/12,
    "1/(2h) = 1/24": 1.0/24,
    "Phi = 1/6": 1.0/6,
    "R_inf - 4/3": R_INF - THRESHOLD,
    "1/rank = 1/6": 1.0/6,
    "exp(-1/XI) = exp(-1/3)": np.exp(-1.0/3),
    "2*PI*Phi = PI/3": np.pi/3,
    "gap(L_max) actual": gap_ref,
    "R(L_max) actual": R_ref,
}

print(f"\n  Gap at L={L_large}: {gap_ref:.8f}")
print(f"  R at L={L_large}: {R_ref:.6f}")
if mask.sum() >= 3:
    print(f"  Linear extrapolated: {gap_inf_linear:.8f}")
print(f"\n  Candidate expressions vs gap at L={L_large}:")
for name, val in candidates.items():
    if "actual" not in name:
        print(f"    {name:30s} = {val:.8f}  ratio gap/val = {gap_ref/val:.6f}" if val > 0 else "")

# ── STAGE 5: Gap Persistence ────────────────────────────────────────
print("\n" + "=" * 70)
print("STAGE 5: Gap Persistence")
print("=" * 70)

print(f"\n{'L':>4} {'Gap':>12} {'R(L)':>12} {'Gap/R':>10} {'dGap':>12}")
print("-" * 55)
prev_gap = None
for L in Ls:
    g = gap_results[L]
    R = spectral_radius_results[L]
    ratio = g / R if R > 0 else 0
    dgap = g - prev_gap if prev_gap is not None else 0
    print(f"{L:>4} {g:>12.8f} {R:>12.6f} {ratio:>10.6f} {dgap:>12.8f}")
    prev_gap = g

# Normalised gap (gap / spectral radius)
norm_gaps = gaps / radii
print(f"\nNormalised gap (gap / R(L)):")
for L, ng in zip(Ls, norm_gaps):
    print(f"  L={L:3d}: gap/R = {ng:.8f}")

if mask.sum() >= 3:
    coeffs_norm = np.polyfit(inv_L[mask], norm_gaps[mask], 1)
    norm_gap_inf = coeffs_norm[1]
    print(f"\nNormalised gap extrapolation: {norm_gap_inf:.8f}")

# ── FIGURE ───────────────────────────────────────────────────────────
fig, axes = plt.subplots(2, 3, figsize=(16, 10))
fig.suptitle('Yang-Mills Mass Gap Investigation\n'
             'Merkabit Operator M on Eisenstein Torus (exact analysis_35 operator)',
             fontsize=13, fontweight='bold')

# Panel 1: Spectral radius convergence
ax = axes[0, 0]
ax.plot(Ls, radii, 'b^-', markersize=8, linewidth=2)
ax.axhline(y=R_INF, color='orange', linestyle='--', linewidth=2,
           label=f'R_inf = {R_INF}')
ax.set_xlabel('Lattice size L')
ax.set_ylabel('Spectral radius R(L)')
ax.set_title('Spectral Radius Convergence')
ax.legend()
ax.grid(True, alpha=0.3)

# Panel 2: Gap vs L
ax = axes[0, 1]
ax.plot(Ls, gaps, 'ro-', markersize=8, linewidth=2)
ax.set_xlabel('Lattice size L')
ax.set_ylabel('Spectral gap min|lam|')
ax.set_title('Spectral Gap vs L')
ax.grid(True, alpha=0.3)

# Panel 3: Gap vs 1/L (extrapolation)
ax = axes[0, 2]
ax.plot(inv_L, gaps, 'ro', markersize=8)
if mask.sum() >= 3:
    x_fit = np.linspace(0, max(inv_L)*1.1, 100)
    y_fit = np.polyval(coeffs, x_fit)
    ax.plot(x_fit, y_fit, 'b--', label=f'Linear: Delta_inf={gap_inf_linear:.6f}')
ax.set_xlabel('1/L')
ax.set_ylabel('Spectral gap')
ax.set_title('Gap Extrapolation (1/L)')
ax.legend(fontsize=8)
ax.grid(True, alpha=0.3)

# Panel 4: Normalised gap
ax = axes[1, 0]
ax.plot(Ls, norm_gaps, 'gs-', markersize=8, linewidth=2)
ax.set_xlabel('Lattice size L')
ax.set_ylabel('Gap / R(L)')
ax.set_title('Normalised Gap (gap/R)')
ax.grid(True, alpha=0.3)

# Panel 5: Log-log gap scaling
ax = axes[1, 1]
if mask.sum() > 0:
    ax.loglog(Ls[mask], gaps[mask], 'rs-', markersize=8, linewidth=2, label='Gap')
ax.loglog(Ls, radii, 'b^-', markersize=6, linewidth=1.5, label='R(L)', alpha=0.7)
ax.set_xlabel('L')
ax.set_ylabel('Value')
ax.set_title('Log-Log Scaling')
ax.legend()
ax.grid(True, alpha=0.3)

# Panel 6: Spectral density for largest L
ax = axes[1, 2]
L_plot = L_large
eigs_plot = all_eigenvalues[L_plot]
ax.hist(eigs_plot, bins=80, density=True, alpha=0.7, color='steelblue')
ax.axvline(x=THRESHOLD, color='red', linestyle='--', linewidth=2,
           label='4/3')
ax.axvline(x=-THRESHOLD, color='red', linestyle='--', linewidth=2)
ax.axvline(x=R_INF, color='orange', linestyle=':', linewidth=1.5,
           label=f'R_inf={R_INF}')
ax.axvline(x=-R_INF, color='orange', linestyle=':', linewidth=1.5)
ax.set_xlabel('Eigenvalue')
ax.set_ylabel('Density')
ax.set_title(f'Spectral Density (L={L_plot})')
ax.legend(fontsize=8)
ax.grid(True, alpha=0.3)

plt.tight_layout()
figpath = OUT + "/yang_mills_mass_gap_v2.png"
plt.savefig(figpath, dpi=150, bbox_inches='tight')
plt.close()
print(f"\n  Figure saved: {figpath}")

# ── VERDICT ──────────────────────────────────────────────────────────
print("\n" + "=" * 70)
print("VERDICT")
print("=" * 70)

final_gap = gaps[-1]
final_R = radii[-1]
early_gap = gaps[0]

print(f"\n  Gap at L={Ls[0]}: {early_gap:.8f}")
print(f"  Gap at L={Ls[-1]}: {final_gap:.8f}")
print(f"  R at L={Ls[-1]}: {final_R:.6f}")
print(f"  Gap/R at L={Ls[-1]}: {final_gap/final_R:.8f}")

if mask.sum() >= 3:
    print(f"  Linear Delta_inf: {gap_inf_linear:.8f}")
    print(f"  Power law alpha: {slope:.4f}")

# Determine behaviour
if final_R > 1.0:
    print(f"\n  Spectral radius converging to R_inf = {R_INF}: YES (R={final_R:.4f})")
elif final_R > 0.5:
    print(f"\n  Spectral radius growth: MODERATE (R={final_R:.4f})")
else:
    print(f"\n  Spectral radius: SMALL (R={final_R:.4f}) -- may need larger L")

if final_gap > 0.01:
    print(f"  Gap behaviour: PERSISTS at finite value {final_gap:.6f}")
elif final_gap > 1e-6:
    print(f"  Gap behaviour: SMALL but nonzero ({final_gap:.2e})")
    if slope > -2:
        print(f"  Power law closing (alpha={slope:.2f}) -- may stabilise at larger L")
    else:
        print(f"  Rapid closing -- likely gapless")
else:
    print(f"  Gap behaviour: ESSENTIALLY ZERO ({final_gap:.2e})")
    print(f"  The operator appears GAPLESS in the thermodynamic limit")

print("\n" + "=" * 70)
print("COMPUTATION COMPLETE")
print("=" * 70)
