"""
Paper 9: Yang-Mills Mass Gap - Commensurability Analysis
========================================================
Large-L extension with exact analysis_35 operator.
Tests whether gap oscillates with Coxeter period h(E6)=12.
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
print("YANG-MILLS MASS GAP -- COMMENSURABILITY ANALYSIS")
print("Large-L extension with exact analysis_35 operator")
print("=" * 70)

# -- Architecture Constants ------------------------------------------------
OMEGA_EISEN = np.exp(2j * np.pi / 3)
UNIT_VECTORS_AB = [(1, 0), (-1, 0), (0, 1), (0, -1), (-1, -1), (1, 1)]
XI = 3.0
PHI = 1.0 / 6.0
COXETER_H = 12
R_INF = 1.4793
THRESHOLD = 4.0 / 3.0

OUT = "C:/Users/selin/merkabit_results/yang_mills"


# -- EisensteinTorus (exact copy from analysis_35) -------------------------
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


def compute_gap_and_radius(L):
    """Compute spectral gap and radius for a given L."""
    t0 = time.time()
    torus = EisensteinTorus(L)
    u, v, omega = assign_spinors_geometric(torus)
    M = build_M(torus, u, v, omega)
    eigs = np.linalg.eigvalsh(M)
    t1 = time.time()

    abs_eigs = np.abs(eigs)
    nonzero = abs_eigs[abs_eigs > 1e-10]
    gap = np.min(nonzero) if len(nonzero) > 0 else 0.0
    R_L = np.max(abs_eigs)
    n_above_thresh = np.sum(abs_eigs > THRESHOLD)
    n_above_Rinf = np.sum(abs_eigs > R_INF)

    return {
        'L': L, 'N': L*L, 'gap': gap, 'R': R_L,
        'eigs': eigs, 'abs_eigs': abs_eigs,
        'n_above_thresh': n_above_thresh,
        'n_above_Rinf': n_above_Rinf,
        'time': t1 - t0,
        'L_mod_12': L % 12,
        'L_mod_6': L % 6,
        'L_div_h': L / COXETER_H,
    }


# -- COMPUTE ALL SIZES ----------------------------------------------------
print("\n" + "=" * 70)
print("Computing eigenvalues for all lattice sizes...")
print("=" * 70)

# All sizes to compute fresh (including previously known ones for consistency)
all_sizes = [6, 9, 12, 15, 18, 21, 24, 27, 30, 33, 36, 39, 42, 45, 48]

# Try to extend further if memory allows
extended_sizes = [51, 54, 57, 60]

all_results = {}

print(f"\n{'L':>4} {'N':>6} {'Gap':>14} {'R(L)':>10} "
      f"{'L%12':>5} {'L/h':>6} {'Time':>8}")
print("-" * 60)

for L in all_sizes:
    try:
        r = compute_gap_and_radius(L)
        all_results[L] = r
        print(f"{L:>4} {L*L:>6} {r['gap']:>14.10f} {r['R']:>10.6f} "
              f"{L%12:>5} {L/COXETER_H:>6.2f} {r['time']:>7.1f}s")
    except MemoryError:
        print(f"{L:>4} {L*L:>6} -- MEMORY ERROR -- stopping")
        break
    except Exception as e:
        print(f"{L:>4} {L*L:>6} -- ERROR: {e}")
        break

# Try extended sizes
for L in extended_sizes:
    if L in all_results:
        continue
    try:
        r = compute_gap_and_radius(L)
        all_results[L] = r
        print(f"{L:>4} {L*L:>6} {r['gap']:>14.10f} {r['R']:>10.6f} "
              f"{L%12:>5} {L/COXETER_H:>6.2f} {r['time']:>7.1f}s")
    except (MemoryError, Exception) as e:
        print(f"{L:>4} -- stopped ({type(e).__name__})")
        break

# -- ANALYSIS A: COMMENSURABILITY -----------------------------------------
print("\n" + "=" * 70)
print("ANALYSIS A: Commensurability Families (L mod 12)")
print("=" * 70)

fam_data = {
    0:  {'label': 'L = 0 mod 12 (exact Coxeter)', 'color': 'red',    'marker': 'o'},
    6:  {'label': 'L = 6 mod 12 (half-Coxeter)',   'color': 'blue',   'marker': 's'},
    3:  {'label': 'L = 3 mod 12',                   'color': 'green',  'marker': '^'},
    9:  {'label': 'L = 9 mod 12',                   'color': 'purple', 'marker': 'D'},
}

family_extrapolations = {}

for mod_val, info in fam_data.items():
    members = {L: r for L, r in all_results.items() if L % 12 == mod_val}
    if not members:
        continue
    Ls = sorted(members.keys())
    gaps_fam = [members[L]['gap'] for L in Ls]
    radii_fam = [members[L]['R'] for L in Ls]

    print(f"\n  {info['label']}:")
    print(f"  {'L':>5} {'Gap':>14} {'R(L)':>10} {'Gap/R':>12}")
    for L, g, R in zip(Ls, gaps_fam, radii_fam):
        ratio = g/R if R > 0 else 0
        print(f"  {L:>5} {g:>14.10f} {R:>10.6f} {ratio:>12.10f}")

    if len(Ls) >= 3:
        inv_L = 1.0 / np.array(Ls)
        gaps_arr = np.array(gaps_fam)
        mask = gaps_arr > 1e-12
        if mask.sum() >= 2:
            coeffs = np.polyfit(inv_L[mask], gaps_arr[mask], 1)
            Delta_inf = coeffs[1]
            family_extrapolations[mod_val] = Delta_inf
            print(f"  -> Extrapolated Delta_inf = {Delta_inf:.10f}")

# -- ANALYSIS B: GAP ENVELOPE ---------------------------------------------
print("\n" + "=" * 70)
print("ANALYSIS B: Gap Envelope")
print("=" * 70)

all_Ls = sorted(all_results.keys())
all_gaps = [all_results[L]['gap'] for L in all_Ls]
all_radii = [all_results[L]['R'] for L in all_Ls]

# Find local maxima of the gap (envelope)
envelope_Ls = []
envelope_gaps = []
for i in range(1, len(all_gaps)-1):
    if all_gaps[i] >= all_gaps[i-1] and all_gaps[i] >= all_gaps[i+1]:
        envelope_Ls.append(all_Ls[i])
        envelope_gaps.append(all_gaps[i])

# Also include first and last if they are maxima
if len(all_gaps) >= 2:
    if all_gaps[0] >= all_gaps[1]:
        envelope_Ls.insert(0, all_Ls[0])
        envelope_gaps.insert(0, all_gaps[0])
    if all_gaps[-1] >= all_gaps[-2]:
        envelope_Ls.append(all_Ls[-1])
        envelope_gaps.append(all_gaps[-1])

print(f"\nLocal maxima (gap envelope):")
for L, g in zip(envelope_Ls, envelope_gaps):
    print(f"  L={L:3d}: gap = {g:.10f}")

envelope_inf = None
coeffs_env = None
if len(envelope_Ls) >= 3:
    inv_env = 1.0 / np.array(envelope_Ls)
    env_arr = np.array(envelope_gaps)
    coeffs_env = np.polyfit(inv_env, env_arr, 1)
    envelope_inf = coeffs_env[1]
    print(f"\n  Linear envelope extrapolation: Delta_envelope(inf) = {envelope_inf:.10f}")

    # Also power law
    log_env_L = np.log(np.array(envelope_Ls))
    log_env_g = np.log(env_arr[env_arr > 0])
    if len(log_env_g) >= 2:
        env_slope, env_int = np.polyfit(log_env_L[:len(log_env_g)], log_env_g, 1)
        print(f"  Power law envelope: gap_env ~ L^{env_slope:.4f}")

# -- ANALYSIS C: NORMALISED GAP -------------------------------------------
print("\n" + "=" * 70)
print("ANALYSIS C: Gap/R(L) -- Fractional Mass Gap")
print("=" * 70)

print(f"\n  {'L':>5} {'Gap':>14} {'R(L)':>10} {'Gap/R':>14} {'L%12':>5}")
norm_gaps = []
for L in all_Ls:
    g = all_results[L]['gap']
    R = all_results[L]['R']
    ratio = g/R if R > 0 else 0
    norm_gaps.append(ratio)
    print(f"  {L:>5} {g:>14.10f} {R:>10.6f} {ratio:>14.10f} {L%12:>5}")

# -- ANALYSIS D: COXETER PERIOD TEST --------------------------------------
print("\n" + "=" * 70)
print("ANALYSIS D: Coxeter Period Test")
print("=" * 70)

mult12 = [L for L in all_Ls if L % 12 == 0]
half12 = [L for L in all_Ls if L % 12 == 6]
mod3   = [L for L in all_Ls if L % 12 == 3]
mod9   = [L for L in all_Ls if L % 12 == 9]

for label, family in [("L = 0 mod 12", mult12), ("L = 6 mod 12", half12),
                       ("L = 3 mod 12", mod3), ("L = 9 mod 12", mod9)]:
    if family:
        avg = np.mean([all_results[L]['gap'] for L in family])
        med = np.median([all_results[L]['gap'] for L in family])
        print(f"  {label}: mean gap = {avg:.10f}, median = {med:.10f}  (n={len(family)})")

# Also test: does gap at L divisible by 3 differ from non-divisible?
div3 = [L for L in all_Ls if L % 3 == 0]
nondiv3 = [L for L in all_Ls if L % 3 != 0]
if div3 and nondiv3:
    avg_d3 = np.mean([all_results[L]['gap'] for L in div3])
    avg_nd3 = np.mean([all_results[L]['gap'] for L in nondiv3])
    print(f"\n  L divisible by 3: mean gap = {avg_d3:.10f} (n={len(div3)})")
    print(f"  L not div by 3:   mean gap = {avg_nd3:.10f} (n={len(nondiv3)})")

# -- FIGURES ---------------------------------------------------------------
fig, axes = plt.subplots(2, 3, figsize=(18, 10))
fig.suptitle('Yang-Mills Mass Gap -- Commensurability Analysis\n'
             f'Merkabit Operator on Eisenstein Torus (h(E6)={COXETER_H}, R_inf={R_INF})',
             fontsize=13, fontweight='bold')

# Panel 1: Gap vs L with commensurability coloring
ax = axes[0, 0]
colors_mod = {0: 'red', 6: 'blue', 3: 'green', 9: 'purple'}
for L in all_Ls:
    g = all_results[L]['gap']
    mod = L % 12
    if mod in colors_mod:
        color = colors_mod[mod]
    else:
        color = 'black'
    ax.semilogy(L, g, 'o', color=color, markersize=8)
for mod_val, info in fam_data.items():
    ax.semilogy([], [], 'o', color=info['color'], label=info['label'])
ax.set_xlabel('L')
ax.set_ylabel('Spectral gap (log scale)')
ax.set_title('Gap vs L (colored by L mod 12)')
ax.legend(fontsize=7)
ax.grid(True, alpha=0.3)
for k in range(1, 7):
    ax.axvline(x=k*COXETER_H, color='gray', linestyle=':', alpha=0.4)

# Panel 2: Gap by family
ax = axes[0, 1]
for mod_val, info in fam_data.items():
    members = {L: r for L, r in all_results.items() if L % 12 == mod_val}
    if len(members) < 2:
        continue
    Ls_fam = sorted(members.keys())
    gaps_fam = [members[L]['gap'] for L in Ls_fam]
    ax.semilogy(Ls_fam, gaps_fam, info['marker'] + '-',
                color=info['color'], markersize=7, linewidth=2,
                label=info['label'].split('(')[0])
ax.set_xlabel('L')
ax.set_ylabel('Spectral gap (log scale)')
ax.set_title('Gap by Commensurability Family')
ax.legend(fontsize=8)
ax.grid(True, alpha=0.3)

# Panel 3: Normalised gap
ax = axes[0, 2]
ax.semilogy(all_Ls, norm_gaps, 'ms-', markersize=7, linewidth=2)
ax.set_xlabel('L')
ax.set_ylabel('Gap / R(L)')
ax.set_title('Normalised Gap (Gap/R)')
ax.grid(True, alpha=0.3)

# Panel 4: Spectral radius convergence
ax = axes[1, 0]
ax.plot(all_Ls, all_radii, 'b^-', markersize=7, linewidth=2)
ax.axhline(y=R_INF, color='orange', linestyle='--', linewidth=2,
           label=f'R_inf = {R_INF}')
ax.axhline(y=THRESHOLD, color='red', linestyle=':', linewidth=1.5,
           label='Threshold 4/3')
for k in range(1, 7):
    ax.axvline(x=k*COXETER_H, color='gray', linestyle=':', alpha=0.4)
ax.set_xlabel('L')
ax.set_ylabel('Spectral radius R(L)')
ax.set_title('Spectral Radius (grey: multiples of h=12)')
ax.legend(fontsize=9)
ax.grid(True, alpha=0.3)

# Panel 5: Gap envelope
ax = axes[1, 1]
ax.semilogy(all_Ls, all_gaps, 'ko-', markersize=5, linewidth=1.5,
            alpha=0.5, label='Gap')
if envelope_Ls:
    ax.semilogy(envelope_Ls, envelope_gaps, 'r^-', markersize=10,
                linewidth=2, label='Envelope (local maxima)')
    if coeffs_env is not None and len(envelope_Ls) >= 2:
        inv_env_arr = 1.0 / np.array(envelope_Ls)
        x_fit = np.linspace(min(inv_env_arr)*0.5, max(inv_env_arr)*1.2, 200)
        y_fit = np.polyval(coeffs_env, x_fit)
        valid = (x_fit > 0) & (y_fit > 1e-12)
        if valid.sum() > 0:
            ax.semilogy(1.0/x_fit[valid], y_fit[valid], 'r--', alpha=0.5,
                       label=f'Envelope fit')
ax.set_xlabel('L')
ax.set_ylabel('Spectral gap (log scale)')
ax.set_title('Gap with Envelope Fit')
ax.legend(fontsize=8)
ax.grid(True, alpha=0.3)

# Panel 6: Gap vs L/h
ax = axes[1, 2]
Lh_vals = [all_results[L]['L_div_h'] for L in all_Ls]
for L, Lh, g in zip(all_Ls, Lh_vals, all_gaps):
    mod = L % 12
    color = colors_mod.get(mod, 'black')
    ax.semilogy(Lh, g, 'o', color=color, markersize=8)
ax.set_xlabel('L / h(E6) = L/12')
ax.set_ylabel('Spectral gap (log scale)')
ax.set_title('Gap vs L in Coxeter Units')
ax.grid(True, alpha=0.3)
for k in range(1, 7):
    ax.axvline(x=k, color='gray', linestyle=':', alpha=0.5)

plt.tight_layout()
figpath = OUT + "/yang_mills_commensurability.png"
plt.savefig(figpath, dpi=150, bbox_inches='tight')
plt.close()
print(f"\n  Figure saved: {figpath}")

# -- VERDICT ---------------------------------------------------------------
print("\n" + "=" * 70)
print("VERDICT -- Yang-Mills Mass Gap Commensurability Analysis")
print("=" * 70)

print(f"\n  DATA SUMMARY:")
print(f"  L range: {min(all_Ls)} to {max(all_Ls)}")
print(f"  Total sizes computed: {len(all_results)}")
print(f"  Sizes L = 0 mod 12: {[L for L in all_Ls if L%12==0]}")
print(f"  Sizes L = 6 mod 12: {[L for L in all_Ls if L%12==6]}")
print(f"  Sizes L = 3 mod 12: {[L for L in all_Ls if L%12==3]}")
print(f"  Sizes L = 9 mod 12: {[L for L in all_Ls if L%12==9]}")

print(f"\n  SPECTRAL RADIUS: R -> {R_INF}")

if family_extrapolations:
    print(f"\n  FAMILY EXTRAPOLATIONS:")
    for mod_val, delta in family_extrapolations.items():
        info = fam_data.get(mod_val, {'label': f'mod {mod_val}'})
        status = "NONZERO" if delta > 1e-5 else ("NEAR ZERO" if delta > -1e-5 else "NEGATIVE")
        print(f"    {info['label']}: Delta_inf = {delta:.10f} [{status}]")

if envelope_inf is not None:
    print(f"\n  ENVELOPE: Delta_inf = {envelope_inf:.10f}")
    if envelope_inf > 1e-5:
        print(f"  -> MASS GAP CANDIDATE: envelope does not close")
    elif envelope_inf > -1e-5:
        print(f"  -> INCONCLUSIVE: envelope near zero")
    else:
        print(f"  -> GAPLESS: envelope closes to zero")

print("\n" + "=" * 70)
print("COMMENSURABILITY ANALYSIS COMPLETE")
print("=" * 70)
