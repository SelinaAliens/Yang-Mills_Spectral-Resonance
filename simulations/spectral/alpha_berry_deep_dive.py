"""
alpha_berry_deep_dive.py -- Corrected Gate Implementation
=========================================================
From the paper (Section 4.2, 4.8):
  - 4 active gates: R (rotation), T (transfer), F (frequency), S (substrate)
  - Each has a dual counterpart (forward/inverse spinor) = 8 ops = cube vertices
  - P is the CLOSURE DETECTOR: always last, never absent
  - Master sequence: S -> R -> T -> F -> P  (P closes the pentachoron)

Scaling to the lattice:
  - 1 dual cube = 8 gate ops = 4 active + 4 duals
  - Z3 of Eisenstein requires 3 cubes for lattice closure
  - 3 x 8 = 24 = |P24| = spinor period
  - Gap = 1/24 = 1/(spinor period)

KEY CORRECTION: P is the last gate to close. It detects whether
the cycle achieved closure. It reads the Berry phase accumulated
by R, T, F, S over their cycle. P is NEVER absent.
"""
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

OUT = "C:/Users/selin/merkabit_results/yang_mills"

COXETER_H = 12
RANK_E6 = 6
DIM_E6 = 78
NUM_ACTIVE_GATES = 4   # R, T, F, S
SPINOR_PERIOD = 24     # 3 cubes x 8 = |P24|
CUBE_SIZE = 8
N_CUBES = 3

print("=" * 70)
print("ALPHA BERRY DEEP DIVE -- CORRECTED GATES")
print("P = closure detector, always last, never absent")
print("3 dual cubes x 8 = 24 = spinor period")
print("=" * 70)


# -- State ------------------------------------------------------------------
class MerkabitState:
    def __init__(self, u, v, omega=0.0):
        self.u = np.array(u, dtype=complex)
        self.v = np.array(v, dtype=complex)
        self.omega = omega

    def normalise(self):
        nu = np.linalg.norm(self.u)
        nv = np.linalg.norm(self.v)
        if nu > 1e-15: self.u /= nu
        if nv > 1e-15: self.v /= nv
        return self

    def copy(self):
        return MerkabitState(self.u.copy(), self.v.copy(), self.omega)


# -- Gate definitions (from paper Section 4.2) ------------------------------

def gate_R(state, theta):
    """R -- Rotation: SU(2) rotation, changes spinor orientation.
    SYMMETRIC: same matrix on u and v (preserves relative phase)."""
    c, s = np.cos(theta / 2), -1j * np.sin(theta / 2)
    R = np.array([[c, s], [s, c]], dtype=complex)
    return MerkabitState(R @ state.u, R @ state.v, state.omega)


def gate_T(state, theta):
    """T -- Transfer: amplitude exchange between forward/inverse.
    ANTISYMMETRIC: Ry(theta) on u, Ry(-theta) on v."""
    c, s = np.cos(theta / 2), np.sin(theta / 2)
    Tf = np.array([[c, -s], [s, c]], dtype=complex)
    Ti = np.array([[c, s], [-s, c]], dtype=complex)
    return MerkabitState(Tf @ state.u, Ti @ state.v, state.omega)


def gate_F(state, delta_omega):
    """F -- Frequency: shifts oscillation rate.
    ANTISYMMETRIC in phase: opposite sign on u vs v."""
    phase = np.exp(1j * delta_omega)
    return MerkabitState(phase * state.u, np.conj(phase) * state.v,
                         state.omega + delta_omega)


def gate_S(state, theta):
    """S -- Substrate: coupling/grounding gate. Rz rotation.
    SYMMETRIC: same matrix on both spinors."""
    R = np.diag([np.exp(-1j * theta / 2), np.exp(1j * theta / 2)])
    return MerkabitState(R @ state.u, R @ state.v, state.omega)


def gate_P(state, phi):
    """P -- Phase: inter-spinor phase, CLOSURE DETECTOR.
    ASYMMETRIC: conjugate phases on u vs v.
    Always applied LAST. Never absent.
    Reads the Berry phase accumulated by R, T, F, S."""
    Pf = np.diag([np.exp(1j * phi / 2), np.exp(-1j * phi / 2)])
    Pi = np.diag([np.exp(-1j * phi / 2), np.exp(1j * phi / 2)])
    return MerkabitState(Pf @ state.u, Pi @ state.v, state.omega)


# -- Corrected ouroboros step -----------------------------------------------

def ouroboros_step(state, step_index, theta=2 * np.pi / SPINOR_PERIOD, A=0.5):
    """One step of the corrected ouroboros cycle.

    Master sequence per step: S -> R -> T -> F -> P
    The absent gate cycles through {S, R, T, F} with period 4.
    P is NEVER absent -- it closes the pentachoron every step.

    Over 24 steps: each gate is absent exactly 6 times.
    3 cubes of 8 steps each.
    """
    k = step_index
    absent = k % NUM_ACTIVE_GATES  # 0=S, 1=R, 2=T, 3=F

    # Coxeter modulation (period 12)
    omega_k = 2 * np.pi * k / COXETER_H
    base = theta

    s = state.copy()

    # S -> R -> T -> F -> P  (paper master sequence)
    # Each gate with triality modulation (120-degree offsets)

    # S -- Substrate (absent when absent==0)
    if absent != 0:
        s_angle = base * (1.0 + A * np.cos(omega_k))
        s = gate_S(s, s_angle)

    # R -- Rotation (absent when absent==1)
    if absent != 1:
        r_angle = base * (1.0 + A * np.cos(omega_k + 2 * np.pi / 3))
        s = gate_R(s, r_angle)

    # T -- Transfer (absent when absent==2)
    if absent != 2:
        t_angle = base * (1.0 + A * np.cos(omega_k + 4 * np.pi / 3))
        s = gate_T(s, t_angle)

    # F -- Frequency (absent when absent==3)
    if absent != 3:
        f_angle = base * (1.0 + A * np.cos(omega_k + np.pi))
        s = gate_F(s, f_angle)

    # P -- Closure detector: ALWAYS applied, ALWAYS LAST
    s = gate_P(s, base)

    s.normalise()
    return s


# -- Berry phase computation ------------------------------------------------

def compute_berry_phase(states):
    n = len(states)
    gamma_u = gamma_v = gamma_full = 0.0
    fidelities = []
    for k in range(n):
        k_next = (k + 1) % n
        ov_u = np.vdot(states[k].u, states[k_next].u)
        ov_v = np.vdot(states[k].v, states[k_next].v)
        gamma_u += np.angle(ov_u)
        gamma_v += np.angle(ov_v)
        gamma_full += np.angle(ov_u * ov_v)
        fidelities.append(abs(ov_u * ov_v))
    return {
        'gamma_u': -gamma_u, 'gamma_v': -gamma_v,
        'gamma_full': -gamma_full,
        'mean_fidelity': np.mean(fidelities),
    }


def run_cycle(n_steps, A=0.5, substeps=1):
    u0 = np.array([1.0, 0.0], dtype=complex)
    v0 = np.array([0.0, 1.0], dtype=complex)
    state = MerkabitState(u0, v0, 0.0)

    theta = 2 * np.pi / n_steps
    states = [state.copy()]
    s = state.copy()

    for k in range(n_steps):
        if substeps == 1:
            s = ouroboros_step(s, k, theta, A)
        else:
            sub_theta = theta / substeps
            for sub in range(substeps):
                s = ouroboros_step(s, k, sub_theta, A)
        states.append(s.copy())

    closure = abs(np.vdot(states[0].u, states[-1].u) *
                  np.vdot(states[0].v, states[-1].v))
    bp = compute_berry_phase(states[:-1])
    bp['closure'] = closure
    return bp, states


# ======================================================================
# TEST 1: 24-step spinor period (3 dual cubes)
# ======================================================================
print("\n" + "=" * 70)
print("TEST 1: Berry phase -- 24-step spinor period")
print("=" * 70)

bp24, st24 = run_cycle(24, A=0.5)
prod24 = abs(bp24['gamma_v']) * DIM_E6 / np.pi

print(f"\n  gamma_u/pi     = {bp24['gamma_u']/np.pi:.8f}")
print(f"  gamma_v/pi     = {bp24['gamma_v']/np.pi:.8f}")
print(f"  gamma_full/pi  = {bp24['gamma_full']/np.pi:.8f}")
print(f"  closure        = {bp24['closure']:.8f}")
print(f"\n  |gamma_v|/pi * 78 = {prod24:.6f}  (target: 144)")

# Also 12-step (observable period)
bp12, _ = run_cycle(12, A=0.5)
prod12 = abs(bp12['gamma_v']) * DIM_E6 / np.pi
print(f"\n  12-step: |gamma_v|/pi * 78 = {prod12:.6f}")


# ======================================================================
# TEST 2: Continuum limit
# ======================================================================
print("\n" + "=" * 70)
print("TEST 2: Continuum limit (substeps -> infinity)")
print("=" * 70)

substep_values = [1, 2, 4, 8, 16, 32, 64, 128]

print(f"\n  {'Sub':>6} {'gamma_v/pi':>14} {'|gv|*78/pi':>12} "
      f"{'Diff 144':>10} {'Closure':>10}")
print("  " + "-" * 55)

cont_prods = []
for ns in substep_values:
    bp, _ = run_cycle(24, A=0.5, substeps=ns)
    p = abs(bp['gamma_v']) * DIM_E6 / np.pi
    cont_prods.append(p)
    print(f"  {ns:>6} {bp['gamma_v']/np.pi:>14.8f} {p:>12.6f} "
          f"{p - 144:>10.6f} {bp['closure']:>10.6f}")


# ======================================================================
# TEST 3: Modulation amplitude scan
# ======================================================================
print("\n" + "=" * 70)
print("TEST 3: Berry phase vs modulation amplitude A")
print("=" * 70)

A_vals = np.linspace(0.0, 1.0, 101)
prods_A = []
best_A = 0.0
best_diff = 999.0

for A in A_vals:
    bp, _ = run_cycle(24, A=A)
    p = abs(bp['gamma_v']) * DIM_E6 / np.pi
    prods_A.append(p)
    d = abs(p - 144)
    if d < best_diff:
        best_diff = d
        best_A = A

# Fine search
A_fine = np.linspace(max(0, best_A - 0.02), min(1, best_A + 0.02), 401)
for A in A_fine:
    bp, _ = run_cycle(24, A=A)
    p = abs(bp['gamma_v']) * DIM_E6 / np.pi
    d = abs(p - 144)
    if d < best_diff:
        best_diff = d
        best_A = A

bp_best, _ = run_cycle(24, A=best_A)
prod_best = abs(bp_best['gamma_v']) * DIM_E6 / np.pi

print(f"\n  Best A = {best_A:.8f}")
print(f"  |gamma_v|*78/pi = {prod_best:.8f}")
print(f"  Diff from 144 = {abs(prod_best - 144):.8f}")

# Architectural candidates for A
arch = {
    '1/pi':       1 / np.pi,
    '1/3':        1 / 3,
    '1/6 = Phi':  1 / 6,
    '1/h = 1/12': 1 / COXETER_H,
    '1/2':        0.5,
    '1/4':        0.25,
    '2/h = 1/6':  2 / COXETER_H,
    'best':       best_A,
}

print(f"\n  Architectural A values:")
print(f"  {'Name':>14} {'A':>10} {'|gv|*78/pi':>12} {'Diff':>10}")
for name, A in arch.items():
    bp, _ = run_cycle(24, A=A)
    p = abs(bp['gamma_v']) * DIM_E6 / np.pi
    print(f"  {name:>14} {A:>10.6f} {p:>12.6f} {abs(p - 144):>10.6f}")


# ======================================================================
# TEST 4: Cube decomposition
# ======================================================================
print("\n" + "=" * 70)
print("TEST 4: Cube decomposition -- 3 x 8 = 24")
print("=" * 70)

_, st = run_cycle(24, A=0.5)

for cube in range(3):
    start = cube * 8
    gamma_cube = 0.0
    for k in range(8):
        ov_v = np.vdot(st[start + k].v, st[start + k + 1].v)
        gamma_cube -= np.angle(ov_v)
    p = abs(gamma_cube) * DIM_E6 / np.pi
    print(f"  Cube {cube} (steps {start}-{start+7}): "
          f"gamma_v/pi = {gamma_cube/np.pi:.8f}, "
          f"|gv|*78/pi = {p:.4f} (target 48.0 = 144/3)")


# ======================================================================
# TEST 5: Per-step Berry phase vs 1/24
# ======================================================================
print("\n" + "=" * 70)
print("TEST 5: Does Berry phase per step = 1/24?")
print("=" * 70)

_, st = run_cycle(24, A=best_A)
per_step = []
for k in range(24):
    ov_v = np.vdot(st[k].v, st[k + 1].v)
    per_step.append(-np.angle(ov_v))

total = sum(per_step)
mean_per_step = total / 24
print(f"\n  Total gamma_v = {total:.8f}")
print(f"  Per step mean = {mean_per_step:.8f}")
print(f"  Per step mean / pi = {mean_per_step/np.pi:.8f}")
print(f"  Target: 1/24 = {1/24:.8f}")
print(f"  Ratio: {mean_per_step / (np.pi/24):.8f}")


# ======================================================================
# TEST 6: Why 24 is forced
# ======================================================================
print("\n" + "=" * 70)
print("TEST 6: The topological argument")
print("=" * 70)

print(f"""
  24 appears five independent ways:

  1. SU(2) double cover: 2 x h(E6) = 2 x 12 = 24
  2. Binary tetrahedral: |P24| = |SL(2,3)| = 24
  3. Three dual cubes: Z3 x 8 = 3 x 8 = 24
  4. Klein quartic faces: 24 heptagonal faces
  5. 24-cell vertices: unique self-dual 4-polytope

  Mass gap = 1/24 = 1/(spinor period)
           = 7/168 = |Z7|/|PSL(2,7)|
           = 1/(2h) = half-Coxeter

  In physical units:
  m = v/h^2 = 246.22/144 = 1.710 GeV (0.01%)
""")


# ======================================================================
# FIGURE
# ======================================================================
fig, axes = plt.subplots(1, 3, figsize=(15, 5))
fig.suptitle('Berry Phase Deep Dive: P = Closure Detector (Never Absent)\n'
             '3 Dual Cubes x 8 = 24 = |P24| = Spinor Period',
             fontsize=12, fontweight='bold')

ax = axes[0]
ax.plot(A_vals, prods_A, 'b-', linewidth=2)
ax.axhline(y=144, color='red', linestyle='--', linewidth=2, label='144')
ax.axvline(x=best_A, color='green', linestyle=':', label=f'Best A={best_A:.3f}')
ax.axvline(x=0.5, color='orange', linestyle=':', label='A=0.5')
ax.set_xlabel('Modulation amplitude A')
ax.set_ylabel('|gamma_v|/pi * 78')
ax.set_title('Berry phase product vs A')
ax.legend(fontsize=8)
ax.grid(True, alpha=0.3)

ax = axes[1]
colors = ['#d62728'] * 8 + ['#1f77b4'] * 8 + ['#2ca02c'] * 8
ax.bar(range(24), per_step, color=colors, alpha=0.7)
ax.set_xlabel('Step')
ax.set_ylabel('Berry connection')
ax.set_title('Per-step phase (3 cubes)')
for b in [7.5, 15.5]:
    ax.axvline(x=b, color='black', linestyle='--', alpha=0.5)
ax.grid(True, alpha=0.3)

ax = axes[2]
ax.semilogx(substep_values, cont_prods, 'ro-', markersize=8, linewidth=2)
ax.axhline(y=144, color='red', linestyle='--', linewidth=2, label='144')
ax.set_xlabel('Substeps')
ax.set_ylabel('|gamma_v|/pi * 78')
ax.set_title('Continuum limit')
ax.legend()
ax.grid(True, alpha=0.3)

plt.tight_layout()
figpath = OUT + "/alpha_berry_deep_dive.png"
plt.savefig(figpath, dpi=150, bbox_inches='tight')
plt.close()
print(f"\n  Figure saved: {figpath}")

print("\n" + "=" * 70)
print("DEEP DIVE COMPLETE")
print("=" * 70)
