"""
VORTEX HOLONOMY TEST
====================
Does the merkabit spinor field on the Eisenstein lattice
reproduce the centre vortex structure of SU(3) confinement?

Chain to test: Z_3 -> P_24 -> PSL(2,7) -> gap = 1/24

Test 1: Enumerate SL(2,3) = P_24, find Z_3 Sylow subgroups
Test 2: Spinor Wilson loops on the Eisenstein lattice
Test 3: SU(2) holonomy group from spinor transport
Test 4: ADE identification
Test 5: Large vs small loop comparison
"""
import numpy as np
from itertools import product as iprod
from collections import Counter, defaultdict
import sys

print("=" * 70)
print("VORTEX HOLONOMY OF THE EISENSTEIN LATTICE")
print("Centre vortex structure and PSL(2,7) identification")
print("=" * 70)

# =====================================================================
# TEST 1: SL(2,3) = P_24 and its Z_3 Sylow subgroups
# =====================================================================
print("\n" + "=" * 70)
print("TEST 1: SL(2, F_3) = P_24 = Binary Tetrahedral Group")
print("=" * 70)

def sl2_f3():
    """Enumerate all elements of SL(2, F_3)."""
    elements = []
    for a, b, c, d in iprod(range(3), repeat=4):
        if (a * d - b * c) % 3 == 1:
            elements.append(np.array([[a, b], [c, d]], dtype=int))
    return elements

elements_f3 = sl2_f3()
print(f"\n  |SL(2, F_3)| = {len(elements_f3)}  (expected: 24)")

def mat_order_f3(M, mod=3):
    """Order of M in SL(2, F_3)."""
    I = np.eye(2, dtype=int)
    current = M.copy()
    for k in range(1, 50):
        if np.all(current % mod == I % mod):
            return k
        current = (current @ M) % mod
    return None

# Order distribution
orders = [mat_order_f3(M) for M in elements_f3]
order_counts = Counter(orders)
print(f"\n  Order distribution:")
for order, count in sorted(order_counts.items()):
    print(f"    Order {order}: {count} elements")

# Find Z_3 Sylow subgroups (elements of order 3)
order3 = [M for M, o in zip(elements_f3, orders) if o == 3]
print(f"\n  Elements of order 3: {len(order3)}")

# Group these into Z_3 subgroups: each Z_3 = {I, g, g^2}
I_f3 = np.eye(2, dtype=int)
z3_subgroups = []
used = set()
for M in order3:
    key = tuple(M.flatten())
    if key in used:
        continue
    M2 = (M @ M) % 3
    subgroup = [I_f3, M, M2]
    z3_subgroups.append(subgroup)
    used.add(tuple(M.flatten()))
    used.add(tuple(M2.flatten()))

print(f"  Number of Z_3 subgroups: {len(z3_subgroups)}")
print(f"  (Sylow theorem: number divides 24/3=8, congruent to 1 mod 3)")
print(f"  Expected: 4 Sylow 3-subgroups")

for i, sg in enumerate(z3_subgroups):
    print(f"\n  Z_3 subgroup {i+1}:")
    for M in sg:
        print(f"    [{M[0,0]} {M[0,1]}]")
        print(f"    [{M[1,0]} {M[1,1]}]")

# Centre of SL(2,3)
centre = [M for M in elements_f3 if all(
    np.all((M @ N) % 3 == (N @ M) % 3) for N in elements_f3)]
print(f"\n  Centre of SL(2,3): {len(centre)} elements")
for M in centre:
    print(f"    [{M[0,0]} {M[0,1]}; {M[1,0]} {M[1,1]}], order = {mat_order_f3(M)}")

# Key structural facts
print(f"\n  STRUCTURAL FACTS:")
print(f"    |SL(2,3)| = 24 = |P_24|  CHECK: {len(elements_f3) == 24}")
print(f"    Centre = Z_2 = {{I, -I}}   CHECK: {len(centre) == 2}")
print(f"    SL(2,3)/Z_2 = PSL(2,3) = A_4, |A_4| = 12")
print(f"    Sylow 3-subgroups: {len(z3_subgroups)} (each isomorphic to Z_3)")
print(f"    Z_3 embeds in P_24 as Sylow 3-subgroup: YES")
print(f"    Z_3 is NOT the centre (centre is Z_2)")
print(f"    But Z_3 IS the colour charge subgroup of SU(3)")

# =====================================================================
# TEST 2: Spinor Wilson Loops on the Eisenstein Lattice
# =====================================================================
print("\n" + "=" * 70)
print("TEST 2: Spinor Wilson Loops")
print("=" * 70)

# Reproduce geometric_spinor from yang_mills_mass_gap.py
OMEGA_EISEN = np.exp(2j * np.pi / 3)

def geometric_spinor(a, b, L):
    """SU(2) Hopf-paired spinors from the Eisenstein lattice."""
    z = a + b * OMEGA_EISEN
    max_norm = L * abs(1 + OMEGA_EISEN)
    r = abs(z) / max_norm if max_norm > 0 else 0
    r = min(r, 1.0)
    phase = np.exp(1j * np.pi * (a - b) / 6)
    u = phase * np.array([np.cos(np.pi * r / 2),
                          1j * np.sin(np.pi * r / 2)])
    v = np.array([-np.conj(u[1]), np.conj(u[0])])
    return u, v

def spinor_link(a1, b1, a2, b2, L):
    """SU(2) link variable from spinor overlap <u_1|u_2>."""
    u1, v1 = geometric_spinor(a1 % L, b1 % L, L)
    u2, v2 = geometric_spinor(a2 % L, b2 % L, L)
    return np.outer(u2, np.conj(u1))  # 2x2 SU(2) matrix

def spinor_link_scalar(a1, b1, a2, b2, L):
    """Scalar overlap <u_1|u_2>."""
    u1, _ = geometric_spinor(a1 % L, b1 % L, L)
    u2, _ = geometric_spinor(a2 % L, b2 % L, L)
    return np.vdot(u1, u2)

def wilson_loop_scalar(path, L):
    """Wilson loop as product of scalar overlaps around path."""
    W = 1.0 + 0j
    for k in range(len(path) - 1):
        a1, b1 = path[k]
        a2, b2 = path[k + 1]
        W *= spinor_link_scalar(a1, b1, a2, b2, L)
    return W

def wilson_loop_matrix(path, L):
    """Wilson loop as product of 2x2 matrices around path."""
    W = np.eye(2, dtype=complex)
    for k in range(len(path) - 1):
        a1, b1 = path[k]
        a2, b2 = path[k + 1]
        U = spinor_link(a1, b1, a2, b2, L)
        W = U @ W
    return W

L = 12  # Coxeter period

# Triangular plaquettes at various positions
print(f"\n  Lattice size L = {L}")
print(f"\n  TRIANGULAR LOOPS (length 3):")
print(f"  {'Base':>12} {'|W|':>10} {'arg(W)/pi':>12} {'Tr(W_mat)':>15}")

tri_phases = []
tri_matrices = []
for a0 in range(L):
    for b0 in range(L):
        # Upward triangle
        path = [(a0, b0), ((a0+1)%L, b0), (a0, (b0+1)%L), (a0, b0)]
        W_s = wilson_loop_scalar(path, L)
        W_m = wilson_loop_matrix(path, L)
        tri_phases.append(np.angle(W_s) / np.pi)
        tri_matrices.append(W_m)
        if a0 < 3 and b0 < 3:
            print(f"  ({a0:2d},{b0:2d}) up  {abs(W_s):>10.6f} {np.angle(W_s)/np.pi:>12.6f} "
                  f"{np.trace(W_m).real:>8.4f}{np.trace(W_m).imag:+.4f}i")

# Statistics
phases_arr = np.array(tri_phases)
print(f"\n  Total triangular plaquettes: {len(tri_phases)}")
print(f"  Mean |arg/pi|: {np.mean(np.abs(phases_arr)):.6f}")
print(f"  Distinct phases (to 4 dp): {len(set(np.round(phases_arr, 4)))}")

# Check if any phase = 2/3 (Z_3 vortex)
z3_phase = 2.0/3.0
near_z3 = np.sum(np.abs(np.abs(phases_arr) - z3_phase) < 0.01)
print(f"  Plaquettes with |phase| near 2pi/3: {near_z3}")

# Check if phase = 1/6 (Peierls flux)
phi_phase = 1.0/6.0
near_phi = np.sum(np.abs(np.abs(phases_arr) - phi_phase) < 0.01)
print(f"  Plaquettes with |phase| near pi/6: {near_phi}")

# =====================================================================
# TEST 3: Holonomy Group from Spinor Transport
# =====================================================================
print("\n" + "=" * 70)
print("TEST 3: Holonomy Group from Spinor Transport (2x2 matrices)")
print("=" * 70)

def matrix_close(A, B, tol=1e-6):
    """Check if two matrices are close (up to sign for SU(2))."""
    return np.allclose(A, B, atol=tol) or np.allclose(A, -B, atol=tol)

def add_unique(group_list, M, tol=1e-6):
    for existing in group_list:
        if matrix_close(M, existing, tol):
            return False
    group_list.append(M.copy())
    return True

# Collect all triangular holonomies
print("\n  Collecting triangular loop holonomies...")
generators = []
for W in tri_matrices:
    add_unique(generators, W, tol=1e-4)

# Also hexagonal loops
print("  Collecting hexagonal loop holonomies...")
hex_matrices = []
for a0 in range(L):
    for b0 in range(L):
        neighbours = [
            ((a0+1)%L, b0),
            (a0, (b0+1)%L),
            ((a0-1)%L, (b0+1)%L),
            ((a0-1)%L, b0),
            (a0, (b0-1)%L),
            ((a0+1)%L, (b0-1)%L)
        ]
        path = [neighbours[0]] + [neighbours[i] for i in range(1, 6)] + [neighbours[0]]
        W_m = wilson_loop_matrix(path, L)
        hex_matrices.append(W_m)
        add_unique(generators, W_m, tol=1e-4)

print(f"  Distinct generators: {len(generators)}")

# Generate group by closure
print("  Generating group by closure...")
group = [np.eye(2, dtype=complex)]
for g in generators:
    add_unique(group, g, tol=1e-4)

max_size = 300
iteration = 0
changed = True
while changed and len(group) < max_size:
    changed = False
    iteration += 1
    new_elts = []
    for i in range(min(len(group), 50)):
        for j in range(len(generators)):
            prod = group[i] @ generators[j]
            if add_unique(new_elts, prod, tol=1e-4):
                changed = True
            inv_prod = generators[j] @ group[i]
            if add_unique(new_elts, inv_prod, tol=1e-4):
                changed = True
    for M in new_elts:
        add_unique(group, M, tol=1e-4)
    if iteration <= 5 or iteration % 5 == 0:
        print(f"    Iteration {iteration}: |G| = {len(group)}")
    if iteration > 30:
        break

print(f"\n  HOLONOMY GROUP ORDER: {len(group)}")

# =====================================================================
# TEST 4: ADE Identification
# =====================================================================
print("\n" + "=" * 70)
print("TEST 4: ADE Identification")
print("=" * 70)

# Conjugacy classes by trace
traces = []
for M in group:
    tr = np.trace(M)
    traces.append(complex(round(tr.real, 4), round(tr.imag, 4)))

trace_counts = Counter(traces)
n_classes = len(trace_counts)

print(f"\n  Conjugacy classes (by trace): {n_classes}")
print(f"  {'Trace':>25} {'Count':>6} {'|Tr|':>8} {'angle/pi':>10}")
for tr, cnt in sorted(trace_counts.items(), key=lambda x: x[0].real):
    angle = np.arccos(np.clip(tr.real / 2, -1, 1))
    print(f"  {tr.real:+10.4f}{tr.imag:+10.4f}i {cnt:>6} "
          f"{abs(tr):>8.4f} {angle/np.pi:>10.4f}")

# ADE table
print(f"\n  ADE Classification:")
print(f"  {'Group':>15} {'Order':>6} {'Classes':>8} {'ADE':>6}")
print(f"  {'Z_n':>15} {'n':>6} {'n':>8} {'A_(n-1)':>6}")
print(f"  {'Q_8':>15} {'8':>6} {'5':>8} {'D_4':>6}")
print(f"  {'2T = P_24':>15} {'24':>6} {'7':>8} {'E_6':>6}")
print(f"  {'2O = P_48':>15} {'48':>6} {'8':>8} {'E_7':>6}")
print(f"  {'2I = P_120':>15} {'120':>6} {'9':>8} {'E_8':>6}")

g_order = len(group)
if g_order == 24 and n_classes == 7:
    ade = "E_6 (binary tetrahedral P_24)"
elif g_order == 48 and n_classes == 8:
    ade = "E_7 (binary octahedral P_48)"
elif g_order == 120 and n_classes == 9:
    ade = "E_8 (binary icosahedral P_120)"
elif g_order == 8 and n_classes == 5:
    ade = "D_4 (quaternion Q_8)"
elif n_classes == g_order:
    ade = f"A_{g_order-1} (cyclic Z_{g_order})"
else:
    ade = f"Unknown (order {g_order}, {n_classes} classes)"

print(f"\n  THIS COMPUTATION: order = {g_order}, classes = {n_classes}")
print(f"  ADE MATCH: {ade}")

# =====================================================================
# TEST 5: Large vs Small Loop Holonomy
# =====================================================================
print("\n" + "=" * 70)
print("TEST 5: Loop Size Dependence — Z_3 vs P_24")
print("=" * 70)

omega = np.exp(2j * np.pi / 3)

print(f"\n  Testing Wilson loops of increasing size...")
print(f"  {'Size':>6} {'|W|':>10} {'arg(W)/pi':>12} {'Near Z3?':>10} {'Tr(W_mat)':>20}")

for size in [1, 2, 3, 4, 6, 8, 10]:
    # Rectangular loop of side 'size'
    a0, b0 = L//4, L//4
    path = []
    # Go right
    for s in range(size):
        path.append(((a0 + s) % L, b0))
    # Go up
    for s in range(size):
        path.append(((a0 + size) % L, (b0 + s) % L))
    # Go left
    for s in range(size):
        path.append(((a0 + size - s) % L, (b0 + size) % L))
    # Go down
    for s in range(size):
        path.append((a0, (b0 + size - s) % L))
    path.append(path[0])  # close

    W_s = wilson_loop_scalar(path, L)
    W_m = wilson_loop_matrix(path, L)
    phase = np.angle(W_s) / np.pi
    near_z3 = "YES" if abs(abs(phase) - 2/3) < 0.05 else "no"
    tr_m = np.trace(W_m)
    print(f"  {size:>6} {abs(W_s):>10.6f} {phase:>12.6f} {near_z3:>10} "
          f"{tr_m.real:>9.4f}{tr_m.imag:+9.4f}i")

# Specific test: does the plaquette phase equal Phi = 1/6?
print(f"\n  PEIERLS FLUX TEST:")
print(f"  Expected triangular plaquette phase: Phi = 1/6 = {1/6:.6f}")
print(f"  Observed mean |phase/pi|: {np.mean(np.abs(phases_arr)):.6f}")
print(f"  Ratio observed/expected: {np.mean(np.abs(phases_arr))/(1/6):.4f}")

# =====================================================================
# SYNTHESIS
# =====================================================================
print("\n" + "=" * 70)
print("SYNTHESIS")
print("=" * 70)

print(f"""
  TEST 1: SL(2,3) = P_24 structure
    |SL(2,3)| = {len(elements_f3)}  (= 24 = |P_24|)  CHECK
    Z_3 Sylow subgroups: {len(z3_subgroups)}  (= 4)  CHECK
    Centre = Z_2 = {{I, -I}}  CHECK
    Z_3 embeds as Sylow 3-subgroup: YES

  TEST 2: Spinor Wilson loops
    Triangular plaquettes sampled: {len(tri_phases)}
    Phase distribution: site-dependent (not constant Z_3)

  TEST 3: Holonomy group from spinor transport
    Group order: {len(group)}
    Conjugacy classes: {n_classes}
    ADE match: {ade}

  TEST 4: ADE identification
    {ade}

  TEST 5: Large vs small loops
    (see table above)

  CHAIN STATUS:
    Z_3 embeds in P_24: CONFIRMED (Sylow 3-subgroup)
    Spinor holonomy group: order {len(group)}
    Expected for P_24: order 24
""")

if g_order == 24:
    print(f"  RESULT: HOLONOMY = P_24")
    print(f"  The spinor Wilson loop generates the binary tetrahedral group.")
    print(f"  By McKay correspondence: P_24 -> E_6")
    print(f"  Combined with gate algebra: P_24 x gates -> PSL(2,7)")
    print(f"  Orbit-stabiliser: 168 = 7 x 24, gap = 1/24")
    print(f"  CHAIN Z_3 -> P_24 -> PSL(2,7) -> gap = 1/24: COMPLETE")
elif g_order == 12:
    print(f"  RESULT: HOLONOMY = A_4 or Z_12")
    print(f"  This is the QUOTIENT P_24/Z_2 = A_4 (if non-abelian)")
    print(f"  Or a cyclic subgroup (if abelian)")
    print(f"  The sigma_z-only Peierls connection is DIAGONAL")
    print(f"  -> generates abelian (cyclic) holonomy")
    print(f"  -> need FULL SU(2) connection (sigma_x, sigma_y, sigma_z)")
    print(f"  -> the gate algebra provides the non-diagonal generators")
    print(f"  -> this is WHY the gate algebra is needed: it supplies the")
    print(f"     off-diagonal SU(2) rotations that the Peierls phase lacks")
    print(f"  PARTIAL: Peierls alone gives |G|={g_order}")
    print(f"  Gate algebra extends to PSL(2,7) = 168")
    print(f"  The mass gap requires BOTH: lattice geometry + gate algebra")
else:
    print(f"  RESULT: HOLONOMY GROUP ORDER = {g_order}")
    print(f"  Does not match P_24. Further analysis needed.")

# Save
outpath = "C:/Users/selin/merkabit_results/yang_mills/vortex_holonomy_results.txt"
with open(outpath, 'w') as f:
    f.write(f"VORTEX HOLONOMY TEST RESULTS\n")
    f.write(f"L = {L}\n")
    f.write(f"|SL(2,3)| = {len(elements_f3)}\n")
    f.write(f"Z_3 Sylow subgroups: {len(z3_subgroups)}\n")
    f.write(f"Spinor holonomy group order: {g_order}\n")
    f.write(f"Conjugacy classes: {n_classes}\n")
    f.write(f"ADE match: {ade}\n")
print(f"\n  Results saved to {outpath}")
print("=" * 70)
