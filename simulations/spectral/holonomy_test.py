"""
HOLONOMY GROUP OF THE EISENSTEIN LATTICE
========================================
Does SU(2) parallel transport with Peierls flux Phi=1/6
generate the binary tetrahedral group P_24 = SL(2,3)?

The connection: at each link (i,j), the parallel transport is
  U_ij = exp(i * A_ij * sigma_z)
where A_ij is the Peierls phase and sigma_z is the Pauli matrix.

The holonomy around a closed loop gamma is:
  R(gamma) = prod_{links in gamma} U_ij

We compute R(gamma) for all loops up to length 7.
"""
import numpy as np
from collections import defaultdict
from itertools import product as iprod
import time

print("=" * 70)
print("HOLONOMY GROUP OF THE EISENSTEIN LATTICE")
print("With Peierls flux Phi = 1/6")
print("=" * 70)

# Pauli matrices
sigma_z = np.array([[1, 0], [0, -1]], dtype=complex)
sigma_x = np.array([[0, 1], [1, 0]], dtype=complex)
sigma_y = np.array([[0, -1j], [1j, 0]], dtype=complex)
I2 = np.eye(2, dtype=complex)

PHI = 1.0 / 6.0
L = 12  # lattice size (use L = h for Coxeter resonance)

# Eisenstein lattice directions (a,b) coordinates
# 6 nearest neighbours
directions = [(1,0), (-1,0), (0,1), (0,-1), (1,-1), (-1,1)]
# but also: the six directions as complex numbers
omega = np.exp(2j * np.pi / 3)
# direction vectors in complex plane:
# (1,0) -> 1, (0,1) -> omega, (-1,0) -> -1, (0,-1) -> -omega
# (1,-1) -> 1 - omega, (-1,1) -> omega - 1

def peierls_phase(a_i, b_i, da, db):
    """Peierls phase for link from (a_i, b_i) to (a_i+da, b_i+db).
    Landau gauge: A_ij = Phi * (2*a_i + da)/2 * db"""
    return PHI * (2 * a_i + da) / 2.0 * db

def link_matrix(a_i, b_i, da, db):
    """SU(2) parallel transport matrix for one link.
    U = exp(i * 2*pi * A_ij * sigma_z / 2)
    The factor of 2*pi converts the phase to radians."""
    A = peierls_phase(a_i, b_i, da, db)
    angle = 2 * np.pi * A
    # exp(i * angle * sigma_z / 2)
    return np.array([
        [np.exp(1j * angle / 2), 0],
        [0, np.exp(-1j * angle / 2)]
    ], dtype=complex)

def holonomy(path):
    """Compute holonomy around a closed path.
    path = [(a0,b0), (a1,b1), ..., (a0,b0)]
    Returns 2x2 SU(2) matrix."""
    R = I2.copy()
    for k in range(len(path) - 1):
        a_i, b_i = path[k]
        a_j, b_j = path[k+1]
        da = a_j - a_i
        db = b_j - b_i
        # Wrap for torus
        if da > L//2: da -= L
        if da < -L//2: da += L
        if db > L//2: db -= L
        if db < -L//2: db += L
        U = link_matrix(a_i, b_i, da, db)
        R = U @ R
    return R

def matrix_close(A, B, tol=1e-8):
    """Check if two SU(2) matrices are the same up to sign."""
    return np.allclose(A, B, atol=tol) or np.allclose(A, -B, atol=tol)

def su2_class(M):
    """Classify an SU(2) element by its trace (conjugacy class)."""
    tr = np.trace(M)
    return tr

# ── Stage 1: Minimal triangular loops ─────────────────────────────
print("\n" + "=" * 70)
print("STAGE 1: Triangular Loops (length 3)")
print("=" * 70)

# Two orientations of the elementary triangle at each site
# Triangle 1: (a,b) -> (a+1,b) -> (a,b+1) -> (a,b) [up triangle]
# Triangle 2: (a,b) -> (a,b+1) -> (a+1,b) -> (a,b) [reversed]

tri_holonomies = set()
tri_matrices = []

print("\n  Sampling triangular holonomies at various base points...")
for a0 in range(min(L, 6)):
    for b0 in range(min(L, 6)):
        # Upward triangle
        path_up = [(a0, b0), ((a0+1)%L, b0), (a0, (b0+1)%L), (a0, b0)]
        R_up = holonomy(path_up)
        tr_up = np.trace(R_up)
        tri_holonomies.add(round(tr_up.real, 8) + 1j*round(tr_up.imag, 8))
        tri_matrices.append(R_up)

        # Downward triangle
        path_dn = [(a0, b0), (a0, (b0+1)%L), ((a0+1)%L, b0), (a0, b0)]
        R_dn = holonomy(path_dn)
        tr_dn = np.trace(R_dn)
        tri_holonomies.add(round(tr_dn.real, 8) + 1j*round(tr_dn.imag, 8))
        tri_matrices.append(R_dn)

        # Other triangle orientations
        # (a,b) -> (a+1,b) -> (a+1,b-1) -> (a,b) [downward-right]
        path_dr = [(a0, b0), ((a0+1)%L, b0), ((a0+1)%L, (b0-1)%L), (a0, b0)]
        R_dr = holonomy(path_dr)
        tr_dr = np.trace(R_dr)
        tri_holonomies.add(round(tr_dr.real, 8) + 1j*round(tr_dr.imag, 8))
        tri_matrices.append(R_dr)

print(f"  Distinct trace values from triangles: {len(tri_holonomies)}")
for tr in sorted(tri_holonomies, key=lambda z: (z.real, z.imag)):
    angle = np.arccos(np.clip(tr.real/2, -1, 1))
    print(f"    Tr = {tr.real:+.8f} {tr.imag:+.8f}i  "
          f"angle = {angle/np.pi:.6f} pi")

# ── Stage 2: Hexagonal loops (length 6) ──────────────────────────
print("\n" + "=" * 70)
print("STAGE 2: Hexagonal Loops (length 6)")
print("=" * 70)

hex_holonomies = set()
hex_matrices = []

# Hexagonal loop: visit all 6 neighbours and return
# Standard hexagon: (a,b) -> (a+1,b) -> (a+1,b+1) -> (a,b+1) ->
#                   (a-1,b) -> (a-1,b-1) -> (a,b-1) -> wait that's 7
# Actually the minimal hexagon on the Eisenstein lattice:
# Go around the 6 directions in order

hex_paths = [
    # Hexagon type 1: follow the 6 directions cyclically
    lambda a,b: [(a,b), ((a+1)%L,b), ((a+1)%L,(b+1)%L),
                 (a,(b+1)%L), ((a-1)%L,b%L), ((a-1)%L,(b-1)%L),
                 (a,(b-1)%L)],  # wait this is 7 points = 6 steps, not closed

]

# Better: explicit hexagonal plaquette
# The hexagon around the origin in the Eisenstein lattice visits:
# 0 -> e1 -> e1+e2 -> e2 -> -e1+e2 -> -e1 -> 0
# In (a,b) coords: (0,0) -> (1,0) -> (1,1) -> (0,1) -> (-1,0) -> (-1,-1) -> (0,-1) -> (0,0)?
# No, that's the wrong topology.

# On the Eisenstein lattice, the hexagonal plaquette around a vertex
# visits the 6 neighbours in order.
# From (a,b), the 6 neighbours are:
# (a+1,b), (a,b+1), (a-1,b+1), (a-1,b), (a,b-1), (a+1,b-1)
# The hexagon connecting them: n0->n1->n2->n3->n4->n5->n0

for a0 in range(min(L, 4)):
    for b0 in range(min(L, 4)):
        n = [((a0+1)%L, b0),
             (a0, (b0+1)%L),
             ((a0-1)%L, (b0+1)%L),
             ((a0-1)%L, b0),
             (a0, (b0-1)%L),
             ((a0+1)%L, (b0-1)%L)]
        # Hexagonal loop through the 6 neighbours
        path = [n[0], n[1], n[2], n[3], n[4], n[5], n[0]]
        R_hex = holonomy(path)
        tr_hex = np.trace(R_hex)
        hex_holonomies.add(round(tr_hex.real, 8) + 1j*round(tr_hex.imag, 8))
        hex_matrices.append(R_hex)

        # Also the reverse
        path_rev = [n[0], n[5], n[4], n[3], n[2], n[1], n[0]]
        R_rev = holonomy(path_rev)
        tr_rev = np.trace(R_rev)
        hex_holonomies.add(round(tr_rev.real, 8) + 1j*round(tr_rev.imag, 8))
        hex_matrices.append(R_rev)

print(f"  Distinct trace values from hexagons: {len(hex_holonomies)}")
for tr in sorted(hex_holonomies, key=lambda z: (z.real, z.imag)):
    angle = np.arccos(np.clip(tr.real/2, -1, 1))
    print(f"    Tr = {tr.real:+.8f} {tr.imag:+.8f}i  "
          f"angle = {angle/np.pi:.6f} pi")

# ── Stage 3: Generate group from all loop holonomies ──────────────
print("\n" + "=" * 70)
print("STAGE 3: Generate Group from All Holonomies")
print("=" * 70)

all_matrices = tri_matrices + hex_matrices

# Deduplicate
def add_if_new(matrix_list, M, tol=1e-6):
    for existing in matrix_list:
        if matrix_close(M, existing, tol):
            return False
    matrix_list.append(M.copy())
    return True

generators = []
for M in all_matrices:
    add_if_new(generators, M)

print(f"  Distinct holonomy matrices (generators): {len(generators)}")

# Now generate the group by closure
print("  Generating group by multiplication closure...")
group = list(generators)
add_if_new(group, I2)  # identity

changed = True
iteration = 0
while changed and len(group) < 500:
    changed = False
    iteration += 1
    new_elements = []
    for i in range(len(group)):
        for j in range(len(generators)):
            prod = group[i] @ generators[j]
            if add_if_new(new_elements, prod):
                changed = True
            prod_inv = generators[j] @ group[i]
            if add_if_new(new_elements, prod_inv):
                changed = True
    for M in new_elements:
        add_if_new(group, M)
    print(f"    Iteration {iteration}: group size = {len(group)}")
    if iteration > 20:
        print("    (stopping after 20 iterations)")
        break

print(f"\n  GENERATED GROUP SIZE: {len(group)}")

# Check known groups
print(f"\n  Known group orders:")
print(f"    Z_n:  2, 3, 4, 6, 8, 12")
print(f"    Q_8:  8  (quaternion group)")
print(f"    2T:   24 (binary tetrahedral = P_24 = SL(2,3))")
print(f"    2O:   48 (binary octahedral)")
print(f"    2I:   120 (binary icosahedral)")

if len(group) == 24:
    print(f"\n  *** GROUP ORDER = 24 = |P_24| = |SL(2,3)| ***")
    print(f"  The holonomy group IS the binary tetrahedral group!")
elif len(group) == 48:
    print(f"\n  *** GROUP ORDER = 48 = |2O| = binary octahedral ***")
elif len(group) == 12:
    print(f"\n  *** GROUP ORDER = 12 = |A_4| = tetrahedral ***")
elif len(group) == 8:
    print(f"\n  *** GROUP ORDER = 8 = |Q_8| = quaternion ***")

# ── Stage 4: Identify the group by conjugacy classes ──────────────
print("\n" + "=" * 70)
print("STAGE 4: Conjugacy Class Structure")
print("=" * 70)

traces = []
for M in group:
    tr = np.trace(M)
    traces.append(round(tr.real, 6) + 1j * round(tr.imag, 6))

# Count conjugacy classes
from collections import Counter
trace_counts = Counter(traces)

print(f"\n  Conjugacy classes (by trace):")
print(f"  {'Trace':>25}  {'Count':>6}  {'|Tr|':>8}  {'Angle/pi':>10}")
print(f"  {'-'*25}  {'-'*6}  {'-'*8}  {'-'*10}")

for tr, count in sorted(trace_counts.items(), key=lambda x: x[0].real):
    abs_tr = abs(tr)
    angle = np.arccos(np.clip(tr.real/2, -1, 1))
    print(f"  {tr.real:+12.6f}{tr.imag:+12.6f}i  {count:>6}  "
          f"{abs_tr:>8.4f}  {angle/np.pi:>10.6f}")

n_classes = len(trace_counts)
print(f"\n  Number of conjugacy classes: {n_classes}")

# P_24 = SL(2,3) has 7 conjugacy classes with traces:
# {2, -2, 0, 0, 1, -1, i*sqrt(3), -i*sqrt(3)} ... actually:
# P_24 has elements of orders 1,2,3,4,6
# Traces: 2 (identity), -2 (central), 0 (order 4), 1 (order 6),
#         -1 (order 3 or 6), omega (order 3), omega-bar (order 3)
# where omega = exp(2pi*i/3)

print(f"\n  P_24 = SL(2,3) conjugacy class structure:")
print(f"    7 classes, sizes: 1, 1, 4, 4, 4, 4, 6")
print(f"    Traces: +2, -2, +1, -1, omega, omega-bar, 0")
print(f"    (omega = exp(2pi*i/3))")

# Check if our traces match
p24_traces = {2.0, -2.0, 0.0, 1.0, -1.0}
omega_re = np.cos(2*np.pi/3)  # -0.5
omega_im = np.sin(2*np.pi/3)  # +0.866
p24_traces_complex = {
    complex(2, 0), complex(-2, 0), complex(0, 0),
    complex(1, 0), complex(-1, 0),
    complex(omega_re * 2, omega_im * 2),  # Actually Tr for order-3 elements
}

# ── Stage 5: Loops of length 4, 5, 7 ─────────────────────────────
print("\n" + "=" * 70)
print("STAGE 5: Loops of Length 4, 5, and 7")
print("=" * 70)

# Length 4: rhombus / parallelogram
len4_holonomies = set()
for a0 in range(min(L, 3)):
    for b0 in range(min(L, 3)):
        # Parallelogram: (a,b) -> (a+1,b) -> (a+1,b+1) -> (a,b+1) -> (a,b)
        path = [(a0,b0), ((a0+1)%L,b0), ((a0+1)%L,(b0+1)%L),
                (a0,(b0+1)%L), (a0,b0)]
        R = holonomy(path)
        tr = np.trace(R)
        len4_holonomies.add(round(tr.real, 8) + 1j*round(tr.imag, 8))

print(f"  Length 4 (parallelogram): {len(len4_holonomies)} distinct traces")

# Length 7: heptagonal (Klein quartic period)
# A 7-step loop on the Eisenstein lattice
len7_holonomies = set()
len7_matrices = []

# Try various 7-step closed paths using random walks
rng = np.random.RandomState(42)
n_found = 0
for trial in range(5000):
    a, b = rng.randint(0, L), rng.randint(0, L)
    path = [(a, b)]
    for step in range(7):
        da, db = directions[rng.randint(0, 6)]
        a = (a + da) % L
        b = (b + db) % L
        path.append((a, b))

    # Check if closed
    if path[0] == path[-1]:
        R = holonomy(path)
        tr = np.trace(R)
        key = round(tr.real, 6) + 1j*round(tr.imag, 6)
        len7_holonomies.add(key)
        if add_if_new(len7_matrices, R, tol=1e-4):
            n_found += 1

print(f"  Length 7 (heptagonal): {len(len7_holonomies)} distinct traces "
      f"from {n_found} distinct matrices")
for tr in sorted(len7_holonomies, key=lambda z: (z.real, z.imag)):
    angle = np.arccos(np.clip(tr.real/2, -1, 1))
    print(f"    Tr = {tr.real:+.8f} {tr.imag:+.8f}i  "
          f"angle = {angle/np.pi:.6f} pi")

# Add length-7 holonomies to the group
print("\n  Adding length-7 holonomies to group generators...")
for M in len7_matrices:
    add_if_new(generators, M)

# Regenerate
group_extended = list(generators)
add_if_new(group_extended, I2)

changed = True
iteration = 0
while changed and len(group_extended) < 500:
    changed = False
    iteration += 1
    new_elements = []
    for i in range(len(group_extended)):
        for j in range(len(generators)):
            prod = group_extended[i] @ generators[j]
            if add_if_new(new_elements, prod):
                changed = True
    for M in new_elements:
        add_if_new(group_extended, M)
    if iteration > 20:
        break

print(f"  Extended group size (with length-7 loops): {len(group_extended)}")

# ── VERDICT ───────────────────────────────────────────────────────
print("\n" + "=" * 70)
print("VERDICT: HOLONOMY GROUP")
print("=" * 70)

print(f"""
  Lattice: Eisenstein torus L = {L}, Phi = {PHI}

  Generated from triangular loops (length 3):   {len(tri_holonomies)} distinct traces
  Generated from hexagonal loops (length 6):    {len(hex_holonomies)} distinct traces
  Generated from heptagonal loops (length 7):   {len(len7_holonomies)} distinct traces

  Group generated by loops up to length 6:      |G| = {len(group)}
  Group generated by loops up to length 7:      |G| = {len(group_extended)}

  Conjugacy classes: {n_classes}
""")

if len(group) == 24:
    print(f"  RESULT: HOLONOMY GROUP = P_24 = SL(2,3)")
    print(f"  The binary tetrahedral group, order 24 = 2h(E6)")
    print(f"  Generated by triangular + hexagonal loops alone.")
    print(f"  The spinor period 24 IS the holonomy group order.")
    print(f"  Gap = 1/|G| = 1/24.  QED.")
elif len(group) < 24:
    print(f"  RESULT: HOLONOMY GROUP IS A PROPER SUBGROUP OF P_24")
    print(f"  Order {len(group)} divides 24: {24 % len(group) == 0}")
    if len(group_extended) == 24:
        print(f"  BUT: length-7 loops extend it to |G| = 24 = P_24")
        print(f"  The Klein quartic period (7) is needed to generate full P_24.")
elif len(group) > 24:
    print(f"  RESULT: HOLONOMY GROUP IS LARGER THAN P_24")
    print(f"  Order {len(group)}.")
    if len(group) == 48:
        print(f"  This is the binary octahedral group 2O.")
    elif len(group) == 120:
        print(f"  This is the binary icosahedral group 2I.")

# Save
outfile = "C:/Users/selin/merkabit_results/yang_mills/holonomy_results.txt"
with open(outfile, 'w') as f:
    f.write(f"HOLONOMY GROUP TEST\n")
    f.write(f"L = {L}, Phi = {PHI}\n")
    f.write(f"Group order (len 3+6): {len(group)}\n")
    f.write(f"Group order (len 3+6+7): {len(group_extended)}\n")
    f.write(f"Conjugacy classes: {n_classes}\n")
    f.write(f"\nTrace distribution:\n")
    for tr, count in sorted(trace_counts.items(), key=lambda x: x[0].real):
        f.write(f"  Tr = {tr}: count = {count}\n")

print(f"\n  Results saved to {outfile}")
print("=" * 70)
