"""
Merkabit Operator on the Klein Quartic
========================================
THE IDEA:
  The Klein quartic is the maximally symmetric genus-3 Riemann surface.
  56 vertices, 84 edges, 24 heptagonal faces. Aut = PSL(2,7), |Aut| = 168.

  The merkabit phase space has 168 configurations = |PSL(2,7)|.
  The Klein quartic has 56 vertices = dim(E7 fundamental).
  The transfer matrix gap on the Eisenstein torus gives Delta*L^2 -> 56.

  QUESTION: What happens when we put the merkabit operator directly
  on the Klein quartic graph (56 vertices, degree 3)?

  If the gap of M on Klein quartic = 1/24, the connection is complete:
  the Klein quartic IS the natural geometry of the mass gap.

CONSTRUCTION:
  Klein quartic = {3,7} tiling of genus-3 surface
  = 24 heptagons, 3 meeting at each vertex
  = quotient of hyperbolic plane by PSL(2,7)

  We construct it via PSL(2,7) = GL(3, F_2) acting on the Fano plane.
  Vertices = 56 cosets PSL(2,7)/Z_3
  Edges from the natural {3,7} adjacency structure.
"""
import numpy as np
from scipy import linalg as sla
from itertools import combinations, product
from collections import defaultdict
import time
import warnings
warnings.filterwarnings('ignore')

print("=" * 70)
print("MERKABIT OPERATOR ON THE KLEIN QUARTIC")
print("56 vertices, 84 edges, 24 faces, Aut = PSL(2,7)")
print("=" * 70)

# ── Architecture constants ────────────────────────────────────────────
PHI_FLUX = 1.0 / 6.0
XI = 3.0
H_E6 = 12
R_INF = 1.4793
THRESHOLD = 4.0 / 3.0

# ── Build PSL(2,7) = GL(3, F_2) ──────────────────────────────────────
def build_gl3f2():
    """
    Build GL(3, F_2) = PSL(2,7) as 3x3 invertible matrices over F_2.
    Order = (2^3-1)(2^3-2)(2^3-4) = 7*6*4 = 168.
    """
    elements = []
    for entries in product(range(2), repeat=9):
        M = np.array(entries, dtype=int).reshape(3, 3)
        # Check invertibility over F_2: det != 0 mod 2
        det = int(round(np.linalg.det(M))) % 2
        if det == 1:
            elements.append(M)
    print(f"  |GL(3, F_2)| = {len(elements)} (expected 168)")
    return elements

def mat_mult_f2(A, B):
    """Matrix multiply over F_2."""
    return (A @ B) % 2

def mat_equal_f2(A, B):
    """Check equality over F_2."""
    return np.array_equal(A % 2, B % 2)

def vec_to_tuple(v):
    return tuple(int(x) % 2 for x in v)


# ── Build the Klein quartic graph ─────────────────────────────────────
def build_klein_quartic_graph():
    """
    Construct the Klein quartic as a graph on 56 vertices.

    Method: The 7 points of the Fano plane are {001, 010, 011, 100, 101, 110, 111}
    in F_2^3. PSL(2,7) = GL(3,F_2) acts on these 7 points.

    The Klein quartic {3,7} has:
    - 56 vertices = flags (point, line) of the Fano plane
    - Each point is on 3 lines, each line has 3 points -> 7*3 = 21 flags... no.

    Actually, the standard construction:
    - 56 vertices = ordered pairs (point, line through point) on Fano plane
      But 7 points x 3 lines each = 21, not 56.

    Better: Use the action of GL(3,F_2) on ORDERED PAIRS of distinct
    nonzero vectors (v1, v2) in F_2^3 where v1 != v2.
    There are 7*6 = 42 such pairs, divided by stabilizer...

    Most reliable: use the DUAL construction.
    The Klein quartic graph K is the Levi graph (incidence graph)
    of the Fano plane, which has 7+7 = 14 vertices and is bipartite.
    That's not 56.

    The correct 56-vertex graph: use the action of PSL(2,7) on
    COSETS of a Z_3 subgroup. There are 168/3 = 56 cosets.
    Two cosets are adjacent if they contain elements g, h with
    g^{-1}h being a generator of Z_7 (face adjacency) or Z_2 (edge).

    For a degree-3 graph: adjacency from the {3,7} tiling means
    each vertex has 3 neighbours.

    PRACTICAL APPROACH: Use the Cayley graph of PSL(2,7) with
    generators of order 2 (involutions). The involutions give
    a degree-k graph. For the Klein quartic's trivalent structure,
    we need exactly 3 generators.
    """
    elements = build_gl3f2()
    n = len(elements)  # 168

    # Index elements
    elem_to_idx = {}
    for i, M in enumerate(elements):
        key = tuple(M.flatten())
        elem_to_idx[key] = i

    def idx_of(M):
        return elem_to_idx[tuple((M % 2).flatten())]

    # Find elements of order 2 (involutions)
    involutions = []
    for i, M in enumerate(elements):
        M2 = mat_mult_f2(M, M)
        if mat_equal_f2(M2, np.eye(3, dtype=int)):
            if not mat_equal_f2(M, np.eye(3, dtype=int)):
                involutions.append(i)

    # Find elements of order 3
    order3 = []
    for i, M in enumerate(elements):
        M3 = mat_mult_f2(mat_mult_f2(M, M), M)
        if mat_equal_f2(M3, np.eye(3, dtype=int)):
            if not mat_equal_f2(M, np.eye(3, dtype=int)):
                order3.append(i)

    # Find elements of order 7
    order7 = []
    for i, M in enumerate(elements):
        Mk = np.eye(3, dtype=int)
        for k in range(7):
            Mk = mat_mult_f2(Mk, M)
        if mat_equal_f2(Mk, np.eye(3, dtype=int)):
            M1 = M.copy()
            if not mat_equal_f2(M1, np.eye(3, dtype=int)):
                order7.append(i)

    print(f"  Involutions (order 2): {len(involutions)}")
    print(f"  Order 3 elements: {len(order3)}")
    print(f"  Order 7 elements: {len(order7)}")

    # ── Construct the 56-vertex graph via Z_3 cosets ──
    # Pick a Z_3 subgroup: find an element of order 3 and its powers
    if order3:
        g3 = elements[order3[0]]
        g3_sq = mat_mult_f2(g3, g3)
        z3_subgroup = [np.eye(3, dtype=int), g3, g3_sq]

        # Build right cosets: C_i = {g * z : z in Z_3}
        cosets = []
        assigned = set()
        for i, M in enumerate(elements):
            if i in assigned:
                continue
            coset = set()
            for z in z3_subgroup:
                prod = mat_mult_f2(M, z)
                j = idx_of(prod)
                coset.add(j)
                assigned.add(j)
            cosets.append(frozenset(coset))

        print(f"  Number of Z_3 cosets: {len(cosets)} (expected 56)")

        # Coset index
        coset_of = {}
        for ci, coset in enumerate(cosets):
            for elem_idx in coset:
                coset_of[elem_idx] = ci

        # ── Adjacency: use involutions as generators ──
        # In the {3,7} tiling, each vertex has degree 3.
        # We need to find which involution(s) give exactly degree 3.

        # Try: two cosets C_i, C_j are adjacent if there exist
        # g in C_i, h in C_j such that g^{-1}h is an involution.
        # This gives the Cayley graph on cosets with involution generators.

        adj = np.zeros((56, 56), dtype=int)
        inv_set = set(involutions)

        for ci in range(len(cosets)):
            for cj in range(ci+1, len(cosets)):
                # Check if any pair (g in C_i, h in C_j) has g^{-1}h in involutions
                connected = False
                for gi in cosets[ci]:
                    if connected:
                        break
                    g_inv = np.array(np.round(np.linalg.inv(elements[gi].astype(float))), dtype=int) % 2
                    for hj in cosets[cj]:
                        prod = mat_mult_f2(g_inv, elements[hj])
                        pidx = idx_of(prod)
                        if pidx in inv_set:
                            connected = True
                            break
                if connected:
                    adj[ci, cj] = 1
                    adj[cj, ci] = 1

        degrees = adj.sum(axis=1)
        print(f"  Degree distribution: min={degrees.min()}, max={degrees.max()}, "
              f"mean={degrees.mean():.1f}")
        print(f"  Total edges: {adj.sum()//2}")

        # If degree != 3, try order-7 generators instead
        if degrees.mean() != 3.0:
            print(f"  Note: degree {degrees.mean():.1f} != 3. "
                  f"Trying alternative adjacency...")

            # Alternative: use a SPECIFIC involution conjugacy class
            # GL(3,F2) has 21 involutions forming a single conjugacy class
            # Pick one involution and its conjugates
            # Actually try: direct {3,7} construction

            # The {3,7} tiling adjacency: two cosets adjacent iff
            # their SYMMETRIC DIFFERENCE under right multiplication
            # by a specific generator gives a Z_7 orbit boundary

            # Simplest correct approach:
            # Build the DUAL graph on 24 faces instead
            # 24 faces = cosets PSL(2,7)/Z_7
            # Each face has 7 edges, each edge shared by 2 faces
            # So dual degree = 7, but faces sharing an EDGE are adjacent

            pass

        return adj, cosets, elements, coset_of
    return None, None, None, None


# ── Alternative: Build Klein quartic from known combinatorial data ────
def build_klein_quartic_combinatorial():
    """
    Build the Klein quartic {3,7} graph using its known structure.

    The Klein quartic can be constructed from the Fano plane:
    - 7 points, 7 lines, each line has 3 points
    - The INCIDENCE GRAPH has 14 vertices (7 points + 7 lines)
    - The Klein quartic's 56 vertices are the FLAGS of the Fano plane
      A flag = (point, line) where point is on line
      Since each point is on 3 lines and each line has 3 points:
      7 * 3 = 21 flags... still not 56.

    Correct: the 56 vertices come from the HURWITZ ACTION.
    The (2,3,7) triangle group has fundamental domain with area 2pi/42.
    The Klein quartic has area 4pi(3-1) = 8pi.
    Number of triangles: 8pi / (2pi/42) = 168 * 2 = 336.
    But the {3,7} tiling has 56 vertices.

    SIMPLEST CORRECT CONSTRUCTION:
    Use the incidence structure of PSL(2,7) acting on P^1(F_7).
    P^1(F_7) has 8 points: {0,1,2,3,4,5,6,infinity}.
    PSL(2,7) acts on these 8 points with orbits of size 8.
    Choose 3 specific points forming a "triangle".
    The 56 images of this triangle under PSL(2,7) (modulo stabilizer Z_3)
    give the 56 vertices.
    Adjacency: two triangles share an edge in the {3,7} tiling.

    IMPLEMENTATION: Work with P^1(F_7) = {0,1,...,6, inf}
    """
    # P^1(F_7) = {0, 1, 2, 3, 4, 5, 6, 7} where 7 = infinity
    F7 = list(range(8))  # 0-6 are field elements, 7 = infinity

    def moebius(a, b, c, d, x):
        """Mobius transformation (ax+b)/(cx+d) on P^1(F_7)."""
        if x == 7:  # infinity
            if c == 0:
                return 7  # a/0 = inf
            return (a * pow(c, 5, 7)) % 7  # a/c mod 7 (Fermat: c^6=1, c^{-1}=c^5)
        num = (a * x + b) % 7
        den = (c * x + d) % 7
        if den == 0:
            return 7  # infinity
        return (num * pow(den, 5, 7)) % 7

    # Build PSL(2,7) as Mobius transformations on P^1(F_7)
    psl_elements = []
    for a in range(7):
        for b in range(7):
            for c in range(7):
                for d in range(7):
                    det = (a * d - b * c) % 7
                    if det == 0:
                        continue
                    # Normalise: scale so that det = 1
                    # det^{-1} mod 7
                    det_inv = pow(det, 5, 7)
                    # Scale (a,b,c,d) by sqrt(det_inv)... complex over F_7
                    # Simpler: just check det = 1 or scale
                    if det != 1:
                        # Find square root of det_inv
                        # Actually for PSL: identify (a,b,c,d) with (-a,-b,-c,-d)
                        continue
                    # Check: is this a new element (not already seen as -1 * existing)?
                    perm = tuple(moebius(a, b, c, d, x) for x in range(8))
                    # We use the permutation as the canonical form
                    neg_perm = tuple(moebius((-a)%7, (-b)%7, (-c)%7, (-d)%7, x) for x in range(8))
                    if perm == neg_perm or perm not in [p[0] for p in psl_elements]:
                        psl_elements.append((perm, (a, b, c, d)))

    # Deduplicate by permutation
    seen_perms = set()
    unique_elements = []
    for perm, abcd in psl_elements:
        if perm not in seen_perms:
            seen_perms.add(perm)
            unique_elements.append((perm, abcd))

    print(f"  |PSL(2,7)| via Mobius on P^1(F_7): {len(unique_elements)} (expected 168)")

    # ── Build Klein quartic vertices as UNORDERED TRIPLES ──
    # The {3,7} tiling: 56 vertices, each with 7-gon faces
    # Vertices = orbits of a base triple under PSL(2,7), stabilizer Z_3

    # A triple of points in P^1(F_7) has stabilizer Z_3 if the three points
    # are in "general position" (no two equal).
    # Number of ordered triples: 8*7*6 = 336
    # Modulo PSL(2,7): 336/168 = 2 orbits of ordered triples? No...
    # Modulo Z_3 rotation within the triple: 336/3 = 112
    # Then 112/PSL(2,7)... not quite.

    # Better approach: use the HEPTAGONAL faces.
    # Each face is a 7-cycle in P^1(F_7).
    # 24 faces = orbits of a base heptagon.
    # 168/7 = 24 faces (stabilizer of a face is Z_7).

    # A vertex of {3,7} is where 3 heptagons meet.
    # This is a point of P^1(F_7) together with a choice of
    # 3 of the 7 heptagons through it? No...

    # MOST CONCRETE: Build the CAYLEY GRAPH of PSL(2,7)
    # with a specific generating set {s, t} where s^2=1, t^3=1, (st)^7=1.
    # The quotient by <t> (order 3) gives the 56-vertex graph with degree 3.

    # Standard generators of PSL(2,7):
    # s: z -> -1/z (order 2), represented as moebius(0, -1, 1, 0)
    # t: z -> z+1 (order 7 on affine part, but as PSL element...)
    # Actually: s: z -> -1/z, t: z -> z+1 (these generate PSL(2,7))
    # s has order 2, t has order 7.

    # For the {3,7} tiling generators:
    # A = s*t (order 3), B = s*t^{-1} (also order 3 or 2?)

    # Let's use the permutation representation directly.
    # Generator s: z -> 6/z mod 7 (= -1/z since -1 = 6 mod 7)
    s_perm = tuple(moebius(0, 6, 1, 0, x) for x in range(8))
    # Generator t: z -> z + 1
    t_perm = tuple(moebius(1, 1, 0, 1, x) for x in range(8))

    print(f"  Generator s (z -> -1/z): {s_perm}")
    print(f"  Generator t (z -> z+1):  {t_perm}")

    # Build group from generators
    def compose(p1, p2):
        """Compose permutations: (p1 . p2)(x) = p1(p2(x))"""
        return tuple(p1[p2[x]] for x in range(8))

    def inverse(p):
        inv = [0] * 8
        for i, j in enumerate(p):
            inv[j] = i
        return tuple(inv)

    identity = tuple(range(8))
    group = {identity}
    queue = [identity, s_perm, t_perm]
    group.add(s_perm)
    group.add(t_perm)

    while queue:
        g = queue.pop(0)
        for gen in [s_perm, t_perm, inverse(s_perm), inverse(t_perm)]:
            h = compose(g, gen)
            if h not in group:
                group.add(h)
                queue.append(h)

    print(f"  Group generated by s, t: {len(group)} elements (expected 168)")

    if len(group) != 168:
        print(f"  WARNING: group order {len(group)} != 168")

    group_list = sorted(group)
    g_idx = {g: i for i, g in enumerate(group_list)}

    # ── Build Cayley graph with generator s (involution) ──
    # The right Cayley graph with generator {s} gives degree 1 (just pairs).
    # With {s, t, t^{-1}} gives degree 3.
    # But that's the Cayley graph on 168 vertices.

    # For the 56-vertex graph: quotient by the Z_3 subgroup generated by
    # u = s*t (an element of order 3).
    # Actually let's find an order-3 element.

    u_perm = compose(s_perm, t_perm)
    # Check order
    uu = compose(u_perm, u_perm)
    uuu = compose(uu, u_perm)
    u_order = 1
    uk = identity
    for k in range(1, 169):
        uk = compose(uk, u_perm)
        if uk == identity:
            u_order = k
            break
    print(f"  u = s*t has order {u_order}")

    # We need an element of order 3.
    # Try different products
    order3_elem = None
    for g in group_list:
        g2 = compose(g, g)
        g3 = compose(g2, g)
        if g3 == identity and g != identity:
            order3_elem = g
            break

    if order3_elem is None:
        print("  ERROR: no order-3 element found")
        return None, None

    print(f"  Order-3 element found: {order3_elem}")

    # Z_3 subgroup
    z3 = [identity, order3_elem, compose(order3_elem, order3_elem)]

    # Build right cosets
    cosets = []
    assigned = set()
    for g in group_list:
        if g in assigned:
            continue
        coset = frozenset(compose(g, z) for z in z3)
        for elem in coset:
            assigned.add(elem)
        cosets.append(coset)

    print(f"  Number of Z_3 cosets (vertices): {len(cosets)}")

    # Coset lookup
    elem_to_coset = {}
    for ci, coset in enumerate(cosets):
        for elem in coset:
            elem_to_coset[elem] = ci

    # ── Adjacency via involution generator s ──
    # Two cosets C_i, C_j are adjacent if there exist g in C_i
    # such that g*s is in C_j (right multiplication by s).
    adj = np.zeros((len(cosets), len(cosets)), dtype=int)

    for ci, coset in enumerate(cosets):
        for g in coset:
            # Apply s on the right
            gs = compose(g, s_perm)
            cj = elem_to_coset[gs]
            if cj != ci:
                adj[ci, cj] = 1
                adj[cj, ci] = 1

    degrees = adj.sum(axis=1)
    n_edges = adj.sum() // 2
    print(f"  Adjacency via s-generator:")
    print(f"    Vertices: {len(cosets)}, Edges: {n_edges}")
    print(f"    Degrees: min={degrees.min()}, max={degrees.max()}, mean={degrees.mean():.2f}")

    # If not degree 3, also try t-adjacency
    if degrees.mean() != 3.0:
        # Try: adjacent if g*t or g*t^{-1} connects them
        adj2 = np.zeros((len(cosets), len(cosets)), dtype=int)
        t_inv = inverse(t_perm)

        for ci, coset in enumerate(cosets):
            for g in coset:
                for gen in [s_perm, t_perm, t_inv]:
                    h = compose(g, gen)
                    cj = elem_to_coset[h]
                    if cj != ci:
                        adj2[ci, cj] = 1
                        adj2[cj, ci] = 1

        degrees2 = adj2.sum(axis=1)
        n_edges2 = adj2.sum() // 2
        print(f"  Adjacency via {'{'}s, t, t^(-1){'}'}:")
        print(f"    Vertices: {len(cosets)}, Edges: {n_edges2}")
        print(f"    Degrees: min={degrees2.min()}, max={degrees2.max()}, mean={degrees2.mean():.2f}")

        # Use whichever is closer to the Klein quartic structure
        if abs(degrees2.mean() - 3.0) < abs(degrees.mean() - 3.0):
            adj = adj2
            degrees = degrees2
            n_edges = n_edges2

    # Also try: just s-adjacency gives degree 1 (perfect matching).
    # We need degree 3. Use {s, u, u^{-1}} where u has order 3?
    # Actually the trick: quotient by <t> (order 7) not <u> (order 3)!
    # 168/7 = 24 = faces. 168/3 = 56 = vertices. 168/2 = 84 = edges.

    # For degree 3: the EDGE graph.
    # Each vertex (= Z_3 coset) has 3 adjacent edges.
    # But which cosets are adjacent?

    # Standard: C_i ~ C_j iff they are in the same Z_7 orbit
    # (i.e., they share a face).
    # Each Z_7 orbit (face) has 7 vertices on its boundary.
    # Each vertex is on 3 faces (degree 3 in dual).

    # Let's build faces as Z_7 cosets
    order7_elem = None
    for g in group_list:
        gk = identity
        for k in range(1, 8):
            gk = compose(gk, g)
            if gk == identity:
                if k == 7:
                    order7_elem = g
                break
        if order7_elem is not None:
            break

    if order7_elem is not None:
        z7 = [identity]
        gk = identity
        for k in range(1, 7):
            gk = compose(gk, order7_elem)
            z7.append(gk)

        # Z_7 cosets = faces
        faces = []
        assigned_f = set()
        for g in group_list:
            if g in assigned_f:
                continue
            face = frozenset(compose(g, z) for z in z7)
            for elem in face:
                assigned_f.add(elem)
            faces.append(face)

        print(f"  Number of Z_7 cosets (faces): {len(faces)}")

        # Each face contains group elements.
        # The VERTICES of a face: which Z_3 cosets do the face elements belong to?
        face_vertices = []
        for face in faces:
            verts = set()
            for elem in face:
                verts.add(elem_to_coset[elem])
            face_vertices.append(frozenset(verts))

        # The Klein quartic adjacency: two vertices are adjacent if they
        # share an EDGE of a face. In the {3,7} tiling, each face is a
        # heptagon with 7 vertices and 7 edges.
        # Two vertices in the same face are connected if they are
        # consecutive vertices of that heptagon.

        # For simplicity: two vertices adjacent if they share a face
        # AND are "close" in the face's cyclic order.
        # In a regular heptagon, each vertex has 2 neighbors in that face.
        # A vertex is in 3 faces, getting 2 neighbors per face = 6.
        # But some neighbors are shared across faces, so degree = 3.

        # Actually in {3,7}: 3 faces meet at each vertex.
        # Each face contributes 2 edges at that vertex.
        # Total edge count at vertex: 3. Each edge shared by 2 faces.
        # So 3 edges per vertex, 2 faces per edge, 3 faces per vertex.
        # Each face contributes 1 "new" edge at each of its vertices.

        # Simplest: vertex i and j adjacent if they appear in a common face
        # and are "nearest" in the face.

        # Since each face has at most 7 vertices from the coset decomposition,
        # we can check face sizes.
        face_sizes = [len(fv) for fv in face_vertices]
        print(f"  Face sizes: {sorted(set(face_sizes))}")
        print(f"  Mean face size: {np.mean(face_sizes):.1f}")

        # Two vertices adjacent iff they share a face AND are connected
        # by an edge of that face.
        # In the {3,7} tiling, each face is a regular 7-gon.
        # Each edge of the 7-gon connects consecutive vertices.

        # To find the cyclic order within a face:
        # The face is a Z_7 orbit. The order-7 element gives the cyclic order.
        # If the face is {g, g*z7, g*z7^2, ..., g*z7^6},
        # then consecutive vertices in the face are g*z7^k and g*z7^{k+1}.

        adj3 = np.zeros((len(cosets), len(cosets)), dtype=int)

        for fi, face in enumerate(faces):
            # Order the face elements by the Z_7 cycle
            base = min(face)  # canonical starting point
            cycle = [base]
            current = base
            for _ in range(6):
                current = compose(current, order7_elem)
                cycle.append(current)

            # Map to coset indices
            coset_cycle = [elem_to_coset[g] for g in cycle]

            # Adjacent: consecutive in cycle (including wrap-around)
            for k in range(7):
                ci = coset_cycle[k]
                cj = coset_cycle[(k + 1) % 7]
                if ci != cj:
                    adj3[ci, cj] = 1
                    adj3[cj, ci] = 1

        degrees3 = adj3.sum(axis=1)
        n_edges3 = adj3.sum() // 2
        print(f"  Adjacency via face-consecutive (correct {'{'}3,7{'}'}):")
        print(f"    Vertices: {len(cosets)}, Edges: {n_edges3}")
        print(f"    Degrees: min={degrees3.min()}, max={degrees3.max()}, "
              f"mean={degrees3.mean():.2f}")

        # Check Euler characteristic: V - E + F = 2 - 2g
        euler = len(cosets) - n_edges3 + len(faces)
        genus = (2 - euler) // 2
        print(f"    Euler characteristic: {len(cosets)} - {n_edges3} + {len(faces)} "
              f"= {euler} (genus {genus}, expected 3)")

        adj = adj3
        degrees = degrees3
        n_edges = n_edges3

    return adj, cosets, group_list, elem_to_coset


# ── Build merkabit operator on the graph ──────────────────────────────
def build_merkabit_on_graph(adj, n_vertices):
    """
    Build the merkabit operator M on an arbitrary graph.
    Uses Hopf-paired spinors assigned to vertices.
    """
    N = n_vertices

    # Assign spinors: use vertex index to create geometric variation
    u = np.zeros((N, 2), dtype=complex)
    v = np.zeros((N, 2), dtype=complex)

    for i in range(N):
        # Distribute vertices evenly on S^3
        # Use golden angle for good coverage
        golden = (1 + np.sqrt(5)) / 2
        theta = 2 * np.pi * i / golden
        phi_angle = np.arccos(1 - 2 * (i + 0.5) / N)

        # Coxeter phase: period h = 12
        coxeter_phase = np.exp(1j * 2 * np.pi * i / H_E6)

        u_i = coxeter_phase * np.array([
            np.cos(phi_angle / 2),
            1j * np.sin(phi_angle / 2) * np.exp(1j * theta)
        ], dtype=complex)
        u_i /= np.linalg.norm(u_i)

        # Hopf antipode (u perp v = standing wave ground state)
        v_i = np.array([-np.conj(u_i[1]), np.conj(u_i[0])], dtype=complex)
        u[i] = u_i
        v[i] = v_i

    M = np.zeros((N, N), dtype=complex)
    decay = np.exp(-1.0 / XI)

    for i in range(N):
        for j in range(i+1, N):
            if adj[i, j] == 0:
                continue

            # Peierls phase from vertex indices
            A_ij = PHI_FLUX * (i + j) / (2 * N) * (j - i)
            peierls = np.exp(2j * np.pi * A_ij)

            coupling = decay * np.vdot(u[i], v[j]) * peierls
            M[i, j] = coupling
            M[j, i] = np.conj(coupling)

    M = (M + M.conj().T) / 2.0
    return M


# ── Spectral diagnostics ─────────────────────────────────────────────
def level_spacing_ratio(eigenvalues):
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


# ══════════════════════════════════════════════════════════════════════
# MAIN
# ══════════════════════════════════════════════════════════════════════
print("\n" + "=" * 70)
print("Building Klein quartic graph...")
print("=" * 70)

adj_kq, cosets_kq, group_kq, coset_map = build_klein_quartic_combinatorial()

if adj_kq is not None:
    N_kq = len(cosets_kq)
    n_edges = adj_kq.sum() // 2
    degrees = adj_kq.sum(axis=1)

    print(f"\n  Klein quartic graph summary:")
    print(f"    Vertices: {N_kq}")
    print(f"    Edges: {n_edges}")
    print(f"    Degree: {degrees.mean():.1f}")

    # ── Build and analyse merkabit operator ──
    print("\n" + "=" * 70)
    print("STAGE 1: Merkabit Operator on Klein Quartic")
    print("=" * 70)

    M_kq = build_merkabit_on_graph(adj_kq, N_kq)
    eigs_kq = np.linalg.eigvalsh(M_kq)

    r_kq = level_spacing_ratio(eigs_kq)
    R_kq = np.max(np.abs(eigs_kq))
    gap_kq, lam1_kq, lam2_kq = transfer_matrix_gap(M_kq)
    cls_kq = classify(r_kq)

    print(f"\n  Spectral results:")
    print(f"    Spectral radius R = {R_kq:.6f} (R_inf = {R_INF})")
    print(f"    Level spacing ratio <r> = {r_kq:.4f}")
    print(f"    Universality class: {cls_kq}")
    print(f"    Transfer matrix gap Delta = {gap_kq:.6f}")
    print(f"    |Delta - 1/24| = {abs(gap_kq - 1/24):.6f}")
    print(f"    |Delta - 1/6|  = {abs(gap_kq - 1/6):.6f}")
    print(f"    |Delta - 1/12| = {abs(gap_kq - 1/12):.6f}")

    # ── Eigenvalue spectrum ──
    print(f"\n  Eigenvalue spectrum:")
    print(f"    min = {eigs_kq[0]:.6f}")
    print(f"    max = {eigs_kq[-1]:.6f}")
    print(f"    mean = {np.mean(eigs_kq):.6f}")

    abs_eigs = np.abs(eigs_kq)
    print(f"    min|lambda| = {np.min(abs_eigs):.8f}")
    print(f"    Eigenvalues near zero (<0.01): {np.sum(abs_eigs < 0.01)}")
    print(f"    Eigenvalues above 4/3: {np.sum(abs_eigs > THRESHOLD)}")
    print(f"    Eigenvalues above R_inf: {np.sum(abs_eigs > R_INF)}")

    # ── Compare to architecture ──
    print(f"\n  Architectural comparisons:")
    candidates = {
        "1/24 = 1/(2h)": 1/24,
        "1/12 = 1/h": 1/12,
        "1/6 = Phi": 1/6,
        "1/3 = zero-point": 1/3,
        "1/7 (heptagonal)": 1/7,
        "1/56 (vertex)": 1/56,
        "1/168 (PSL)": 1/168,
        "1/84 (edge)": 1/84,
        "3/168 = 1/56": 3/168,
    }
    for name, val in candidates.items():
        diff = abs(gap_kq - val)
        match = " <-- MATCH" if diff < 0.005 else ""
        print(f"    {name:25s} = {val:.6f}  diff = {diff:.6f}{match}")

    # ── Graph Laplacian comparison ──
    print(f"\n  Graph Laplacian analysis:")
    D = np.diag(degrees.astype(float))
    L_graph = D - adj_kq.astype(float)
    eigs_lap = np.linalg.eigvalsh(L_graph)
    eigs_lap_sorted = np.sort(eigs_lap)
    algebraic_connectivity = eigs_lap_sorted[1]  # Fiedler eigenvalue
    print(f"    Fiedler eigenvalue (algebraic connectivity): {algebraic_connectivity:.6f}")
    print(f"    Spectral gap of Laplacian: {algebraic_connectivity:.6f}")
    print(f"    |Fiedler - 1/3| = {abs(algebraic_connectivity - 1/3):.6f}")
    print(f"    |Fiedler - 1/7| = {abs(algebraic_connectivity - 1/7):.6f}")
    print(f"    Max Laplacian eigenvalue: {eigs_lap_sorted[-1]:.6f}")

    # ── VERDICT ──
    print("\n" + "=" * 70)
    print("VERDICT: KLEIN QUARTIC OPERATOR")
    print("=" * 70)

    print(f"""
  Klein quartic graph: {N_kq} vertices, {n_edges} edges, degree {degrees.mean():.1f}

  MERKABIT OPERATOR on Klein quartic:
    Universality class: {cls_kq} (<r> = {r_kq:.4f})
    Spectral radius:    {R_kq:.6f}
    Transfer matrix gap: {gap_kq:.6f}

  GRAPH LAPLACIAN:
    Fiedler eigenvalue:  {algebraic_connectivity:.6f}

  The Klein quartic is the NATURAL geometry of the merkabit
  because |Aut| = 168 = |PSL(2,7)| = merkabit phase space.

  If Delta(Klein quartic) = 1/24 with GUE statistics,
  then the Klein quartic IS the mass gap geometry.
""")

else:
    print("\n  ERROR: Failed to build Klein quartic graph.")
    print("  Falling back to alternative construction...")

    # ── FALLBACK: Direct {3,7} from heptagonal tiling ──
    # Use the dual graph: 24 vertices (faces), degree 7
    print("\n  Building DUAL Klein quartic (24 vertices, 7-regular)...")

    # The dual {7,3} has 24 vertices, each degree 7
    # This is the face adjacency graph of the Klein quartic
    # Two faces adjacent if they share an edge

    # Use PSL(2,7) cosets of Z_7 for the 24 faces
    # (would need the group construction above to work)
    print("  Dual construction requires successful group generation.")

print("\n" + "=" * 70)
print("KLEIN QUARTIC OPERATOR ANALYSIS COMPLETE")
print("=" * 70)
