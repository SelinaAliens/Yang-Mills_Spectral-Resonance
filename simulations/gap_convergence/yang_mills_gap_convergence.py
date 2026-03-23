#!/usr/bin/env python3
"""
YANG-MILLS MASS GAP DYNAMICAL CONVERGENCE
============================================

Δ = 1/24 was derived algebraically from the merkabit architecture:
  - Ouroboros period h = 12 (Coxeter number of E₆)
  - Binary tetrahedral group |2T| = 24 = 2h
  - Mass gap Δ = 1/(2h) = 1/24

This simulation measures the isolation energy of the most confined
T₇₅ orbit — the singlet at maximum depth from Z₆₂ — as a function
of lattice size, and checks convergence to 1/24.

Three independent spectral methods:
  Method 1: T₇₅ subgraph Laplacian spectral gap
  Method 2: Ouroboros Floquet operator gap (12-step evolution)
  Method 3: Confinement random walk first-passage time

On both open cells (7-91) and torus cells (9-225).
T₇₅ operates on a torus (no boundary nodes). Open cells are
included for comparison only.

The T₇₅ subgraph: chirality ±1 nodes with direct edges between
them (each ±1 node has ~3 neighbours of opposite chirality).
Z₆₂ nodes: chirality 0 (the boundary stratum).

Usage: python yang_mills_gap_convergence.py
"""

import numpy as np
from collections import defaultdict, Counter
import time
import sys
import os

GATES = ['R', 'T', 'P', 'F', 'S']
NUM_GATES = 5
OUROBOROS_PERIOD = 12  # h(E₆)
TAU_DYNAMIC = 5
RANDOM_SEED = 42
TARGET_GAP = 1.0 / 24.0  # = 0.041667

# ============================================================================
# EISENSTEIN LATTICE (open boundary)
# ============================================================================

class EisensteinCell:
    UNIT_VECTORS = [(1,0),(-1,0),(0,1),(0,-1),(-1,-1),(1,1)]
    def __init__(self, radius):
        self.radius = radius
        self.nodes = []
        for a in range(-radius-1, radius+2):
            for b in range(-radius-1, radius+2):
                if a*a - a*b + b*b <= radius*radius:
                    self.nodes.append((a,b))
        self.num_nodes = len(self.nodes)
        self.node_index = {n: i for i, n in enumerate(self.nodes)}
        self.neighbours = defaultdict(list)
        node_set = set(self.nodes)
        for i, (a1,b1) in enumerate(self.nodes):
            for da,db in self.UNIT_VECTORS:
                nb = (a1+da, b1+db)
                if nb in node_set:
                    self.neighbours[i].append(self.node_index[nb])
        self.sublattice = [(a+b)%3 for (a,b) in self.nodes]
        self.chirality = [0 if s==0 else (+1 if s==1 else -1) for s in self.sublattice]
        self.coordination = [len(self.neighbours[i]) for i in range(self.num_nodes)]
        self.is_torus = False

# ============================================================================
# EISENSTEIN TORUS (periodic boundary)
# ============================================================================

class EisensteinTorus:
    UNIT_VECTORS = [(1,0),(-1,0),(0,1),(0,-1),(-1,-1),(1,1)]
    def __init__(self, L):
        self.L = L
        self.nodes = []
        for a in range(L):
            for b in range(L):
                self.nodes.append((a,b))
        self.num_nodes = len(self.nodes)
        self.node_index = {n: i for i, n in enumerate(self.nodes)}
        self.neighbours = defaultdict(list)
        for i, (a1,b1) in enumerate(self.nodes):
            for da,db in self.UNIT_VECTORS:
                nb = ((a1+da)%L, (b1+db)%L)
                j = self.node_index[nb]
                if j != i:
                    self.neighbours[i].append(j)
        self.sublattice = [(a+b)%3 for (a,b) in self.nodes]
        self.chirality = [0 if s==0 else (+1 if s==1 else -1) for s in self.sublattice]
        self.coordination = [len(self.neighbours[i]) for i in range(self.num_nodes)]
        self.is_torus = True


# ============================================================================
# T₇₅ SUBGRAPH EXTRACTION
# ============================================================================

def extract_t75_subgraph(lattice):
    """Extract the T₇₅ subgraph: nodes with chirality ±1,
    edges between adjacent ±1 nodes."""
    t75_nodes = [i for i in range(lattice.num_nodes) if lattice.chirality[i] != 0]
    z62_nodes = [i for i in range(lattice.num_nodes) if lattice.chirality[i] == 0]
    t75_set = set(t75_nodes)

    # Reindex T₇₅ nodes
    t75_reindex = {old: new for new, old in enumerate(t75_nodes)}
    n_t75 = len(t75_nodes)

    # Build T₇₅ adjacency matrix
    A = np.zeros((n_t75, n_t75))
    for old_i in t75_nodes:
        new_i = t75_reindex[old_i]
        for old_j in lattice.neighbours[old_i]:
            if old_j in t75_set:
                new_j = t75_reindex[old_j]
                A[new_i, new_j] = 1.0

    # Z₆₂ exposure: number of Z₆₂ neighbours per T₇₅ node
    z62_exposure = np.zeros(n_t75)
    for old_i in t75_nodes:
        new_i = t75_reindex[old_i]
        z62_count = sum(1 for j in lattice.neighbours[old_i] if lattice.chirality[j] == 0)
        z62_exposure[new_i] = z62_count

    # T₇₅ depth layers (distance from Z₆₂ within T₇₅ subgraph)
    # Layer 0: T₇₅ nodes adjacent to any Z₆₂ node (in full lattice)
    z62_set = set(z62_nodes)
    depth = np.full(n_t75, -1, dtype=int)
    layer0 = []
    for old_i in t75_nodes:
        new_i = t75_reindex[old_i]
        if any(j in z62_set for j in lattice.neighbours[old_i]):
            depth[new_i] = 0
            layer0.append(new_i)

    # BFS for deeper layers
    frontier = list(layer0)
    current_depth = 0
    while frontier:
        next_frontier = []
        for ni in frontier:
            old_i = t75_nodes[ni]
            for old_j in lattice.neighbours[old_i]:
                if old_j in t75_set:
                    nj = t75_reindex[old_j]
                    if depth[nj] == -1:
                        depth[nj] = current_depth + 1
                        next_frontier.append(nj)
        frontier = next_frontier
        current_depth += 1

    # Chirality of T₇₅ nodes
    chiralities = np.array([lattice.chirality[t75_nodes[i]] for i in range(n_t75)])

    return {
        'n': n_t75,
        'nodes': t75_nodes,
        'reindex': t75_reindex,
        'A': A,
        'z62_exposure': z62_exposure,
        'depth': depth,
        'max_depth': int(depth.max()) if n_t75 > 0 else 0,
        'chiralities': chiralities,
    }


# ============================================================================
# METHOD 1: LAPLACIAN SPECTRAL GAP
# ============================================================================

def laplacian_gap(A):
    """Compute spectral gap and bandwidth of graph Laplacian."""
    n = A.shape[0]
    if n < 2:
        return {'gap': 0, 'bandwidth': 0, 'gap_over_bw': 0, 'eigenvalues': np.array([])}

    D = np.diag(A.sum(axis=1))
    L = D - A
    eigvals = np.sort(np.linalg.eigvalsh(L))

    # Gap = smallest nonzero eigenvalue
    gap = 0
    for e in eigvals:
        if e > 1e-10:
            gap = e
            break

    bandwidth = eigvals[-1]
    gap_over_bw = gap / bandwidth if bandwidth > 0 else 0

    return {
        'gap': gap,
        'bandwidth': bandwidth,
        'gap_over_bw': gap_over_bw,
        'eigenvalues': eigvals,
    }


# ============================================================================
# METHOD 2: OUROBOROS FLOQUET OPERATOR
# ============================================================================

def find_valid_assignment(lattice, rng):
    """Find one valid pentachoric assignment."""
    for _ in range(10000):
        n = lattice.num_nodes
        assignment = [-1] * n
        order = rng.permutation(n)
        ok = True
        for idx in order:
            forbidden = set()
            for nbr in lattice.neighbours[idx]:
                if assignment[nbr] >= 0:
                    forbidden.add(assignment[nbr] % NUM_GATES)
            available = [g for g in range(NUM_GATES) if g not in forbidden]
            if not available:
                ok = False
                break
            assignment[idx] = int(rng.choice(available))
        if ok:
            return assignment
    return None


def floquet_gap(lattice, t75_info, rng, num_assignments=10):
    """Compute the Floquet gap over one ouroboros period (12 steps).

    At each time step t, the absent gate at node i is:
      absent(i,t) = (base_i + chirality_i * t) % 5

    Two T₇₅ nodes i,j are coupled at time t if:
      - They are adjacent
      - Their absent gates at time t are different

    The Floquet transition matrix over period T=12:
      U = M(11) × M(10) × ... × M(0)
    where M(t) is the stochastic coupling matrix at time t.

    Mass gap = -ln|λ₁| / T where λ₁ is second-largest eigenvalue.
    """
    n = t75_info['n']
    if n < 2:
        return {'floquet_gap': 0, 'floquet_eigenvalues': np.array([])}

    all_gaps = []
    all_second_evals = []

    for _ in range(num_assignments):
        assignment = find_valid_assignment(lattice, rng)
        if assignment is None:
            continue

        # Build Floquet operator over ouroboros period
        U = np.eye(n)

        for t in range(OUROBOROS_PERIOD):
            # Coupling matrix at time t
            M = np.zeros((n, n))

            for new_i in range(n):
                old_i = t75_info['nodes'][new_i]
                base_i = assignment[old_i]
                chi_i = lattice.chirality[old_i]
                absent_i = (base_i + chi_i * t) % NUM_GATES

                total_coupling = 0
                for old_j in lattice.neighbours[old_i]:
                    if old_j not in t75_info['reindex']:
                        continue
                    new_j = t75_info['reindex'][old_j]
                    base_j = assignment[old_j]
                    chi_j = lattice.chirality[old_j]
                    absent_j = (base_j + chi_j * t) % NUM_GATES

                    if absent_i != absent_j:
                        coupling = 1.0 / max(1, len([nb for nb in lattice.neighbours[old_i]
                                                      if nb in t75_info['reindex']]))
                        M[new_i, new_j] = coupling
                        total_coupling += coupling

                # Diagonal: probability of staying
                M[new_i, new_i] = max(0, 1.0 - total_coupling)

            U = M @ U

        # Eigenvalues of Floquet operator
        eigvals = np.linalg.eigvals(U)
        mags = np.sort(np.abs(eigvals))[::-1]

        if len(mags) >= 2 and mags[0] > 1e-10:
            second = mags[1]
            if second > 1e-15:
                gap = -np.log(second) / OUROBOROS_PERIOD
                all_gaps.append(gap)
                all_second_evals.append(second)

    if all_gaps:
        return {
            'floquet_gap': np.mean(all_gaps),
            'floquet_gap_std': np.std(all_gaps),
            'floquet_second_eval': np.mean(all_second_evals),
            'floquet_n_samples': len(all_gaps),
        }
    return {'floquet_gap': 0, 'floquet_gap_std': 0, 'floquet_second_eval': 0, 'floquet_n_samples': 0}


# ============================================================================
# METHOD 3: CONFINEMENT RANDOM WALK
# ============================================================================

def confinement_walk(lattice, t75_info, rng, n_walks=10000, max_steps=1000):
    """Random walk on T₇₅ subgraph. Measure:
    - Mean first-passage time to reach a T₇₅ node adjacent to Z₆₂
      starting from the deepest T₇₅ node
    - Inverse of this = mass gap in lattice units
    """
    n = t75_info['n']
    if n < 2 or t75_info['max_depth'] < 1:
        return {'walk_gap': 0, 'mean_fpt': 0, 'max_depth_used': 0}

    # Start from deepest nodes
    max_d = t75_info['max_depth']
    deep_nodes = [i for i in range(n) if t75_info['depth'][i] == max_d]
    if not deep_nodes:
        deep_nodes = [i for i in range(n) if t75_info['depth'][i] == max_d - 1]

    # Surface nodes (depth 0 = adjacent to Z₆₂)
    surface = set(i for i in range(n) if t75_info['depth'][i] == 0)

    # Build T₇₅ neighbour lists
    t75_nbrs = defaultdict(list)
    A = t75_info['A']
    for i in range(n):
        for j in range(n):
            if A[i,j] > 0:
                t75_nbrs[i].append(j)

    fpts = []
    for _ in range(n_walks):
        pos = int(rng.choice(deep_nodes))
        for step in range(1, max_steps + 1):
            if pos in surface:
                fpts.append(step)
                break
            nbrs = t75_nbrs[pos]
            if not nbrs:
                break
            pos = int(rng.choice(nbrs))

    if fpts:
        mean_fpt = np.mean(fpts)
        walk_gap = 1.0 / mean_fpt if mean_fpt > 0 else 0
        return {
            'walk_gap': walk_gap,
            'mean_fpt': mean_fpt,
            'max_depth_used': max_d,
            'n_reached': len(fpts),
            'n_walks': n_walks,
        }
    return {'walk_gap': 0, 'mean_fpt': float('inf'), 'max_depth_used': max_d,
            'n_reached': 0, 'n_walks': n_walks}


# ============================================================================
# METHOD 4: NORMALIZED ADJACENCY SPECTRAL GAP
# ============================================================================

def normalized_adjacency_gap(A):
    """Spectral gap of the normalized adjacency matrix.

    For the normalized adjacency A_norm = D^{-1/2} A D^{-1/2},
    eigenvalues are in [-1, 1]. The spectral gap is 1 - λ₁
    where λ₁ is the second-largest eigenvalue.
    """
    n = A.shape[0]
    if n < 2:
        return {'norm_gap': 0, 'norm_eigenvalues': np.array([])}

    d = A.sum(axis=1)
    d_inv_sqrt = np.zeros(n)
    for i in range(n):
        if d[i] > 0:
            d_inv_sqrt[i] = 1.0 / np.sqrt(d[i])

    D_inv_sqrt = np.diag(d_inv_sqrt)
    A_norm = D_inv_sqrt @ A @ D_inv_sqrt

    eigvals = np.sort(np.linalg.eigvalsh(A_norm))[::-1]

    # Second-largest eigenvalue
    if len(eigvals) >= 2:
        gap = 1.0 - eigvals[1]
    else:
        gap = 0

    return {
        'norm_gap': gap,
        'norm_eigenvalues': eigvals,
    }


# ============================================================================
# MAIN
# ============================================================================

def main():
    t_start = time.time()
    output_path = os.path.join(os.path.dirname(os.path.abspath(__file__)),
                               'yang_mills_gap_output.txt')

    class Tee:
        def __init__(self, fp):
            self.terminal = sys.stdout
            self.file = open(fp, 'w', encoding='utf-8')
        def write(self, msg):
            try: self.terminal.write(msg)
            except UnicodeEncodeError:
                self.terminal.write(msg.encode('ascii','replace').decode('ascii'))
            self.file.write(msg)
        def flush(self):
            self.terminal.flush(); self.file.flush()

    tee = Tee(output_path)
    sys.stdout = tee

    rng = np.random.default_rng(RANDOM_SEED)

    print("=" * 90)
    print("  YANG-MILLS MASS GAP DYNAMICAL CONVERGENCE")
    print(f"  Algebraic prediction: Delta = 1/24 = {TARGET_GAP:.6f}")
    print(f"  From: ouroboros period h = 12, binary tetrahedral |2T| = 24 = 2h")
    print("=" * 90)
    print()

    # ══════════════════════════════════════════════════════════════════════
    # BUILD LATTICES
    # ══════════════════════════════════════════════════════════════════════

    open_configs = [(1,7), (2,19), (3,37), (4,61), (5,91)]
    torus_configs = [(3,9), (6,36), (9,81), (12,144), (15,225)]

    print("  LATTICE INVENTORY:")
    print()

    open_lattices = {}
    for r, n in open_configs:
        cell = EisensteinCell(r)
        assert cell.num_nodes == n
        open_lattices[n] = cell
        t75 = extract_t75_subgraph(cell)
        print(f"  Open r={r} ({n}n): T75={t75['n']} nodes, max_depth={t75['max_depth']}, "
              f"Z62_exposure range=[{t75['z62_exposure'].min():.0f},{t75['z62_exposure'].max():.0f}]")

    print()

    torus_lattices = {}
    for L, n in torus_configs:
        torus = EisensteinTorus(L)
        assert torus.num_nodes == n
        torus_lattices[n] = torus
        t75 = extract_t75_subgraph(torus)
        print(f"  Torus L={L} ({n}n): T75={t75['n']} nodes, max_depth={t75['max_depth']}, "
              f"Z62_exposure range=[{t75['z62_exposure'].min():.0f},{t75['z62_exposure'].max():.0f}]")

    print()

    # ══════════════════════════════════════════════════════════════════════
    # PART 1: LAPLACIAN SPECTRAL GAP — OPEN CELLS
    # ══════════════════════════════════════════════════════════════════════
    print("=" * 90)
    print("  PART 1: LAPLACIAN SPECTRAL GAP (open cells)")
    print("=" * 90)
    print()

    print(f"  {'Nodes':>5} {'n_T75':>6} | {'gap':>10} {'bandwidth':>10} {'gap/bw':>10} "
          f"{'|gap/bw - 1/24|':>15} {'gap*n_T75':>10}")
    print("  " + "-" * 75)

    open_results = {}
    for r, n in open_configs:
        t75 = extract_t75_subgraph(open_lattices[n])
        lg = laplacian_gap(t75['A'])
        gap_bw = lg['gap_over_bw']
        dev = abs(gap_bw - TARGET_GAP)
        gap_n = lg['gap'] * t75['n']
        open_results[n] = {'t75': t75, 'laplacian': lg}
        print(f"  {n:>5} {t75['n']:>6} | {lg['gap']:>10.6f} {lg['bandwidth']:>10.4f} "
              f"{gap_bw:>10.6f} {dev:>15.6f} {gap_n:>10.4f}")

    print()

    # ══════════════════════════════════════════════════════════════════════
    # PART 2: LAPLACIAN SPECTRAL GAP — TORUS
    # ══════════════════════════════════════════════════════════════════════
    print("=" * 90)
    print("  PART 2: LAPLACIAN SPECTRAL GAP (torus — correct T75 topology)")
    print("=" * 90)
    print()

    print(f"  {'L':>3} {'Nodes':>5} {'n_T75':>6} | {'gap':>10} {'bandwidth':>10} {'gap/bw':>10} "
          f"{'|gap/bw - 1/24|':>15} {'gap*n_T75':>10}")
    print("  " + "-" * 80)

    torus_results = {}
    for L, n in torus_configs:
        t75 = extract_t75_subgraph(torus_lattices[n])
        lg = laplacian_gap(t75['A'])
        gap_bw = lg['gap_over_bw']
        dev = abs(gap_bw - TARGET_GAP)
        gap_n = lg['gap'] * t75['n']
        torus_results[n] = {'t75': t75, 'laplacian': lg}
        print(f"  {L:>3} {n:>5} {t75['n']:>6} | {lg['gap']:>10.6f} {lg['bandwidth']:>10.4f} "
              f"{gap_bw:>10.6f} {dev:>15.6f} {gap_n:>10.4f}")

    print()

    # ══════════════════════════════════════════════════════════════════════
    # PART 3: NORMALIZED ADJACENCY GAP
    # ══════════════════════════════════════════════════════════════════════
    print("=" * 90)
    print("  PART 3: NORMALIZED ADJACENCY SPECTRAL GAP")
    print("  (1 - lambda_1 of D^{-1/2} A D^{-1/2})")
    print("=" * 90)
    print()

    print(f"  {'Type':>6} {'Nodes':>5} {'n_T75':>6} | {'norm_gap':>10} "
          f"{'|ng - 1/24|':>12} {'24*ng':>8} {'ng*12':>8}")
    print("  " + "-" * 65)

    for r, n in open_configs:
        t75 = open_results[n]['t75']
        ng = normalized_adjacency_gap(t75['A'])
        dev = abs(ng['norm_gap'] - TARGET_GAP)
        open_results[n]['norm_adj'] = ng
        print(f"  {'Open':>6} {n:>5} {t75['n']:>6} | {ng['norm_gap']:>10.6f} "
              f"{dev:>12.6f} {24*ng['norm_gap']:>8.4f} {12*ng['norm_gap']:>8.4f}")

    for L, n in torus_configs:
        t75 = torus_results[n]['t75']
        ng = normalized_adjacency_gap(t75['A'])
        dev = abs(ng['norm_gap'] - TARGET_GAP)
        torus_results[n]['norm_adj'] = ng
        print(f"  {'Tor':>6} {n:>5} {t75['n']:>6} | {ng['norm_gap']:>10.6f} "
              f"{dev:>12.6f} {24*ng['norm_gap']:>8.4f} {12*ng['norm_gap']:>8.4f}")

    print()

    # ══════════════════════════════════════════════════════════════════════
    # PART 4: OUROBOROS FLOQUET GAP — TORUS
    # ══════════════════════════════════════════════════════════════════════
    print("=" * 90)
    print("  PART 4: OUROBOROS FLOQUET GAP (12-step evolution)")
    print("  gap = -ln|lambda_1| / 12  (per time step)")
    print("=" * 90)
    print()

    print(f"  {'Type':>6} {'Nodes':>5} {'n_T75':>6} | {'floquet_gap':>12} {'|fg-1/24|':>10} "
          f"{'24*fg':>8} {'|lambda_1|':>10} {'samples':>8}")
    print("  " + "-" * 80)

    # Open cells
    for r, n in open_configs:
        t75 = open_results[n]['t75']
        fg = floquet_gap(open_lattices[n], t75, np.random.default_rng(RANDOM_SEED + n))
        dev = abs(fg['floquet_gap'] - TARGET_GAP)
        open_results[n]['floquet'] = fg
        print(f"  {'Open':>6} {n:>5} {t75['n']:>6} | {fg['floquet_gap']:>12.6f} "
              f"{dev:>10.6f} {24*fg['floquet_gap']:>8.4f} "
              f"{fg['floquet_second_eval']:>10.6f} {fg['floquet_n_samples']:>8}")

    # Torus cells (skip L=15 for speed if needed)
    for L, n in torus_configs:
        if n > 144:
            n_assign = 5
        else:
            n_assign = 10
        t75 = torus_results[n]['t75']
        fg = floquet_gap(torus_lattices[n], t75, np.random.default_rng(RANDOM_SEED + n),
                        num_assignments=n_assign)
        dev = abs(fg['floquet_gap'] - TARGET_GAP)
        torus_results[n]['floquet'] = fg
        print(f"  {'Tor':>6} {n:>5} {t75['n']:>6} | {fg['floquet_gap']:>12.6f} "
              f"{dev:>10.6f} {24*fg['floquet_gap']:>8.4f} "
              f"{fg['floquet_second_eval']:>10.6f} {fg['floquet_n_samples']:>8}")

    print()

    # ══════════════════════════════════════════════════════════════════════
    # PART 5: RANDOM WALK CONFINEMENT — OPEN CELLS ONLY
    # ══════════════════════════════════════════════════════════════════════
    print("=" * 90)
    print("  PART 5: RANDOM WALK FIRST-PASSAGE TIME (open cells)")
    print("  Start from deepest T75 node, walk to Z62 surface")
    print("  gap = 1 / mean_first_passage_time")
    print("=" * 90)
    print()

    print(f"  {'Nodes':>5} {'n_T75':>6} {'depth':>6} | {'mean_FPT':>10} {'walk_gap':>10} "
          f"{'|wg-1/24|':>10} {'24*wg':>8} {'reached':>8}")
    print("  " + "-" * 70)

    for r, n in open_configs:
        t75 = open_results[n]['t75']
        wk = confinement_walk(open_lattices[n], t75,
                             np.random.default_rng(RANDOM_SEED + n + 1000))
        dev = abs(wk['walk_gap'] - TARGET_GAP)
        open_results[n]['walk'] = wk
        print(f"  {n:>5} {t75['n']:>6} {wk['max_depth_used']:>6} | "
              f"{wk['mean_fpt']:>10.2f} {wk['walk_gap']:>10.6f} "
              f"{dev:>10.6f} {24*wk['walk_gap']:>8.4f} "
              f"{wk.get('n_reached',0):>8}/{wk.get('n_walks',0)}")

    print()

    # ══════════════════════════════════════════════════════════════════════
    # PART 6: DEPTH-RESOLVED ISOLATION ENERGY
    # ══════════════════════════════════════════════════════════════════════
    print("=" * 90)
    print("  PART 6: DEPTH-RESOLVED ISOLATION ENERGY")
    print("  Eigenmode localization at each T75 depth layer")
    print("=" * 90)
    print()

    for r, n in open_configs:
        t75 = open_results[n]['t75']
        if t75['n'] < 3:
            continue

        A = t75['A']
        D = np.diag(A.sum(axis=1))
        L = D - A
        eigvals, eigvecs = np.linalg.eigh(L)

        print(f"  {n}-node cell (T75: {t75['n']} nodes, max depth {t75['max_depth']}):")

        # For each depth layer, compute the projection of the gap eigenmode
        if t75['max_depth'] >= 0:
            # Gap eigenmode = eigenmode with smallest nonzero eigenvalue
            gap_idx = 0
            for i, e in enumerate(eigvals):
                if e > 1e-10:
                    gap_idx = i
                    break

            gap_mode = eigvecs[:, gap_idx]

            print(f"    Gap eigenvalue: {eigvals[gap_idx]:.6f}")
            print(f"    {'Depth':>6} {'Nodes':>6} {'|psi|^2':>10} {'|psi|^2/node':>12} "
                  f"{'mean Z62 exp':>12}")

            for d in range(t75['max_depth'] + 1):
                nodes_at_d = [i for i in range(t75['n']) if t75['depth'][i] == d]
                if nodes_at_d:
                    weight = np.sum(gap_mode[nodes_at_d]**2)
                    weight_per = weight / len(nodes_at_d)
                    mean_z62 = np.mean(t75['z62_exposure'][nodes_at_d])
                    print(f"    {d:>6} {len(nodes_at_d):>6} {weight:>10.6f} "
                          f"{weight_per:>12.6f} {mean_z62:>12.2f}")

        # Also print first few eigenvalues
        n_show = min(8, len(eigvals))
        print(f"    First {n_show} eigenvalues: {', '.join(f'{e:.4f}' for e in eigvals[:n_show])}")
        print()

    # Same for torus
    print("  TORUS:")
    print()
    for L, n in torus_configs:
        t75 = torus_results[n]['t75']
        if t75['n'] < 3:
            continue

        A = t75['A']
        D = np.diag(A.sum(axis=1))
        L_mat = D - A
        eigvals = np.sort(np.linalg.eigvalsh(L_mat))

        n_show = min(10, len(eigvals))
        print(f"  Torus L={L} ({n}n, T75: {t75['n']}n): "
              f"first {n_show} eigenvalues:")
        print(f"    {', '.join(f'{e:.6f}' for e in eigvals[:n_show])}")

        # Spectral gap / various normalizations
        gap = 0
        for e in eigvals:
            if e > 1e-10:
                gap = e
                break
        bw = eigvals[-1]

        print(f"    gap={gap:.6f}, bw={bw:.4f}, gap/bw={gap/bw:.6f}, "
              f"gap*n={gap*t75['n']:.4f}, gap*n/bw={gap*t75['n']/bw:.4f}")

        # Check gap / (2*pi/n) = normalized gap
        norm_gap = gap * t75['n'] / (2 * np.pi)
        print(f"    gap*n/(2pi)={norm_gap:.6f}")
        print()

    # ══════════════════════════════════════════════════════════════════════
    # PART 7: CONVERGENCE SUMMARY
    # ══════════════════════════════════════════════════════════════════════
    print("=" * 90)
    print(f"  PART 7: CONVERGENCE TO 1/24 = {TARGET_GAP:.6f}")
    print("=" * 90)
    print()

    # Collect all gap measures for torus
    print("  TORUS CONVERGENCE (correct topology):")
    print(f"  {'L':>3} {'n':>5} {'n_T75':>6} | {'Lap gap/bw':>11} {'Norm adj':>10} "
          f"{'Floquet':>10} | closest to 1/24")
    print("  " + "-" * 75)

    for L, n in torus_configs:
        t75_n = torus_results[n]['t75']['n']
        lgbw = torus_results[n]['laplacian']['gap_over_bw']
        ng = torus_results[n]['norm_adj']['norm_gap']
        fg = torus_results[n].get('floquet', {}).get('floquet_gap', 0)

        measures = {'Lap': lgbw, 'Norm': ng, 'Floq': fg}
        closest = min(measures, key=lambda k: abs(measures[k] - TARGET_GAP))
        closest_val = measures[closest]
        dev = abs(closest_val - TARGET_GAP)

        print(f"  {L:>3} {n:>5} {t75_n:>6} | {lgbw:>11.6f} {ng:>10.6f} "
              f"{fg:>10.6f} | {closest}: {closest_val:.6f} (dev={dev:.6f})")

    print()

    # Check which measure converges
    print("  CONVERGENCE ANALYSIS:")
    print()

    for method_name, method_key in [('Laplacian gap/bw', 'laplacian'),
                                      ('Normalized adj gap', 'norm_adj'),
                                      ('Floquet gap', 'floquet')]:
        vals = []
        sizes = []
        for L, n in torus_configs:
            if method_key == 'laplacian':
                v = torus_results[n]['laplacian']['gap_over_bw']
            elif method_key == 'norm_adj':
                v = torus_results[n]['norm_adj']['norm_gap']
            elif method_key == 'floquet':
                v = torus_results[n].get('floquet', {}).get('floquet_gap', 0)
            vals.append(v)
            sizes.append(n)

        vals = np.array(vals)
        devs = np.abs(vals - TARGET_GAP)

        # Is it converging?
        if len(vals) >= 3:
            # Check if deviation decreases with size
            decreasing = all(devs[i] >= devs[i+1] for i in range(len(devs)-1))
            trend = "CONVERGING" if decreasing else "NOT MONOTONE"

            # Extrapolate
            if vals[-1] != vals[0]:
                # Fit 1/n model: val = a + b/n
                ns = np.array(sizes, dtype=float)
                try:
                    p = np.polyfit(1.0/ns, vals, 1)
                    asymptote = p[1]
                    asym_dev = abs(asymptote - TARGET_GAP)
                except:
                    asymptote = vals[-1]
                    asym_dev = devs[-1]
            else:
                asymptote = vals[-1]
                asym_dev = devs[-1]
        else:
            trend = "INSUFFICIENT DATA"
            asymptote = vals[-1] if len(vals) > 0 else 0
            asym_dev = abs(asymptote - TARGET_GAP)

        print(f"  {method_name}:")
        print(f"    Values: {' -> '.join(f'{v:.6f}' for v in vals)}")
        print(f"    Deviations from 1/24: {' -> '.join(f'{d:.6f}' for d in devs)}")
        print(f"    Trend: {trend}")
        print(f"    Extrapolated asymptote: {asymptote:.6f} (dev from 1/24 = {asym_dev:.6f})")
        print(f"    24 × asymptote = {24*asymptote:.4f} (should be 1.0000)")
        print()

    # ══════════════════════════════════════════════════════════════════════
    # PART 8: ALTERNATIVE NORMALIZATIONS
    # ══════════════════════════════════════════════════════════════════════
    print("=" * 90)
    print("  PART 8: ALTERNATIVE NORMALIZATIONS")
    print("  Testing: gap × f(n) = 1/24 for various f(n)")
    print("=" * 90)
    print()

    for L, n in torus_configs:
        lg = torus_results[n]['laplacian']
        t75_n = torus_results[n]['t75']['n']
        gap = lg['gap']
        bw = lg['bandwidth']

        norms = {
            'gap/bw': gap/bw if bw > 0 else 0,
            'gap': gap,
            'gap*sqrt(n)': gap * np.sqrt(t75_n),
            'gap*n': gap * t75_n,
            'gap*n/bw': gap * t75_n / bw if bw > 0 else 0,
            'gap*n/(2pi)': gap * t75_n / (2*np.pi),
            'gap/(bw/n)': gap / (bw/t75_n) if bw > 0 else 0,
            '(gap/bw)*12': (gap/bw)*12 if bw > 0 else 0,
            '(gap/bw)*24': (gap/bw)*24 if bw > 0 else 0,
        }

        print(f"  Torus L={L} (n={n}, T75={t75_n}):")
        for name, val in norms.items():
            dev = abs(val - TARGET_GAP)
            marker = " <-- MATCH" if dev < 0.005 else ""
            print(f"    {name:>20}: {val:>12.6f}  (dev={dev:.6f}){marker}")
        print()

    # ══════════════════════════════════════════════════════════════════════
    # FINDINGS
    # ══════════════════════════════════════════════════════════════════════
    print("=" * 90)
    print("  FINDINGS")
    print("=" * 90)
    print()

    elapsed = time.time() - t_start
    print(f"  Runtime: {elapsed:.1f}s ({elapsed/60:.1f}m)")
    print()
    print("=" * 90)

    sys.stdout = tee.terminal
    tee.file.close()
    print(f"\n  Output saved to: {output_path}")


if __name__ == '__main__':
    main()
