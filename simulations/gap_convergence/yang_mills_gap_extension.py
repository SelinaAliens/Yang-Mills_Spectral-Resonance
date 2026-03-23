#!/usr/bin/env python3
"""
YANG-MILLS GAP EXTENSION: L=18, 21, 24
========================================

Extends the torus Laplacian and normalized adjacency gap
to larger lattices to determine:
  1. Does the normalized adjacency gap converge to 1/24?
  2. Or does the L=12 crossing stand alone?

L=24 is 576 nodes (384 T₇₅) — still tractable for eigendecomposition.
"""

import numpy as np
from collections import defaultdict
import time
import sys
import os

NUM_GATES = 5
TARGET_GAP = 1.0 / 24.0

class EisensteinTorus:
    UNIT_VECTORS = [(1,0),(-1,0),(0,1),(0,-1),(-1,-1),(1,1)]
    def __init__(self, L):
        self.L = L
        self.nodes = [(a,b) for a in range(L) for b in range(L)]
        self.num_nodes = len(self.nodes)
        self.node_index = {n: i for i, n in enumerate(self.nodes)}
        self.neighbours = defaultdict(list)
        for i, (a1,b1) in enumerate(self.nodes):
            for da,db in self.UNIT_VECTORS:
                nb = ((a1+da)%L, (b1+db)%L)
                j = self.node_index[nb]
                if j != i:
                    self.neighbours[i].append(j)
        self.chirality = [0 if (a+b)%3==0 else (+1 if (a+b)%3==1 else -1)
                         for (a,b) in self.nodes]

def extract_t75_and_compute(torus):
    t75_nodes = [i for i in range(torus.num_nodes) if torus.chirality[i] != 0]
    t75_set = set(t75_nodes)
    t75_reindex = {old: new for new, old in enumerate(t75_nodes)}
    n = len(t75_nodes)

    A = np.zeros((n, n))
    for old_i in t75_nodes:
        new_i = t75_reindex[old_i]
        for old_j in torus.neighbours[old_i]:
            if old_j in t75_set:
                A[new_i, t75_reindex[old_j]] = 1.0

    # Laplacian
    D = np.diag(A.sum(axis=1))
    L = D - A
    eigvals_L = np.sort(np.linalg.eigvalsh(L))

    gap_L = 0
    for e in eigvals_L:
        if e > 1e-10:
            gap_L = e
            break
    bw_L = eigvals_L[-1]

    # Normalized adjacency
    d = A.sum(axis=1)
    d_inv_sqrt = np.where(d > 0, 1.0 / np.sqrt(d), 0)
    A_norm = np.diag(d_inv_sqrt) @ A @ np.diag(d_inv_sqrt)
    eigvals_N = np.sort(np.linalg.eigvalsh(A_norm))[::-1]
    norm_gap = 1.0 - eigvals_N[1] if len(eigvals_N) >= 2 else 0

    return {
        'n_t75': n,
        'gap_L': gap_L,
        'bw_L': bw_L,
        'gap_over_bw': gap_L / bw_L if bw_L > 0 else 0,
        'norm_gap': norm_gap,
        'first_eigs': eigvals_L[:8],
    }

def main():
    t_start = time.time()
    output_path = os.path.join(os.path.dirname(os.path.abspath(__file__)),
                               'yang_mills_gap_extension_output.txt')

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

    print("=" * 90)
    print("  YANG-MILLS GAP EXTENSION: L = 3, 6, 9, 12, 15, 18, 21, 24")
    print(f"  Target: 1/24 = {TARGET_GAP:.6f}")
    print("=" * 90)
    print()

    all_L = [3, 6, 9, 12, 15, 18, 21, 24]
    results = []

    print(f"  {'L':>3} {'n':>5} {'n_T75':>6} | {'gap':>10} {'bw':>6} {'gap/bw':>10} "
          f"{'|g/b-1/24|':>11} {'norm_gap':>10} {'|ng-1/24|':>11} {'time':>6}")
    print("  " + "-" * 90)

    for L in all_L:
        t0 = time.time()
        torus = EisensteinTorus(L)
        r = extract_t75_and_compute(torus)
        dt = time.time() - t0

        dev_gb = abs(r['gap_over_bw'] - TARGET_GAP)
        dev_ng = abs(r['norm_gap'] - TARGET_GAP)

        results.append({'L': L, 'n': L*L, **r, 'dt': dt})

        marker_gb = " <--" if dev_gb < 0.005 else ""
        marker_ng = " <--" if dev_ng < 0.005 else ""

        print(f"  {L:>3} {L*L:>5} {r['n_t75']:>6} | {r['gap_L']:>10.6f} {r['bw_L']:>6.2f} "
              f"{r['gap_over_bw']:>10.6f} {dev_gb:>11.6f}{marker_gb} "
              f"{r['norm_gap']:>10.6f} {dev_ng:>11.6f}{marker_ng} {dt:>5.1f}s")

    print()

    # ══════════════════════════════════════════════════════════════════════
    # CONVERGENCE ANALYSIS
    # ══════════════════════════════════════════════════════════════════════
    print("=" * 90)
    print("  CONVERGENCE ANALYSIS")
    print("=" * 90)
    print()

    Ls = np.array([r['L'] for r in results], dtype=float)
    ns = np.array([r['n_t75'] for r in results], dtype=float)
    gb = np.array([r['gap_over_bw'] for r in results])
    ng = np.array([r['norm_gap'] for r in results])

    # ── Laplacian gap/bw ──
    print("  LAPLACIAN gap/bw:")
    print(f"    Values: {' -> '.join(f'{v:.6f}' for v in gb)}")
    print(f"    Dev:    {' -> '.join(f'{abs(v-TARGET_GAP):.6f}' for v in gb)}")

    # Does it cross 1/24?
    for i in range(len(gb)-1):
        if (gb[i] - TARGET_GAP) * (gb[i+1] - TARGET_GAP) < 0:
            # Linear interpolation for crossing point
            L_cross = Ls[i] + (TARGET_GAP - gb[i]) / (gb[i+1] - gb[i]) * (Ls[i+1] - Ls[i])
            print(f"    CROSSES 1/24 between L={Ls[i]:.0f} and L={Ls[i+1]:.0f}")
            print(f"    Interpolated crossing at L = {L_cross:.1f}")

    # Fit: gap/bw = c / L^alpha
    log_L = np.log(Ls[1:])  # skip L=3
    log_gb = np.log(gb[1:])
    p = np.polyfit(log_L, log_gb, 1)
    alpha = -p[0]
    c = np.exp(p[1])
    print(f"    Power law fit (L>=6): gap/bw = {c:.4f} / L^{alpha:.4f}")
    print(f"    At L=12: predicted = {c / 12**alpha:.6f}, actual = {gb[3]:.6f}")

    # 1/L^2 fit (expected for Laplacian on torus)
    gb_times_L2 = gb * Ls**2
    print(f"    gap/bw * L^2: {' -> '.join(f'{v:.4f}' for v in gb_times_L2)}")
    print(f"    If constant, gap/bw = C/L^2 with C = {np.mean(gb_times_L2[2:]):.4f}")
    C_L2 = np.mean(gb_times_L2[2:])
    print(f"    1/24 = C/L^2 at L = sqrt(24*C) = {np.sqrt(24*C_L2):.2f}")

    print()

    # ── Normalized adjacency gap ──
    print("  NORMALIZED ADJACENCY GAP:")
    print(f"    Values: {' -> '.join(f'{v:.6f}' for v in ng)}")
    print(f"    Dev:    {' -> '.join(f'{abs(v-TARGET_GAP):.6f}' for v in ng)}")

    # Check monotonic convergence
    decreasing = all(ng[i] >= ng[i+1] for i in range(len(ng)-1))
    print(f"    Monotonically decreasing: {decreasing}")

    # Does it cross 1/24?
    for i in range(len(ng)-1):
        if (ng[i] - TARGET_GAP) * (ng[i+1] - TARGET_GAP) < 0:
            L_cross = Ls[i] + (TARGET_GAP - ng[i]) / (ng[i+1] - ng[i]) * (Ls[i+1] - Ls[i])
            print(f"    CROSSES 1/24 between L={Ls[i]:.0f} and L={Ls[i+1]:.0f}")
            print(f"    Interpolated crossing at L = {L_cross:.1f}")

    # Power law fit
    log_ng = np.log(ng[1:])
    p_ng = np.polyfit(log_L, log_ng, 1)
    alpha_ng = -p_ng[0]
    c_ng = np.exp(p_ng[1])
    print(f"    Power law fit (L>=6): norm_gap = {c_ng:.4f} / L^{alpha_ng:.4f}")

    # 1/L^2 fit
    ng_times_L2 = ng * Ls**2
    print(f"    norm_gap * L^2: {' -> '.join(f'{v:.4f}' for v in ng_times_L2)}")

    # Extrapolation: 1/n model
    x_inv = 1.0 / ns
    p_extrap = np.polyfit(x_inv[2:], ng[2:], 1)
    asym_ng = p_extrap[1]
    print(f"    1/n extrapolation (from L>=9): asymptote = {asym_ng:.6f}")
    print(f"    24 * asymptote = {24*asym_ng:.4f}")
    print(f"    Deviation from 1/24 = {abs(asym_ng - TARGET_GAP):.6f}")

    # Also fit with 1/L^2 model
    x_L2 = 1.0 / Ls**2
    p_L2 = np.polyfit(x_L2[2:], ng[2:], 1)
    asym_L2 = p_L2[1]
    print(f"    1/L^2 extrapolation (from L>=9): asymptote = {asym_L2:.6f}")
    print(f"    24 * asymptote = {24*asym_L2:.4f}")

    print()

    # ══════════════════════════════════════════════════════════════════════
    # THE L=12 RESONANCE
    # ══════════════════════════════════════════════════════════════════════
    print("=" * 90)
    print("  THE L=12 RESONANCE")
    print("=" * 90)
    print()

    idx_12 = next(i for i, r in enumerate(results) if r['L'] == 12)
    r12 = results[idx_12]

    # At L=12 = h(E6), what is the gap?
    print(f"  At L = 12 = h(E6):")
    print(f"    Laplacian gap/bw = {r12['gap_over_bw']:.6f}")
    print(f"    Deviation from 1/24 = {abs(r12['gap_over_bw'] - TARGET_GAP):.6f}")
    print(f"    24 * gap/bw = {24 * r12['gap_over_bw']:.4f}")
    print()

    # What is gap/bw at L = 2h = 24?
    idx_24 = next(i for i, r in enumerate(results) if r['L'] == 24)
    r24 = results[idx_24]
    print(f"  At L = 24 = 2h = |2T|:")
    print(f"    Laplacian gap/bw = {r24['gap_over_bw']:.6f}")
    print(f"    Normalized adj gap = {r24['norm_gap']:.6f}")
    print(f"    24 * gap/bw = {24 * r24['gap_over_bw']:.4f}")
    print(f"    24 * norm_gap = {24 * r24['norm_gap']:.4f}")
    print()

    # Ratio between L=24 and L=12
    print(f"  Ratio gap/bw(L=12) / gap/bw(L=24) = {r12['gap_over_bw'] / r24['gap_over_bw']:.4f}")
    print(f"  Expected if gap/bw ~ 1/L^2: (24/12)^2 = 4.0")
    print()

    # ══════════════════════════════════════════════════════════════════════
    # EIGENVALUE STRUCTURE
    # ══════════════════════════════════════════════════════════════════════
    print("=" * 90)
    print("  EIGENVALUE STRUCTURE AT KEY SIZES")
    print("=" * 90)
    print()

    for L_show in [12, 24]:
        idx = next(i for i, r in enumerate(results) if r['L'] == L_show)
        r = results[idx]
        eigs = r['first_eigs']
        print(f"  L={L_show} (n_T75={r['n_t75']}): first 8 Laplacian eigenvalues:")
        print(f"    {', '.join(f'{e:.6f}' for e in eigs)}")

        # Degeneracy of gap eigenvalue
        gap_val = 0
        for e in eigs:
            if e > 1e-10:
                gap_val = e
                break
        degen = sum(1 for e in eigs if abs(e - gap_val) < 1e-6)
        print(f"    Gap eigenvalue {gap_val:.6f} has degeneracy {degen}")

        # Ratio of first two nonzero eigenvalues
        nonzero = [e for e in eigs if e > 1e-10]
        if len(nonzero) >= 2:
            unique = []
            for e in nonzero:
                if not unique or abs(e - unique[-1]) > 1e-6:
                    unique.append(e)
            if len(unique) >= 2:
                print(f"    Ratio lambda_2/lambda_1 = {unique[1]/unique[0]:.6f}")
        print()

    # ══════════════════════════════════════════════════════════════════════
    # VERDICT
    # ══════════════════════════════════════════════════════════════════════
    print("=" * 90)
    print("  VERDICT")
    print("=" * 90)
    print()

    # Is the Laplacian gap/bw crossing at L=12 real?
    if any(abs(r['gap_over_bw'] - TARGET_GAP) < 0.005 for r in results):
        crossing_L = min((r for r in results if abs(r['gap_over_bw'] - TARGET_GAP) < 0.005),
                         key=lambda r: abs(r['gap_over_bw'] - TARGET_GAP))
        print(f"  RESULT 1: Laplacian gap/bw crosses 1/24 near L={crossing_L['L']}")
        print(f"    gap/bw = {crossing_L['gap_over_bw']:.6f}, deviation = {abs(crossing_L['gap_over_bw'] - TARGET_GAP):.6f}")
        print(f"    L = {crossing_L['L']} = h(E6) is the architecturally resonant lattice size")
    else:
        print("  RESULT 1: No crossing of 1/24 within measured range")

    print()

    # Does normalized adjacency converge to 1/24?
    if abs(asym_ng - TARGET_GAP) < 0.005:
        print(f"  RESULT 2: Normalized adjacency gap CONVERGES to 1/24")
        print(f"    Extrapolated asymptote = {asym_ng:.6f}")
        print(f"    24 * asymptote = {24*asym_ng:.4f}")
        print(f"    Deviation = {abs(asym_ng - TARGET_GAP):.6f}")
        print()
        print("  TWO INDEPENDENT RESULTS POINT AT 1/24:")
        print("    - Resonance: gap/bw = 1/24 at L = h(E6) = 12")
        print("    - Convergence: norm_adj_gap -> 1/24 as L -> infinity")
    elif abs(asym_L2 - TARGET_GAP) < 0.005:
        print(f"  RESULT 2: Normalized adjacency gap CONVERGES to 1/24 (1/L^2 model)")
        print(f"    Extrapolated asymptote = {asym_L2:.6f}")
        print(f"    24 * asymptote = {24*asym_L2:.4f}")
    else:
        print(f"  RESULT 2: Normalized adjacency gap does NOT converge to 1/24")
        print(f"    1/n asymptote = {asym_ng:.6f} (24x = {24*asym_ng:.4f})")
        print(f"    1/L^2 asymptote = {asym_L2:.6f} (24x = {24*asym_L2:.4f})")
        print(f"    The L=12 crossing is the sole result")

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
