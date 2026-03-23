#!/usr/bin/env python3
"""
ANALYTICAL SPECTRAL GAP — CORRECTED
=====================================

Bug fix: the annihilator of the chirality-0 sublattice on the L-torus
is {(jL/3, jL/3) : j=0,1,2}. These modes all give lambda'=6, sigma=3,
Laplacian eigenvalue 0. They must ALL be excluded when computing the gap.

The T75 subgraph has 2L^2/3 nodes but only L^2/3 distinct sigma values
(one per annihilator coset). The gap comes from the largest sigma
in a NON-annihilator coset.
"""

import numpy as np
import sys
import os

TARGET = 1.0/24.0

def compute_lambda_prime(k1, k2, L):
    theta1 = 2*np.pi*(k1-k2)/L
    theta2 = 2*np.pi*(2*k1+k2)/L
    theta3 = 2*np.pi*(k1+2*k2)/L
    return 2*np.cos(theta1) + 2*np.cos(theta2) + 2*np.cos(theta3)

def annihilator_set(L):
    """The annihilator of Lambda_0 in (Z/LZ)^2.
    Lambda_0 = {(a,b) : a+b = 0 mod 3}.
    Annihilator = {(k1,k2) : k1*v1+k2*v2 = 0 mod L for all (v1,v2) in Lambda_0}
    For Lambda_0 with generators (1,-1) and (0,3):
      k1-k2 = 0 mod L  and  3*k2 = 0 mod L
    Since L=3m: k2 = 0 mod m, k1 = k2 mod L.
    """
    assert L % 3 == 0
    m = L // 3
    ann = set()
    for j in range(3):
        k2 = (j * m) % L
        k1 = k2  # k1 = k2 mod L
        ann.add((k1, k2))
    return ann

def analytical_gap(L):
    """Exact spectral gap excluding annihilator modes."""
    ann = annihilator_set(L)

    max_lp = -np.inf
    best_k = None

    for k1 in range(L):
        for k2 in range(L):
            if (k1, k2) in ann:
                continue
            lp = compute_lambda_prime(k1, k2, L)
            if lp > max_lp:
                max_lp = lp
                best_k = (k1, k2)

    sigma_max = np.sqrt(max(0, 3 + max_lp))
    gap = 3 - sigma_max
    return gap, best_k, max_lp

def main():
    output_path = os.path.join(os.path.dirname(os.path.abspath(__file__)),
                               'yang_mills_analytical_v2_output.txt')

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
    print("  ANALYTICAL SPECTRAL GAP — CORRECTED")
    print(f"  Target: 1/24 = {TARGET:.8f}")
    print("=" * 90)
    print()

    # ── Verify against numerical eigenvalues first ──
    print("  VERIFICATION: analytical vs numerical eigenvalues")
    print("  " + "-" * 60)

    from collections import defaultdict
    UVEC = [(1,0),(-1,0),(0,1),(0,-1),(-1,-1),(1,1)]

    for L in [3, 6, 9, 12, 15]:
        # Numerical
        nodes = [(a,b) for a in range(L) for b in range(L)]
        chirality = {(a,b): (a+b)%3 for a,b in nodes}
        t75 = [(a,b) for a,b in nodes if chirality[(a,b)] != 0]
        t75_idx = {n: i for i, n in enumerate(t75)}
        n_t75 = len(t75)

        A = np.zeros((n_t75, n_t75))
        for a,b in t75:
            i = t75_idx[(a,b)]
            for da,db in UVEC:
                nb = ((a+da)%L, (b+db)%L)
                if nb in t75_idx:
                    A[i, t75_idx[nb]] = 1.0

        Lap = np.diag(A.sum(axis=1)) - A
        eigvals = np.sort(np.linalg.eigvalsh(Lap))

        gap_num = 0
        for e in eigvals:
            if e > 1e-10:
                gap_num = e
                break
        bw_num = eigvals[-1]

        # Analytical
        gap_ana, best_k, max_lp = analytical_gap(L)

        match = abs(gap_ana - gap_num) < 1e-6
        print(f"  L={L:>2}: numerical gap={gap_num:.8f}, analytical gap={gap_ana:.8f}, "
              f"match={'YES' if match else 'NO'}, best_k={best_k}")

    print()

    # ══════════════════════════════════════════════════════════════════════
    # FULL TABLE
    # ══════════════════════════════════════════════════════════════════════
    print("=" * 90)
    print("  EXACT GAP TABLE (bandwidth = 6 always)")
    print("=" * 90)
    print()

    Ls = [3, 6, 9, 12, 15, 18, 21, 24, 30, 36, 48, 60, 120, 240]
    print(f"  {'L':>4} {'gap':>14} {'gap/bw':>14} {'gap*L^2':>14} "
          f"{'gap/bw*L^2':>14} {'|g/b-1/24|':>14}")
    print("  " + "-" * 80)

    results = []
    for L in Ls:
        gap, best_k, max_lp = analytical_gap(L)
        gb = gap / 6.0
        gL2 = gap * L**2
        gbL2 = gb * L**2
        dev = abs(gb - TARGET)
        results.append({'L': L, 'gap': gap, 'gb': gb, 'gL2': gL2, 'gbL2': gbL2, 'k': best_k})
        marker = " <-- CLOSEST" if dev < 0.004 else ""
        print(f"  {L:>4} {gap:>14.10f} {gb:>14.10f} {gL2:>14.8f} "
              f"{gbL2:>14.8f} {dev:>14.10f}{marker}")

    print()

    # ══════════════════════════════════════════════════════════════════════
    # EXACT ALGEBRAIC EXPRESSIONS
    # ══════════════════════════════════════════════════════════════════════
    print("=" * 90)
    print("  EXACT ALGEBRAIC EXPRESSIONS AT KEY L VALUES")
    print("=" * 90)
    print()

    # L=12: k=(1,0)
    # lambda'(1,0) = 4cos(pi/6) + 2cos(pi/3) = 2*sqrt(3) + 1
    # sigma^2 = 4 + 2*sqrt(3) = (1+sqrt(3))^2
    # sigma = 1+sqrt(3)
    # gap = 2-sqrt(3)
    print("  L = 12 = h(E6):")
    print("    k = (1,0)")
    print("    lambda' = 4cos(pi/6) + 2cos(pi/3) = 2*sqrt(3) + 1")
    print("    sigma^2 = 4 + 2*sqrt(3) = (1+sqrt(3))^2")
    print("    sigma = 1 + sqrt(3)")
    print("    gap = 2 - sqrt(3)")
    print(f"    gap/6 = (2-sqrt(3))/6 = {(2-np.sqrt(3))/6:.10f}")
    print(f"    1/24 = {1/24:.10f}")
    print(f"    24 * gap/6 = 4(2-sqrt(3)) = 8-4*sqrt(3) = {4*(2-np.sqrt(3)):.10f}")
    print()

    # L=6: k=(1,0)
    # lambda'(1,0) = 4cos(pi/3) + 2cos(2pi/3) = 4(1/2) + 2(-1/2) = 2-1 = 1
    # sigma^2 = 4, sigma = 2
    # gap = 1
    print("  L = 6:")
    print("    lambda' = 4cos(pi/3) + 2cos(2pi/3) = 2 - 1 = 1")
    print("    sigma = 2, gap = 1")
    print(f"    gap/6 = 1/6 = {1/6:.10f}")
    print()

    # L=24: k=(1,0)
    # lambda'(1,0) = 4cos(pi/12) + 2cos(pi/6) = 4cos(pi/12) + sqrt(3)
    # cos(pi/12) = cos(15deg) = (sqrt(6)+sqrt(2))/4
    # lambda' = 4*(sqrt(6)+sqrt(2))/4 + sqrt(3) = sqrt(6)+sqrt(2)+sqrt(3)
    cos_pi_12 = np.cos(np.pi/12)
    lp_24 = 4*cos_pi_12 + 2*np.cos(np.pi/6)
    sig_24 = np.sqrt(3 + lp_24)
    gap_24 = 3 - sig_24
    print("  L = 24 = 2h = |2T|:")
    print("    cos(pi/12) = (sqrt(6)+sqrt(2))/4")
    print(f"    lambda' = sqrt(6) + sqrt(2) + sqrt(3) = {lp_24:.10f}")
    print(f"    gap = {gap_24:.10f}")
    print(f"    gap/6 = {gap_24/6:.10f}")
    print(f"    gap(L=12)/gap(L=24) = {(2-np.sqrt(3))/gap_24:.6f}")
    print(f"    Expected if gap ~ 1/L^2: (24/12)^2 = 4")
    print()

    # ══════════════════════════════════════════════════════════════════════
    # ASYMPTOTIC CONSTANT
    # ══════════════════════════════════════════════════════════════════════
    print("=" * 90)
    print("  ASYMPTOTIC CONSTANT C = gap * L^2")
    print("=" * 90)
    print()

    print("  Taylor: gap = 4*pi^2/L^2 + O(1/L^4)")
    print(f"  C_inf = 4*pi^2 = {4*np.pi**2:.10f}")
    print()

    for r in results:
        dev = abs(r['gL2'] - 4*np.pi**2)
        print(f"  L={r['L']:>4}: gap*L^2 = {r['gL2']:>14.8f}  |C - 4pi^2| = {dev:>10.6f}")

    print()

    # ══════════════════════════════════════════════════════════════════════
    # EXACT RESONANCE
    # ══════════════════════════════════════════════════════════════════════
    print("=" * 90)
    print("  EXACT RESONANCE: gap/6 = 1/24, i.e., gap = 1/4")
    print("=" * 90)
    print()

    # gap = 1/4 means sigma = 11/4, sigma^2 = 121/16
    # 3 + lambda' = 121/16
    # lambda' = 73/16
    # 4cos(x) + 2cos(2x) = 73/16 where x = 2pi/L
    # Using cos(2x) = 2cos^2(x)-1:
    # 4c^2 + 4c - 105/16 = 0
    # 64c^2 + 64c - 105 = 0
    # c = (-64 ± sqrt(4096+26880))/128 = (-64 ± sqrt(30976))/128 = (-64 ± 176)/128
    # c = 112/128 = 7/8

    print("  Solving: 4cos(2pi/L) + 2cos(4pi/L) = 73/16")
    print("  Let c = cos(2pi/L):")
    print("    64c^2 + 64c - 105 = 0")
    print("    Discriminant = 30976 = 176^2 (perfect square)")
    print("    c = (-64+176)/128 = 112/128 = 7/8")
    print()

    c_res = 7.0/8.0
    L_res = 2*np.pi / np.arccos(c_res)
    print(f"  cos(2pi/L_res) = 7/8  EXACTLY")
    print(f"  L_res = 2pi/arccos(7/8) = {L_res:.10f}")
    print()

    # Verify
    gap_at_res = 3 - np.sqrt(3 + 4*c_res + 2*(2*c_res**2-1))
    print(f"  Verification: gap at L_res = {gap_at_res:.10f}")
    print(f"  Expected: 1/4 = {0.25:.10f}")
    print(f"  Match: {abs(gap_at_res - 0.25) < 1e-12}")
    print()

    # ══════════════════════════════════════════════════════════════════════
    # THE KEY COMPARISON
    # ══════════════════════════════════════════════════════════════════════
    print("=" * 90)
    print("  THE KEY COMPARISON")
    print("=" * 90)
    print()

    print(f"  L_resonance = 2pi/arccos(7/8) = {L_res:.6f}")
    print(f"  h(E6) = 12")
    print(f"  4pi = {4*np.pi:.6f}")
    print()
    print(f"  L_res is closer to 12 than to 13:")
    print(f"    |L_res - 12| = {abs(L_res-12):.6f}")
    print(f"    |L_res - 13| = {abs(L_res-13):.6f}")
    print()

    # gap/bw at L=12 vs L=15 (next valid L divisible by 3)
    gap12, _, _ = analytical_gap(12)
    print(f"  gap/bw at L=12: (2-sqrt(3))/6 = {gap12/6:.8f}")
    print(f"  1/24 = {TARGET:.8f}")
    print(f"  |gap12/6 - 1/24| = {abs(gap12/6 - TARGET):.8f}")
    print()
    print(f"  NOTE: L must be divisible by 3 for equal chirality classes.")
    print(f"  L=12 = 4x3, L=15 = 5x3. Non-multiples of 3 break the sublattice.")
    print()
    print(f"  Among L divisible by 3:")
    print(f"    L=12: gap/bw = {gap12/6:.8f}, deviation = {abs(gap12/6-TARGET):.8f}")
    gap15, _, _ = analytical_gap(15)
    print(f"    L=15: gap/bw = {gap15/6:.8f}, deviation = {abs(gap15/6-TARGET):.8f}")
    print(f"    L=12 is the unique closest multiple of 3.")
    print()

    # ══════════════════════════════════════════════════════════════════════
    # WHAT IS arccos(7/8)?
    # ══════════════════════════════════════════════════════════════════════
    print("=" * 90)
    print("  WHAT IS arccos(7/8)?")
    print("=" * 90)
    print()

    theta = np.arccos(7/8)
    print(f"  arccos(7/8) = {theta:.10f} rad")
    print(f"  = {np.degrees(theta):.6f} degrees")
    print(f"  2pi / arccos(7/8) = {2*np.pi/theta:.10f} = L_res")
    print()
    print(f"  In terms of pi: arccos(7/8) / pi = {theta/np.pi:.10f}")
    print(f"  NOT a rational multiple of pi (7/8 is not a Chebyshev value)")
    print(f"  L_res is therefore TRANSCENDENTAL (Lindemann-Weierstrass)")
    print()

    # ══════════════════════════════════════════════════════════════════════
    # FULL PICTURE
    # ══════════════════════════════════════════════════════════════════════
    print("=" * 90)
    print("  FULL PICTURE")
    print("=" * 90)
    print()
    print("  Three exact results (no approximation, no numerics):")
    print()
    print("  1. The T75 spectral gap on the Eisenstein torus T_L is")
    print("       gap = 3 - sqrt(3 + 4cos(2pi/L) + 2cos(4pi/L))")
    print("     with bandwidth 6. This is exact for all L divisible by 3.")
    print()
    print("  2. The gap/bandwidth equals 1/24 when")
    print("       cos(2pi/L) = 7/8")
    print(f"     giving L = 2pi/arccos(7/8) = {L_res:.6f}")
    print("     This is a transcendental number.")
    print()
    print("  3. At L = 12 = h(E6), the gap is")
    print("       gap = 2 - sqrt(3)")
    print(f"       gap/6 = (2-sqrt(3))/6 = {(2-np.sqrt(3))/6:.8f}")
    print("     This overshoots 1/24 by 7.18%.")
    print()
    print("  The 7.18% is the exact quantity:")
    print(f"    (2-sqrt(3))/6 - 1/24 = (4(2-sqrt(3)) - 1)/24")
    print(f"                         = (8-4sqrt(3)-1)/24")
    print(f"                         = (7-4sqrt(3))/24")
    print(f"                         = {(7-4*np.sqrt(3))/24:.10f}")
    print()
    print(f"  Ratio: 24(2-sqrt(3))/6 = 4(2-sqrt(3)) = 8-4sqrt(3) = {8-4*np.sqrt(3):.10f}")
    print(f"  This is >1 because L_res = {L_res:.4f} > 12 = h.")
    print(f"  The Coxeter number is too small by {L_res-12:.4f} lattice units")
    print(f"  to hit the resonance exactly.")
    print()

    print("=" * 90)

    sys.stdout = tee.terminal
    tee.file.close()
    print(f"\n  Output saved to: {output_path}")

if __name__ == '__main__':
    main()
