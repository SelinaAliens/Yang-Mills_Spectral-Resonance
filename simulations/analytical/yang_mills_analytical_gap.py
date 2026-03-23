#!/usr/bin/env python3
"""
ANALYTICAL SPECTRAL GAP OF THE T₇₅ SUBGRAPH ON THE EISENSTEIN TORUS
=====================================================================

The T₇₅ subgraph: chirality ±1 nodes on the Eisenstein torus T_L.
Each +1 node connects to 3 adjacent -1 nodes via displacements
(1,0), (0,1), (-1,-1). This is a 3-regular bipartite graph.

The T₇₅ adjacency has eigenvalues ±σ_k where σ_k² = 3 + λ'(k).

The Laplacian L = 3I - A has eigenvalues 3 ∓ σ_k.
Gap = 3 - σ_max(k≠0) = 3 - √(3 + λ'_max(k≠0)).
Bandwidth = 3 + σ_max = 6.

Step 1: Derive λ'(k) from the second-neighbour structure on the +1 coset.
Step 2: Compute the exact gap at each L.
Step 3: Identify the analytical constant C = gap × L² → ? as L → ∞.
Step 4: Solve gap/bw = 1/24 for L exactly.
"""

import numpy as np
import sys
import os

TARGET = 1.0/24.0

def compute_lambda_prime(k1, k2, L):
    """λ'(k₁,k₂) = 2cos(2π(k₁-k₂)/L) + 2cos(2π(2k₁+k₂)/L) + 2cos(2π(k₁+2k₂)/L)

    These are the eigenvalues of B^T B - 3I, where B is the bipartite
    adjacency from +1 to -1 nodes on the Eisenstein torus.
    """
    theta1 = 2*np.pi*(k1-k2)/L
    theta2 = 2*np.pi*(2*k1+k2)/L
    theta3 = 2*np.pi*(k1+2*k2)/L
    return 2*np.cos(theta1) + 2*np.cos(theta2) + 2*np.cos(theta3)


def analytical_gap(L):
    """Compute the exact spectral gap of the T₇₅ Laplacian on T_L.

    The gap = 3 - max_{k≠(0,0)} √(3 + λ'(k))
    Bandwidth = 6 always.
    """
    max_sigma_sq = -np.inf
    best_k = None

    # Search over all k in the dual lattice
    # For the +1 coset, the allowed k values are a subset of {0,...,L-1}²
    # but the formula works over all (k1,k2) and we take the max
    for k1 in range(L):
        for k2 in range(L):
            if k1 == 0 and k2 == 0:
                continue
            lp = compute_lambda_prime(k1, k2, L)
            sigma_sq = 3 + lp
            if sigma_sq > max_sigma_sq:
                max_sigma_sq = sigma_sq
                best_k = (k1, k2)

    sigma_max = np.sqrt(max(0, max_sigma_sq))
    gap = 3 - sigma_max
    return gap, best_k, max_sigma_sq


def main():
    output_path = os.path.join(os.path.dirname(os.path.abspath(__file__)),
                               'yang_mills_analytical_output.txt')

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
    print("  ANALYTICAL SPECTRAL GAP OF THE T75 SUBGRAPH")
    print("=" * 90)
    print()

    # ══════════════════════════════════════════════════════════════════════
    # PART 1: DERIVATION
    # ══════════════════════════════════════════════════════════════════════
    print("  DERIVATION:")
    print()
    print("  The T75 subgraph on the Eisenstein torus T_L is 3-regular bipartite.")
    print("  +1 nodes connect to -1 nodes via displacements (1,0), (0,1), (-1,-1).")
    print()
    print("  Let B = bipartite adjacency (+1 -> -1).")
    print("  B^T B acts on +1 nodes as a 6-regular graph with displacements:")
    print("    (1,-1), (2,1), (-1,1), (1,2), (-2,-1), (-1,-2)")
    print()
    print("  Eigenvalues of B^T B:")
    print("    sigma^2(k) = 3 + lambda'(k)")
    print("    lambda'(k1,k2) = 2cos(2pi(k1-k2)/L)")
    print("                   + 2cos(2pi(2k1+k2)/L)")
    print("                   + 2cos(2pi(k1+2k2)/L)")
    print()
    print("  T75 Laplacian eigenvalues: 3 -/+ sigma(k)")
    print("  Gap = 3 - max_{k!=0} sigma(k)")
    print("  Bandwidth = 3 + max sigma(k) = 3 + 3 = 6 (always)")
    print()

    # ══════════════════════════════════════════════════════════════════════
    # PART 2: EXACT GAP AT EACH L
    # ══════════════════════════════════════════════════════════════════════
    print("=" * 90)
    print("  PART 2: EXACT GAP VALUES")
    print("=" * 90)
    print()

    print(f"  {'L':>3} {'gap':>12} {'gap/bw':>12} {'gap*L^2':>12} {'gap/bw*L^2':>12} "
          f"{'|g/b-1/24|':>12} {'best k':>12}")
    print("  " + "-" * 80)

    Ls = [3, 6, 9, 12, 15, 18, 21, 24, 30, 36, 42, 48, 60, 120]
    gap_L2_values = []
    gb_L2_values = []

    for L in Ls:
        gap, best_k, sigma_sq = analytical_gap(L)
        gb = gap / 6.0
        gL2 = gap * L * L
        gbL2 = gb * L * L
        dev = abs(gb - TARGET)
        gap_L2_values.append(gL2)
        gb_L2_values.append(gbL2)

        marker = " <--" if dev < 0.003 else ""
        print(f"  {L:>3} {gap:>12.8f} {gb:>12.8f} {gL2:>12.6f} {gbL2:>12.6f} "
              f"{dev:>12.8f} {str(best_k):>12}{marker}")

    print()

    # ══════════════════════════════════════════════════════════════════════
    # PART 3: EXACT GAP AT L=12 (ALGEBRAIC)
    # ══════════════════════════════════════════════════════════════════════
    print("=" * 90)
    print("  PART 3: EXACT ALGEBRAIC GAP AT L = 12 = h(E6)")
    print("=" * 90)
    print()

    # At L=12, k=(1,0):
    # lambda'(1,0) = 4cos(2pi/12) + 2cos(4pi/12)
    #              = 4cos(pi/6) + 2cos(pi/3)
    #              = 4(sqrt(3)/2) + 2(1/2)
    #              = 2*sqrt(3) + 1

    lp_exact = 2*np.sqrt(3) + 1
    sigma_sq_exact = 3 + lp_exact  # = 4 + 2*sqrt(3) = (sqrt(3) + 1)^2
    sigma_exact = np.sqrt(3) + 1
    gap_exact = 3 - sigma_exact  # = 2 - sqrt(3)

    print(f"  At L = 12, the gap eigenmode is k = (1,0).")
    print()
    print(f"  lambda'(1,0) = 4cos(pi/6) + 2cos(pi/3)")
    print(f"              = 4 * sqrt(3)/2 + 2 * 1/2")
    print(f"              = 2*sqrt(3) + 1")
    print(f"              = {lp_exact:.10f}")
    print()
    print(f"  sigma^2 = 3 + 2*sqrt(3) + 1 = 4 + 2*sqrt(3) = (sqrt(3) + 1)^2")
    print(f"  sigma   = sqrt(3) + 1 = {sigma_exact:.10f}")
    print()
    print(f"  gap = 3 - (sqrt(3) + 1) = 2 - sqrt(3)")
    print(f"      = {gap_exact:.10f}")
    print()
    print(f"  gap / bw = (2 - sqrt(3)) / 6 = {gap_exact/6:.10f}")
    print(f"  1/24                          = {1/24:.10f}")
    print(f"  Ratio: 24 * gap/bw = 4(2 - sqrt(3)) = 8 - 4*sqrt(3) = {4*(2-np.sqrt(3)):.10f}")
    print()

    # Verify (sqrt(3)+1)^2 = 4 + 2*sqrt(3)
    print(f"  Verification: (sqrt(3)+1)^2 = {(np.sqrt(3)+1)**2:.10f}")
    print(f"                4 + 2*sqrt(3) = {4+2*np.sqrt(3):.10f}")
    print(f"                Match: {abs((np.sqrt(3)+1)**2 - (4+2*np.sqrt(3))) < 1e-14}")
    print()

    # ══════════════════════════════════════════════════════════════════════
    # PART 4: ASYMPTOTIC CONSTANT C
    # ══════════════════════════════════════════════════════════════════════
    print("=" * 90)
    print("  PART 4: ASYMPTOTIC CONSTANT C = gap * L^2 as L -> infinity")
    print("=" * 90)
    print()

    # Taylor expansion: cos(x) = 1 - x^2/2 + x^4/24 - ...
    # lambda'(1,0) = 4cos(2pi/L) + 2cos(4pi/L)
    # = 4(1 - 2pi^2/L^2 + ...) + 2(1 - 8pi^2/L^2 + ...)
    # = 6 - (8pi^2 + 16pi^2)/L^2 + O(1/L^4)
    # = 6 - 24pi^2/L^2 + O(1/L^4)
    #
    # sigma^2 = 9 - 24pi^2/L^2 + O(1/L^4)
    # sigma = 3*sqrt(1 - 24pi^2/(9L^2))
    #       = 3(1 - 12pi^2/(9L^2) + O(1/L^4))
    #       = 3 - 4pi^2/L^2 + O(1/L^4)
    #
    # gap = 3 - sigma = 4*pi^2/L^2 + O(1/L^4)
    #
    # C = gap * L^2 -> 4*pi^2

    C_exact = 4 * np.pi**2
    print(f"  Taylor expansion of gap for large L:")
    print(f"    lambda'(1,0) = 6 - 24*pi^2/L^2 + O(1/L^4)")
    print(f"    sigma^2      = 9 - 24*pi^2/L^2 + O(1/L^4)")
    print(f"    sigma        = 3 - 4*pi^2/L^2 + O(1/L^4)")
    print(f"    gap          = 4*pi^2 / L^2 + O(1/L^4)")
    print()
    print(f"  C = gap * L^2 -> 4*pi^2 = {C_exact:.10f}")
    print(f"  C / 6 = gap/bw * L^2 -> 2*pi^2/3 = {2*np.pi**2/3:.10f}")
    print()
    print(f"  Numerical verification:")
    for i, L in enumerate(Ls):
        print(f"    L={L:>3}: gap*L^2 = {gap_L2_values[i]:>12.6f}  "
              f"(deviation from 4pi^2: {abs(gap_L2_values[i] - C_exact):>10.6f})")
    print()

    # ══════════════════════════════════════════════════════════════════════
    # PART 5: EXACT RESONANCE CONDITION
    # ══════════════════════════════════════════════════════════════════════
    print("=" * 90)
    print("  PART 5: EXACT RESONANCE — WHERE gap/bw = 1/24")
    print("=" * 90)
    print()

    # gap/bw = 1/24
    # gap = 6/24 = 1/4
    # 3 - sigma = 1/4
    # sigma = 11/4
    # sigma^2 = 121/16
    # 3 + lambda'(1,0) = 121/16
    # lambda'(1,0) = 121/16 - 3 = 73/16

    print(f"  Setting gap/bw = 1/24:")
    print(f"    gap = 1/4")
    print(f"    sigma = 11/4")
    print(f"    sigma^2 = 121/16 = {121/16}")
    print(f"    lambda'(1,0) = 73/16 = {73/16}")
    print()

    # 4cos(2pi/L) + 2cos(4pi/L) = 73/16
    # Let x = 2pi/L. Then: 4cos(x) + 2cos(2x) = 73/16
    # Using cos(2x) = 2cos^2(x) - 1:
    # 4cos(x) + 4cos^2(x) - 2 = 73/16
    # 4cos^2(x) + 4cos(x) - 2 - 73/16 = 0
    # 4cos^2(x) + 4cos(x) - 105/16 = 0
    # 64cos^2(x) + 64cos(x) - 105 = 0

    print(f"  Substituting x = 2pi/L, c = cos(x):")
    print(f"    4c + 2(2c^2-1) = 73/16")
    print(f"    4c^2 + 4c - 2 = 73/16")
    print(f"    4c^2 + 4c = 73/16 + 2 = 105/16")
    print(f"    64c^2 + 64c - 105 = 0")
    print()

    # Quadratic: c = (-64 ± sqrt(64^2 + 4*64*105)) / (2*64)
    #            = (-64 ± sqrt(4096 + 26880)) / 128
    #            = (-64 ± sqrt(30976)) / 128
    #            = (-64 ± 176) / 128

    discriminant = 64**2 + 4*64*105
    print(f"  Discriminant = 64^2 + 4*64*105 = {discriminant}")
    print(f"  sqrt(discriminant) = sqrt({discriminant}) = {np.sqrt(discriminant):.6f}")
    print(f"  = {int(np.sqrt(discriminant)+0.5)}  (integer? {abs(np.sqrt(discriminant) - round(np.sqrt(discriminant))) < 1e-10})")

    sqrt_disc = np.sqrt(discriminant)
    c_plus = (-64 + sqrt_disc) / 128
    c_minus = (-64 - sqrt_disc) / 128

    print()
    print(f"  c = (-64 + {sqrt_disc:.0f}) / 128 = {c_plus:.10f}")
    print(f"  c = (-64 - {sqrt_disc:.0f}) / 128 = {c_minus:.10f}")
    print()

    # Physical solution: c = cos(2pi/L) must be in [-1,1] and close to 1 (large L)
    c = c_plus  # the positive root
    print(f"  Physical root: cos(2pi/L) = {c:.10f}")
    print(f"  2pi/L = arccos({c:.10f}) = {np.arccos(c):.10f}")

    L_resonance = 2*np.pi / np.arccos(c)
    print(f"  L_resonance = 2pi / arccos(c) = {L_resonance:.10f}")
    print()

    # Asymptotic approximation
    L_approx = 4*np.pi  # from gap ≈ 4pi^2/L^2 and gap = 1/4
    print(f"  Asymptotic approximation: L_res ≈ sqrt(24 * 2pi^2/3) = sqrt(16pi^2) = 4pi")
    print(f"  4pi = {L_approx:.10f}")
    print(f"  Exact L_resonance = {L_resonance:.10f}")
    print(f"  Ratio exact/4pi = {L_resonance / L_approx:.10f}")
    print()
    print(f"  h(E6) = 12")
    print(f"  L_resonance = {L_resonance:.6f}")
    print(f"  4pi = {4*np.pi:.6f}")
    print(f"  Deviation: L_res - 12 = {L_resonance - 12:.6f}")
    print(f"  Deviation: 4pi - 12 = {4*np.pi - 12:.6f}")
    print(f"  Relative: (L_res - 12)/12 = {(L_resonance - 12)/12:.6f} = {(L_resonance - 12)/12*100:.2f}%")
    print()

    # ══════════════════════════════════════════════════════════════════════
    # PART 6: IS 30976 A PERFECT SQUARE?
    # ══════════════════════════════════════════════════════════════════════
    print("=" * 90)
    print("  PART 6: ALGEBRAIC STRUCTURE OF THE RESONANCE")
    print("=" * 90)
    print()

    # 30976 = ?
    n = 30976
    sqrt_n = int(np.sqrt(n) + 0.5)
    print(f"  Discriminant = {n}")
    print(f"  sqrt({n}) = {sqrt_n}")
    print(f"  {sqrt_n}^2 = {sqrt_n**2}")
    print(f"  Perfect square: {sqrt_n**2 == n}")
    print()

    if sqrt_n**2 == n:
        c_exact_num = -64 + sqrt_n
        c_exact_den = 128
        from math import gcd
        g = gcd(abs(c_exact_num), c_exact_den)
        print(f"  cos(2pi/L_res) = ({c_exact_num}/{c_exact_den}) = ({c_exact_num//g}/{c_exact_den//g})")
        print(f"                 = {c_exact_num/c_exact_den}")
        print()

        # Factor
        print(f"  {sqrt_n} = ", end="")
        temp = sqrt_n
        factors = []
        for p in [2,3,5,7,11,13]:
            while temp % p == 0:
                factors.append(p)
                temp //= p
        if temp > 1:
            factors.append(temp)
        print(" x ".join(str(f) for f in factors))

        print(f"  {n} = {sqrt_n}^2 = ", end="")
        temp = n
        factors2 = []
        for p in [2,3,5,7,11,13]:
            e = 0
            while temp % p == 0:
                e += 1
                temp //= p
            if e > 0:
                factors2.append(f"{p}^{e}" if e > 1 else str(p))
        if temp > 1:
            factors2.append(str(temp))
        print(" x ".join(factors2))

    print()

    # ══════════════════════════════════════════════════════════════════════
    # PART 7: THE TWO CLEAN ALGEBRAIC NUMBERS
    # ══════════════════════════════════════════════════════════════════════
    print("=" * 90)
    print("  PART 7: THE TWO CLEAN RESULTS")
    print("=" * 90)
    print()

    print("  RESULT A (exact, algebraic):")
    print(f"    At L = 12 = h(E6), the T75 spectral gap is:")
    print(f"      gap = 2 - sqrt(3)")
    print(f"      gap/bw = (2 - sqrt(3))/6")
    print(f"      = {(2-np.sqrt(3))/6:.10f}")
    print(f"    This is an algebraic number, derived exactly.")
    print()

    print("  RESULT B (exact, transcendental):")
    print(f"    The gap/bw = 1/24 resonance occurs at:")
    print(f"      L_res = 2pi / arccos(7/8)")
    print(f"      = {L_resonance:.10f}")
    print(f"    This is a transcendental number.")
    print()

    # Verify cos(2pi/L_res) = 7/8
    print(f"    Verification: cos(2pi/{L_resonance:.6f}) = {np.cos(2*np.pi/L_resonance):.10f}")
    print(f"    Expected: 7/8 = {7/8:.10f}")
    print(f"    Match: {abs(np.cos(2*np.pi/L_resonance) - 7/8) < 1e-10}")
    print()

    print("  THE CONNECTION:")
    print(f"    L_res = 2pi/arccos(7/8) = {L_resonance:.6f}")
    print(f"    h(E6) = 12")
    print(f"    |L_res - h| = {abs(L_resonance - 12):.6f}")
    print(f"    L_res / h = {L_resonance / 12:.6f}")
    print()

    # What is 2pi/arccos(7/8) in terms of known constants?
    theta = np.arccos(7/8)
    print(f"    arccos(7/8) = {theta:.10f}")
    print(f"    pi / arccos(7/8) = {np.pi/theta:.10f}")
    print(f"    12 * arccos(7/8) / (2pi) = {12*theta/(2*np.pi):.10f}")
    print(f"    Interpretation: 12 ouroboros steps × arccos(7/8) = {12*theta:.10f} radians")
    print(f"                   = {12*theta/np.pi:.10f} × pi")
    print()

    # ══════════════════════════════════════════════════════════════════════
    # PART 8: IS h=12 SPECIAL AMONG ALL INTEGERS?
    # ══════════════════════════════════════════════════════════════════════
    print("=" * 90)
    print("  PART 8: IS L=12 THE CLOSEST INTEGER TO L_res?")
    print("=" * 90)
    print()

    L_int = round(L_resonance)
    print(f"  L_resonance = {L_resonance:.6f}")
    print(f"  Nearest integer: {L_int}")
    print(f"  floor(L_res) = {int(np.floor(L_resonance))}")
    print(f"  ceil(L_res) = {int(np.ceil(L_resonance))}")
    print()

    # Check gap/bw at L=12 and L=13
    for L_check in [12, 13]:
        g, _, _ = analytical_gap(L_check)
        gb = g / 6.0
        dev = abs(gb - TARGET)
        print(f"  L={L_check}: gap/bw = {gb:.8f}, |gap/bw - 1/24| = {dev:.8f}")

    print()
    print(f"  L=12 is closer to 1/24 than L=13: {abs(analytical_gap(12)[0]/6 - TARGET) < abs(analytical_gap(13)[0]/6 - TARGET)}")
    print()

    # ══════════════════════════════════════════════════════════════════════
    # PART 9: EXACT TABLE WITH FORMULA VERIFICATION
    # ══════════════════════════════════════════════════════════════════════
    print("=" * 90)
    print("  PART 9: NUMERICAL vs ANALYTICAL VERIFICATION")
    print("=" * 90)
    print()

    # Compare analytical formula with direct eigenvalue computation
    # for small L values

    for L in [3, 6, 9, 12]:
        # Analytical
        gap_a, best_k, _ = analytical_gap(L)

        # Direct: build T75 subgraph and compute Laplacian
        from collections import defaultdict
        nodes = [(a,b) for a in range(L) for b in range(L)]
        chirality = {(a,b): 0 if (a+b)%3==0 else (+1 if (a+b)%3==1 else -1) for a,b in nodes}
        t75 = [(a,b) for a,b in nodes if chirality[(a,b)] != 0]
        t75_idx = {n: i for i, n in enumerate(t75)}
        n_t75 = len(t75)

        UVEC = [(1,0),(-1,0),(0,1),(0,-1),(-1,-1),(1,1)]
        A = np.zeros((n_t75, n_t75))
        for a,b in t75:
            i = t75_idx[(a,b)]
            for da,db in UVEC:
                nb = ((a+da)%L, (b+db)%L)
                if nb in t75_idx:
                    j = t75_idx[nb]
                    A[i,j] = 1.0

        D = np.diag(A.sum(axis=1))
        Lap = D - A
        eigvals = np.sort(np.linalg.eigvalsh(Lap))

        gap_d = 0
        for e in eigvals:
            if e > 1e-10:
                gap_d = e
                break
        bw_d = eigvals[-1]

        print(f"  L={L:>2}: analytical gap = {gap_a:.10f}, "
              f"numerical gap = {gap_d:.10f}, "
              f"match = {abs(gap_a - gap_d) < 1e-8}, "
              f"bw = {bw_d:.4f}")

    print()

    # ══════════════════════════════════════════════════════════════════════
    # VERDICT
    # ══════════════════════════════════════════════════════════════════════
    print("=" * 90)
    print("  VERDICT")
    print("=" * 90)
    print()

    print("  The spectral gap of the T75 confined sector on the Eisenstein torus")
    print("  is determined exactly by the hexagonal lattice geometry:")
    print()
    print(f"    gap = 3 - sqrt(3 + 4cos(2pi/L) + 2cos(4pi/L))")
    print(f"    gap ~ 4*pi^2 / L^2  as L -> infinity")
    print(f"    C = gap * L^2 -> 4*pi^2 = {4*np.pi**2:.6f}  (EXACT)")
    print()
    print(f"  The gap/bandwidth = 1/24 resonance occurs at:")
    print(f"    L_res = 2*pi / arccos(7/8) = {L_resonance:.6f}")
    print(f"    cos(2*pi/L_res) = 7/8 exactly")
    print()
    print(f"  At L = 12 = h(E6):")
    print(f"    gap = 2 - sqrt(3)  (exact algebraic)")
    print(f"    gap/bw = (2 - sqrt(3))/6 = {(2-np.sqrt(3))/6:.8f}")
    print(f"    1/24 = {1/24:.8f}")
    print(f"    Deviation: {abs((2-np.sqrt(3))/6 - 1/24):.8f} = {abs((2-np.sqrt(3))/6 - 1/24)/(1/24)*100:.2f}%")
    print()
    print(f"  The 7.2% deviation is EXPLAINED:")
    print(f"    L_res = {L_resonance:.4f} != 12 = h(E6)")
    print(f"    The resonance is at a transcendental lattice size,")
    print(f"    not at the Coxeter number. h(E6) is the nearest")
    print(f"    integer and gives the closest approximation on any")
    print(f"    physical (integer-sized) lattice.")
    print()
    print(f"  The analytical constant C = 4*pi^2 is NOT 'suspiciously close'")
    print(f"  to 2*pi. It IS 2*pi times 2*pi. The hexagonal geometry gives")
    print(f"  the standard 2D torus gap with a factor encoding the sublattice")
    print(f"  structure. There is no free parameter.")
    print()

    print("=" * 90)

    sys.stdout = tee.terminal
    tee.file.close()
    print(f"\n  Output saved to: {output_path}")


if __name__ == '__main__':
    main()
