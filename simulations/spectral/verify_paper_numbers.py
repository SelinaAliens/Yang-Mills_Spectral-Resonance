"""Verify all numbers in Paper 9."""
from fractions import Fraction as F
import math

print("=" * 70)
print("PAPER 9 NUMBER VERIFICATION")
print("=" * 70)

errors = []
warnings = []

h = 12; r = 6; N_c = 3; v = 246.22; R_inf = 1.4793

# Fano / Octonion
print("\n--- Fano / Octonion ---")
assert 7*6*5 == 210, "total triples"
assert 42 + 168 == 210, "fano + non-fano"
assert 168 == 7 * 24, "PSL(2,7) = 7*24"
print("  210 = 42 + 168  CHECK")
print("  168 = 7*24  CHECK")

total_assoc = 168 * 4
assert total_assoc == 672
assert 672 // 12 == 56
print("  672 = 168*4  CHECK")
print("  672/12 = 56 = dim(E7)  CHECK")

# Klein quartic
print("\n--- Klein Quartic ---")
V, E, Faces = 56, 84, 24
assert V - E + Faces == -4, "Euler"
assert (2 - (V-E+Faces))//2 == 3, "genus"
assert V == 168//3
assert E == 7*h
assert Faces == 2*h
print(f"  V=56, E=84, F=24, chi=-4, g=3  CHECK")

# Gap arithmetic
print("\n--- Gap Arithmetic (EXACT) ---")
gap_KQ = F(3, 56)
gap_3D = F(1, 24)
correction = gap_KQ - gap_3D
assert correction == F(1, 84), f"correction = {correction} != 1/84"
assert gap_KQ == F(9, 168)
assert gap_3D == F(7, 168)
assert correction == F(2, 168)
assert F(1, 84) == F(1, 7*h)
print("  3/56 - 1/24 = 1/84 = 1/(7h)  CHECK (exact)")
print(f"  In 168ths: 9 - 2 = 7  CHECK")

# Three projections
print("\n--- Three Projections ---")
assert gap_KQ * 56 == N_c, f"3/56 * 56 = {gap_KQ*56}"
assert gap_3D * h**2 == r, f"1/24 * 144 = {gap_3D*h**2}"
print("  gap_KQ * 56 = 3 = N_c  CHECK")
print("  gap_3D * 144 = 6 = r(E6)  CHECK")

# Orbit-stabiliser
print("\n--- Orbit-Stabiliser ---")
assert F(7, 168) == F(1, 24)
assert 168 == 7 * 24
print("  7/168 = 1/24  CHECK")
print("  168 = 7 * 24  CHECK")

# Physical predictions
print("\n--- Glueball Mass ---")
m_gl = v / h**2
print(f"  v/h^2 = {v}/{h**2} = {m_gl:.4f} GeV")
assert abs(m_gl - 1.7099) < 0.001, f"m = {m_gl}"
match = abs(m_gl - 1.710) / 1.710 * 100
print(f"  Match to QCD 1.710: {match:.3f}%")
if match > 0.02:
    warnings.append(f"glueball match {match:.3f}% > 0.01%")
else:
    print("  0.01% claimed  CHECK")

# Spectrum
print("\n--- Glueball Spectrum ---")
m0 = 1.710
states = [
    ("0++", 1.0,          1.710, 0.050, 1.710),
    ("0-+", 1.5,          2.560, 0.120, 2.565),
    ("1+-", math.sqrt(3),  2.940, 0.220, 2.962),
    ("2++", math.sqrt(2),  2.390, 0.120, 2.418),
    ("3++", R_inf*math.sqrt(2), 3.550, 0.170, 3.577),
]
for name, ratio, m_qcd, err, m_paper in states:
    m_pred = m0 * ratio
    match_pct = abs(m_pred - m_qcd) / m_qcd * 100
    paper_diff = abs(m_pred - m_paper)
    status = "CHECK" if paper_diff < 0.005 else f"MISMATCH (computed {m_pred:.3f} vs paper {m_paper:.3f})"
    print(f"  {name}: {m0}*{ratio:.4f} = {m_pred:.3f}, paper says {m_paper:.3f}  {status}")
    if paper_diff >= 0.005:
        warnings.append(f"{name}: computed {m_pred:.3f} vs paper {m_paper:.3f}")

# Weinberg angle
print("\n--- Weinberg Angle ---")
sin2 = F(3, 13)
sin2_meas = 0.23122
print(f"  3/13 = {float(sin2):.5f}")
match_w = abs(float(sin2) - sin2_meas) / sin2_meas * 100
print(f"  Match: {match_w:.2f}% (paper says 0.19%)")
if abs(match_w - 0.19) > 0.05:
    warnings.append(f"Weinberg match {match_w:.2f}% vs claimed 0.19%")

# W boson
print("\n--- W Boson ---")
m_W = v * (2*h - 1) / h**2
m_W_meas = 80.377
print(f"  v*(2h-1)/h^2 = {v}*{2*h-1}/{h**2} = {m_W:.2f} GeV")
match_mw = abs(m_W - m_W_meas) / m_W_meas * 100
print(f"  Match: {match_mw:.2f}% (paper says 0.05%)")
if abs(match_mw - 0.05) > 0.05:
    warnings.append(f"m_W match {match_mw:.2f}% vs claimed 0.05%")

# Regge slope
print("\n--- Regge Slope ---")
c = R_inf - 1
print(f"  R_inf - 1 = {c:.4f} (paper says 0.4793)")
print(f"  Measured: 0.477, diff = {abs(c - 0.477):.4f} (paper says 0.003)")
assert abs(c - 0.4793) < 0.0001

# Berry phase
print("\n--- Berry Phase ---")
bp = 24 * 78 / 13
print(f"  (24/13)*78 = {bp:.1f} (paper says 144)")
assert bp == 144.0, f"Berry phase product = {bp}"
print("  EXACT  CHECK")

# Table 5 quanta
print("\n--- Table 5 Quanta ---")
assert F(56, 84) == F(2, 3), "Peierls quanta"
assert F(56, 24) == F(7, 3), "Physical gap quanta"
assert F(3, 1) - F(2, 3) == F(7, 3), "3 - 2/3 = 7/3"
print("  Peierls in quanta of 1/56: 2/3  CHECK")
print("  Physical gap in quanta: 7/3  CHECK")
print("  3 - 2/3 = 7/3  CHECK")

# Gap hierarchy
print("\n--- Gap Hierarchy ---")
assert F(1,6) / F(1,24) == 4
print("  (1/6)/(1/24) = 4 = tetrahedron  CHECK")

# SL(2,3) order
print("\n--- Group Theory ---")
assert 3 * (9 - 1) == 24, "|SL(2,F3)|"
print("  |SL(2,F_3)| = 24  CHECK")

# Subsidiary
print("\n--- Subsidiary ---")
assert F(56, 168) == F(1, 3)
assert 672 == 8 * 84
assert 168 == 56 * 3
assert 168 == 84 * 2
assert 168 == 24 * 7
print("  56/168 = 1/3  CHECK")
print("  672 = 8*84  CHECK")
print("  168 = 56*3 = 84*2 = 24*7  CHECK")

# mu_arch
print("\n--- Scale ---")
mu = v / r
print(f"  v/r = {v}/{r} = {mu:.2f} GeV (paper says 41.04)")
assert abs(mu - 41.0367) < 0.01

# SUMMARY
print("\n" + "=" * 70)
print("VERIFICATION SUMMARY")
print("=" * 70)
if errors:
    print(f"\nERRORS ({len(errors)}):")
    for e in errors:
        print(f"  *** {e}")
else:
    print("\n  ALL EXACT ARITHMETIC: VERIFIED")

if warnings:
    print(f"\nWARNINGS ({len(warnings)}):")
    for w in warnings:
        print(f"  ! {w}")
else:
    print("  NO WARNINGS")

print("\n  All fractions verified with exact rational arithmetic.")
print("=" * 70)
