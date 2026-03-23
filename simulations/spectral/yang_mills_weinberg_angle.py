#!/usr/bin/env python3
"""
WEINBERG ANGLE FROM E6 ARCHITECTURE
=====================================
Paper 9 Extension

Tree-level prediction: m_W = v/3
Measured: m_W = 80.377 GeV, v = 246.22 GeV
m_W/v = 0.32644, 1/3 = 0.33333, diff = 0.00689

The question: is the correction from 1/3 to 0.32644 architectural?

If m_W = v * (1/3 - delta), what is delta?
delta = 1/3 - m_W/v = 0.33333 - 0.32644 = 0.00689

Is delta an E6 architectural number?
"""
import numpy as np

# Physical constants (PDG 2024)
v = 246.22          # GeV, Higgs vev
m_W = 80.377        # GeV
m_Z = 91.1876       # GeV
m_H = 125.25        # GeV
alpha_em_mZ = 1/127.951  # alpha_em at m_Z (running)
alpha_em_0 = 1/137.036   # alpha_em at zero momentum
G_F = 1.1663788e-5       # GeV^-2, Fermi constant

# Architecture
r_E6 = 6; h_E6 = 12; Phi = 1/6; R_inf = 1.4793
xi = 3; threshold = 4/3; n_gates = 5

print("=" * 70)
print("WEINBERG ANGLE FROM E6 ARCHITECTURE")
print("=" * 70)

# ============================================================================
# 1. THE TREE-LEVEL PREDICTION
# ============================================================================
print("\n" + "=" * 70)
print("1. TREE-LEVEL: m_W = v/3")
print("=" * 70)

m_W_tree = v / 3
ratio_actual = m_W / v
delta = 1/3 - ratio_actual

print(f"\n  v = {v} GeV")
print(f"  m_W(measured) = {m_W} GeV")
print(f"  m_W/v = {ratio_actual:.8f}")
print(f"  1/3   = {1/3:.8f}")
print(f"  delta = 1/3 - m_W/v = {delta:.8f}")
print(f"  m_W(tree) = v/3 = {m_W_tree:.4f} GeV")
print(f"  m_W(meas) = {m_W:.4f} GeV")
print(f"  Difference: {m_W_tree - m_W:.4f} GeV = {(m_W_tree - m_W)*1000:.1f} MeV")
print(f"  Fractional: {delta / (1/3) * 100:.3f}%")

# In the Standard Model: m_W = g * v / 2
# where g is the SU(2)_L coupling constant
# g/2 = m_W/v = 0.32644
# So g = 0.65289
g_weak = 2 * m_W / v
print(f"\n  Standard Model: g_weak = 2*m_W/v = {g_weak:.6f}")
print(f"  If m_W = v/3: g_weak = 2/3 = {2/3:.6f}")
print(f"  Measured g_weak = {g_weak:.6f}")

# Weinberg angle
sin2_thetaW = 1 - (m_W/m_Z)**2
cos_thetaW = m_W / m_Z
thetaW = np.arccos(cos_thetaW)
print(f"\n  Weinberg angle:")
print(f"    sin^2(theta_W) = {sin2_thetaW:.8f}")
print(f"    cos(theta_W) = {cos_thetaW:.8f}")
print(f"    theta_W = {np.degrees(thetaW):.4f} degrees")

# If m_W = v/3, what sin^2(theta_W) is predicted?
# m_W/m_Z = cos(theta_W), and m_Z = m_W/cos(theta_W)
# But m_Z is also related to v: m_Z = v * sqrt(g^2 + g'^2) / 2
# If g = 2/3: m_Z = v * sqrt(4/9 + g'^2) / 2

# In the SM: sin^2(theta_W) = 1 - m_W^2/m_Z^2 = g'^2/(g^2 + g'^2)
# At tree level with m_W = v*g/2 and m_Z = v*sqrt(g^2+g'^2)/2:
# sin^2 = g'^2 / (g^2 + g'^2)
# If g = 2/3 and sin^2 = 0.2231: g' = g*sin/cos = g*sqrt(sin^2/(1-sin^2))
g_prime = g_weak * np.sqrt(sin2_thetaW / (1 - sin2_thetaW))
print(f"\n  g' (hypercharge coupling) = {g_prime:.6f}")
print(f"  g/g' = {g_weak/g_prime:.6f}")

# ============================================================================
# 2. THE CORRECTION delta
# ============================================================================
print("\n" + "=" * 70)
print("2. IS THE CORRECTION ARCHITECTURAL?")
print("=" * 70)

print(f"\n  delta = 1/3 - m_W/v = {delta:.8f}")
print(f"  m_W = v * (1/3 - delta) = v * {ratio_actual:.8f}")

# Test delta against architectural expressions
print(f"\n  Testing delta = {delta:.8f} against E6 expressions:")
candidates = {
    "1/h^2 = 1/144":                   1/h_E6**2,
    "Phi^2 = 1/36":                    Phi**2,
    "Phi/h = 1/72":                    Phi/h_E6,
    "1/(r*h) = 1/72":                  1/(r_E6*h_E6),
    "1/(2*h^2) = 1/288":               1/(2*h_E6**2),
    "1/(h*r*2) = 1/144":               1/(h_E6*r_E6*2),
    "(R_inf - 3/2)":                   R_inf - 3/2,
    "Phi^2 * R_inf":                   Phi**2 * R_inf,
    "1/(r^2*h) = 1/432":               1/(r_E6**2 * h_E6),
    "alpha_em(0) = 1/137":             alpha_em_0,
    "alpha_em(mZ) = 1/128":            alpha_em_mZ,
    "3*alpha_em(mZ)/(4*pi)":           3*alpha_em_mZ/(4*np.pi),
    "alpha_em(mZ)/pi":                 alpha_em_mZ/np.pi,
    "11*alpha_em(mZ)/(12*pi)":         11*alpha_em_mZ/(12*np.pi),
    "Phi * alpha_em(mZ)":              Phi * alpha_em_mZ,
    "1/(4*pi*h) = 1/(48*pi)":          1/(4*np.pi*h_E6),
    "1/(2*pi*h) = 1/(24*pi)":          1/(2*np.pi*h_E6),
}

print(f"  {'Expression':>35} {'Value':>12} {'diff':>12} {'ratio':>10}")
print("  " + "-" * 72)

best_name = None; best_diff = 1e10
for name, val in sorted(candidates.items(), key=lambda x: abs(x[1] - delta)):
    diff = abs(val - delta)
    ratio = delta / val if abs(val) > 1e-15 else float('inf')
    marker = ""
    if diff < best_diff:
        best_diff = diff; best_name = name
        marker = " <-- BEST"
    if diff < 0.005:
        marker = " <-- CLOSE"
    print(f"  {name:>35} {val:>12.8f} {diff:>12.8f} {ratio:>10.4f}{marker}")

# ============================================================================
# 3. THE RADIATIVE CORRECTION INTERPRETATION
# ============================================================================
print("\n" + "=" * 70)
print("3. RADIATIVE CORRECTION INTERPRETATION")
print("=" * 70)

# In the SM, the W mass receives radiative corrections:
# m_W^2 = (pi * alpha_em) / (sqrt(2) * G_F * sin^2(theta_W)) * (1 + Delta_r)
# where Delta_r ~ 0.036 is the radiative correction

# Compute Delta_r from measured quantities
# m_W^2 = m_W_tree^2 * (1 + Delta_r)  approximately
# Delta_r ~ 2 * (m_W_tree - m_W) / m_W_tree
Delta_r_approx = 2 * (m_W_tree - m_W) / m_W_tree
print(f"\n  Tree-level: m_W = v/3 = {m_W_tree:.4f} GeV")
print(f"  Measured:   m_W = {m_W:.4f} GeV")
print(f"  Approx Delta_r = 2*(tree-meas)/tree = {Delta_r_approx:.6f}")

# More precisely: m_W^2 / m_W_tree^2 = 1 - Delta_r_mass
Delta_r_mass = 1 - (m_W / m_W_tree)**2
print(f"  Exact:  1 - (m_W/m_W_tree)^2 = {Delta_r_mass:.8f}")

# Standard Model Delta_r ~ 0.036 at one loop
# Main contributions: top quark loop, Higgs loop, W/Z self-energy
# Delta_r = alpha/(4*pi*sin^2) * [top + Higgs + gauge]
# top: ~ 3*G_F*m_t^2 / (8*sqrt(2)*pi^2) ~ 0.009
# Higgs: ~ -11*G_F*m_Z^2*sin^2/(48*sqrt(2)*pi^2) * ln(m_H/m_Z) ~ -0.003
# gauge: ~ alpha/(4*pi*sin^2) * (7/4 * ln(m_Z/m_W) + ...) ~ 0.03

# Test Delta_r against architecture
print(f"\n  Testing Delta_r = {Delta_r_mass:.8f} against architecture:")

dr_candidates = {
    "1/h^2 = 1/144 = 0.00694":                1/h_E6**2,
    "Phi^2 = 1/36 = 0.02778":                 Phi**2,
    "Phi/h = 1/72 = 0.01389":                 Phi/h_E6,
    "alpha_em(0)/pi = 0.00232":               alpha_em_0/np.pi,
    "3*alpha_em(mZ)/pi = 0.00745":            3*alpha_em_mZ/np.pi,
    "11*alpha_em(mZ)/(6*pi)":                 11*alpha_em_mZ/(6*np.pi),
    "alpha_em(mZ)*h/pi = 0.0298":             alpha_em_mZ*h_E6/np.pi,
    "(m_t/v)^2 * 3/(8*pi^2) = 0.0093":       (172.69/v)**2 * 3/(8*np.pi**2),
    "alpha_s(mZ)/pi = 0.0376":               0.118/np.pi,
    "Phi^2 * h/r = 1/18 = 0.0556":           Phi**2 * h_E6/r_E6,
    "1/(r*h*Phi) = 1/12 = 0.0833":           1/(r_E6*h_E6*Phi),
    "1/h^2 + Phi^2 = 0.0347":                1/h_E6**2 + Phi**2,
    "2/h^2 + Phi/h = 0.0278":                2/h_E6**2 + Phi/h_E6,
}

for name, val in sorted(dr_candidates.items(), key=lambda x: abs(x[1] - Delta_r_mass)):
    diff = abs(val - Delta_r_mass)
    print(f"    {name:>45} = {val:>10.6f}, diff = {diff:.6f}"
          + (" <-- CLOSE" if diff < 0.005 else ""))

# ============================================================================
# 4. sin^2(theta_W) FROM ARCHITECTURE
# ============================================================================
print("\n" + "=" * 70)
print("4. WEINBERG ANGLE -- ARCHITECTURAL PREDICTIONS")
print("=" * 70)

print(f"\n  Measured sin^2(theta_W) = {sin2_thetaW:.8f}")
print(f"\n  Testing against architectural expressions:")

sw_candidates = {
    "1/4 = 0.25":                       1/4,
    "3/8 = 0.375 (SU(5) GUT)":         3/8,
    "Phi + 1/12 = 1/4":                Phi + 1/12,
    "r/(r+h) = 6/18 = 1/3":            r_E6/(r_E6 + h_E6),
    "3/(4*h) = 1/16":                  3/(4*h_E6),
    "(h-r)/(2*h) = 1/4":               (h_E6-r_E6)/(2*h_E6),
    "Phi * (8/6) = 2/9":               Phi * 8/6,
    "n/(h+n+r) = 5/23":                n_gates/(h_E6+n_gates+r_E6),
    "1 - (2/3)^2 = 5/9":               1 - (2/3)**2,
    "1/3 - 1/h = 1/3-1/12 = 1/4":     1/3 - 1/h_E6,
    "(4/3-1)^2 = 1/9":                 (threshold - 1)**2,
    "h/(h^2-r^2) = 12/108 = 1/9":     h_E6/(h_E6**2 - r_E6**2),
    "(1 - 4/(3*R_inf)^2)":             1 - (4/(3*R_inf))**2,
}

for name, val in sorted(sw_candidates.items(), key=lambda x: abs(x[1] - sin2_thetaW)):
    diff = abs(val - sin2_thetaW)
    pct = diff / sin2_thetaW * 100
    print(f"    {name:>40} = {val:>10.6f}, diff = {diff:.6f} ({pct:.1f}%)"
          + (" <-- CLOSE" if pct < 5 else ""))

# The closest: sin^2 ~ 0.223
# Test: is sin^2 = something simple involving alpha_em and architecture?
# At the Z pole: sin^2(eff) = 0.23122 (more commonly quoted)
sin2_eff = 0.23122
print(f"\n  sin^2(theta_W, eff, Z-pole) = {sin2_eff}")
print(f"  3/13 = {3/13:.6f} (diff = {abs(sin2_eff - 3/13):.6f}, {abs(sin2_eff - 3/13)/sin2_eff*100:.2f}%)")
print(f"  Note: 13 = h + 1 = h(E6) + 1")

# ============================================================================
# 5. THE g = 2/3 HYPOTHESIS
# ============================================================================
print("\n" + "=" * 70)
print("5. THE g = 2/3 HYPOTHESIS")
print("=" * 70)

print(f"""
  If the tree-level SU(2) coupling is g = 2/3 exactly, then:
    m_W(tree) = g*v/2 = v/3
    g^2 = 4/9

  In the SM: g^2 = 4*pi*alpha_em / sin^2(theta_W)
  If g = 2/3: sin^2 = 4*pi*alpha_em / (4/9) = 9*pi*alpha_em
""")

sin2_from_g23 = 9 * np.pi * alpha_em_mZ
print(f"  sin^2(theta_W) from g=2/3 at m_Z:")
print(f"    = 9*pi*alpha_em(m_Z) = 9*pi/{1/alpha_em_mZ:.3f}")
print(f"    = {sin2_from_g23:.6f}")
print(f"    Measured: {sin2_thetaW:.6f}")
print(f"    Diff: {abs(sin2_from_g23 - sin2_thetaW):.6f}")

# At zero momentum
sin2_from_g23_0 = 9 * np.pi * alpha_em_0
print(f"\n  sin^2(theta_W) from g=2/3 at q=0:")
print(f"    = 9*pi*alpha_em(0) = 9*pi/137.036")
print(f"    = {sin2_from_g23_0:.6f}")
print(f"    Measured (low-energy): ~0.238")

# g^2 in architecture:
# g = 2/3 = 2r(E6)/(2h(E6)) ... no that's 1/2
# g = 2/3: the numerator 2 is the dimension of the spinor
#           the denominator 3 is N_c
# Or: g = 2 * DIM_SPINOR / (2 * N_c) = 2*1/3 ... no
# g = 2/r(E6) = 2/6 = 1/3 ... no
# g = 2/3 = number of spinor components / number of colours
# In the architecture: spinor is C^2 (2 components), gauge is SU(3) (3 colours)
# g_weak = dim(spinor) / N_c = 2/3

print(f"\n  Architectural interpretation of g = 2/3:")
print(f"    g = dim(C^2) / N_c = 2/3")
print(f"    = spinor dimension / number of colours")
print(f"    = (forward spinor components) / (Eisenstein sublattices)")
print(f"    This is the ratio of the carrier space to the gauge space.")

# ============================================================================
# 6. COMBINED: g = 2/3 + radiative corrections
# ============================================================================
print("\n" + "=" * 70)
print("6. FULL PREDICTION: g = 2/3 + corrections")
print("=" * 70)

# The measured g_weak at m_Z includes radiative corrections
# g(m_Z) = g_tree * (1 + delta_g)
# 2*m_W/v = g(m_Z) = g_tree * (1 + delta_g)
delta_g = g_weak / (2/3) - 1
print(f"\n  g_tree = 2/3 = {2/3:.8f}")
print(f"  g(m_Z) = 2*m_W/v = {g_weak:.8f}")
print(f"  delta_g = g(mZ)/g_tree - 1 = {delta_g:.8f}")
print(f"  |delta_g| = {abs(delta_g):.6f} = {abs(delta_g)*100:.3f}%")

# The correction delta_g is NEGATIVE (g decreases from tree to physical)
# In the SM, the SU(2) coupling INCREASES at low energy (not asymptotically free)
# So the correction should be understood at the right scale

# At tree level: sin^2(theta_W) = g'^2/(g^2 + g'^2)
# Measured: sin^2 = 0.2231 at m_Z
# If g = 2/3: g'^2 = g^2 * sin^2/(1-sin^2) = (4/9) * 0.2231/0.7769 = 0.1278
# g' = 0.3575
g_prime_from_g23 = (2/3) * np.sqrt(sin2_thetaW / (1 - sin2_thetaW))
print(f"\n  If g = 2/3 at tree level:")
print(f"    g' = g * sqrt(sin^2/(1-sin^2)) = {g_prime_from_g23:.6f}")
print(f"    g'/g = {g_prime_from_g23/(2/3):.6f} = tan(theta_W)")
print(f"    Compare: 1/sqrt(3) = {1/np.sqrt(3):.6f}")
print(f"    diff from 1/sqrt(3): {abs(g_prime_from_g23/(2/3) - 1/np.sqrt(3)):.6f}")

# Test: g'/g = 1/sqrt(3)? That would give sin^2 = 1/4 (GUT-like)
# Measured: g'/g = tan(28.7 deg) = 0.5357
print(f"\n  tan(theta_W) = {np.tan(thetaW):.6f}")
print(f"  1/sqrt(3) = {1/np.sqrt(3):.6f} (would give sin^2 = 1/4)")
print(f"  diff = {abs(np.tan(thetaW) - 1/np.sqrt(3)):.6f}")

# ============================================================================
# VERDICT
# ============================================================================
print("\n" + "=" * 70)
print("VERDICT: WEINBERG ANGLE")
print("=" * 70)

print(f"""
  TREE-LEVEL HYPOTHESIS: g_weak = 2/3, giving m_W = v/3
    m_W(tree) = {m_W_tree:.4f} GeV
    m_W(meas) = {m_W:.4f} GeV
    Correction: {delta_g*100:.2f}% (= {delta_g:.6f})

  THE CORRECTION:
    delta_g = {delta_g:.6f}
    Closest E6 expression: see table above
    The correction is O(alpha_em) as expected for a radiative correction
    but does NOT match any simple E6 architectural combination tested.

  sin^2(theta_W) PREDICTION:
    If g=2/3 exact: sin^2 = 9*pi*alpha_em = {sin2_from_g23:.4f}
    Measured: sin^2 = {sin2_thetaW:.4f}
    These disagree by {abs(sin2_from_g23 - sin2_thetaW)/sin2_thetaW*100:.1f}%
    So g=2/3 with alpha_em does NOT exactly predict the Weinberg angle.

  CONCLUSION:
    m_W/v = 0.326 is CLOSE to 1/3 (2.1% off) but the correction
    is not cleanly architectural. The 2.1% is the size of a typical
    electroweak radiative correction, suggesting that 1/3 is the
    tree-level value and the deviation is genuine loop physics.

    The hypothesis g = 2/3 = dim(spinor)/N_c is suggestive but
    NOT confirmed at the precision needed. The Weinberg angle is
    NOT a clean architectural prediction in this framework.

    STATUS: SUGGESTIVE BUT UNCONFIRMED.
    The 0.01% glueball mass formula (v/h^2 = 1.710 GeV) is
    far more robust than any electroweak prediction.
""")

# Save
result_file = "C:/Users/selin/merkabit_results/yang_mills/weinberg_angle_results.txt"
with open(result_file, 'w') as f:
    f.write("WEINBERG ANGLE TEST RESULTS\n")
    f.write(f"m_W/v = {ratio_actual:.8f}\n")
    f.write(f"1/3 = {1/3:.8f}\n")
    f.write(f"delta = {delta:.8f}\n")
    f.write(f"delta_g = {delta_g:.8f}\n")
    f.write(f"sin2(thetaW) = {sin2_thetaW:.8f}\n")
    f.write(f"sin2 from g=2/3: {sin2_from_g23:.8f}\n")
    f.write(f"Status: SUGGESTIVE BUT UNCONFIRMED\n")
print(f"  Results saved to: {result_file}")
print("=" * 70)
