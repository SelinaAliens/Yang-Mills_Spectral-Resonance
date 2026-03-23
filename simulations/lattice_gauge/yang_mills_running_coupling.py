#!/usr/bin/env python3
"""
YANG-MILLS RUNNING COUPLING -- SCALE IDENTIFICATION
=====================================================
Paper 9, Lemma 5 completion attempt

The QCD beta function at one loop:
  beta(g) = -(11*N_c - 2*N_f) / (16*pi^2) * g^3

For SU(3) with N_f active flavours, the running coupling:
  alpha_s(mu) = alpha_s(mu_0) / (1 + (b_0 * alpha_s(mu_0)/(2*pi)) * ln(mu/mu_0))

where b_0 = (11*N_c - 2*N_f)/3.

The RATIO of gap values at two scales:
  If the architectural gap ratio (weak/strong) = 4 at the architectural scale,
  and the physical ratio m_W/m_proton = 85.7 at the QCD scale,
  then the running factor = 85.7/4 = 21.4.

QUESTION: Does the QCD running coupling, starting from an architecturally
motivated scale mu_arch, produce this factor of 21.4 when run down to
the QCD scale?

If yes: the architectural scale is identified, Problem B is solved,
and the merkabit gap 1/24 can be converted to physical MeV.
"""
import numpy as np
import time

# Physical constants
Lambda_QCD = 0.200    # GeV (200 MeV), MS-bar scheme approximate
m_proton = 0.9383     # GeV
m_W = 80.377          # GeV
m_Z = 91.188          # GeV
m_glueball_0pp = 1.710  # GeV (lattice QCD prediction for lightest 0++)

# QCD parameters
N_c = 3  # SU(3) colours

# Quark masses (approximate, GeV)
m_quarks = {
    'u': 0.0022, 'd': 0.0047, 's': 0.095,
    'c': 1.275, 'b': 4.18, 't': 173.0
}

# Architecture constants
h_E6 = 12; r_E6 = 6; Phi = 1/6; xi = 3; R_inf = 1.4793
threshold = 4/3
Delta_3D = 1/24   # strong force gap
Delta_4D = 1/6    # weak force gap
gap_ratio_arch = Delta_4D / Delta_3D  # = 4
gap_ratio_phys = m_W / m_proton       # = 85.7
running_factor = gap_ratio_phys / gap_ratio_arch  # = 21.4

print("=" * 70)
print("YANG-MILLS RUNNING COUPLING -- SCALE IDENTIFICATION")
print("=" * 70)
print(f"  Gap ratio (architectural): Delta_4D/Delta_3D = {gap_ratio_arch}")
print(f"  Gap ratio (physical):      m_W/m_proton = {gap_ratio_phys:.1f}")
print(f"  Running factor needed:     {running_factor:.2f}")

# ============================================================================
# QCD RUNNING COUPLING
# ============================================================================

def n_active_flavours(mu):
    """Number of active quark flavours at scale mu (GeV)."""
    n = 0
    for m in m_quarks.values():
        if mu > 2 * m:  # threshold at 2*m_quark
            n += 1
    return n

def b0(nf):
    """One-loop beta function coefficient."""
    return (11 * N_c - 2 * nf) / 3

def b1(nf):
    """Two-loop beta function coefficient."""
    return (34 * N_c**2 - (10 * N_c + 6 * (N_c**2 - 1)/(2*N_c)) * nf) / 3
    # Simplified: 34*9 - (30 + 6*4/3)*nf = 306 - 38*nf (for Nc=3)
    # Actually: b1 = (306 - 38*nf)/3

def alpha_s_1loop(mu, alpha_s_ref, mu_ref):
    """One-loop running of alpha_s from mu_ref to mu."""
    nf = n_active_flavours(mu)
    nf_ref = n_active_flavours(mu_ref)
    # Use the formula with Lambda parameter
    # alpha_s(mu) = 2*pi / (b0 * ln(mu/Lambda))
    # Matching at mu_ref: Lambda = mu_ref * exp(-2*pi / (b0 * alpha_s_ref))
    b = b0(nf_ref)
    if b <= 0:
        return alpha_s_ref  # no asymptotic freedom
    log_ratio = np.log(mu / mu_ref)
    denominator = 1 + b * alpha_s_ref / (2 * np.pi) * log_ratio
    if denominator <= 0:
        return float('inf')  # hit Landau pole
    return alpha_s_ref / denominator

def alpha_s_2loop(mu, alpha_s_ref, mu_ref):
    """Two-loop running of alpha_s."""
    nf = n_active_flavours(mu)
    b_0 = b0(nf)
    b_1 = b1(nf)
    if b_0 <= 0:
        return alpha_s_ref
    L = np.log(mu / mu_ref)
    # Iterative solution
    a = alpha_s_ref
    for _ in range(50):
        beta = -b_0/(2*np.pi) * a**2 - b_1/(8*np.pi**2) * a**3
        a_new = alpha_s_ref + beta * L
        if abs(a_new - a) < 1e-10:
            break
        a = 0.5 * (a + a_new)
    return max(a, 0.001)

def run_coupling_with_thresholds(mu_target, alpha_s_start, mu_start):
    """Run alpha_s from mu_start down to mu_target, crossing quark thresholds."""
    # Sort quark thresholds between mu_target and mu_start
    thresholds = sorted([2*m for m in m_quarks.values()
                         if mu_target < 2*m < mu_start], reverse=True)

    mu_current = mu_start
    alpha_current = alpha_s_start

    for mu_thresh in thresholds:
        # Run from current scale to threshold
        alpha_current = alpha_s_1loop(mu_thresh, alpha_current, mu_current)
        mu_current = mu_thresh
        # At threshold, nf changes -- continuous matching

    # Final run to target
    alpha_final = alpha_s_1loop(mu_target, alpha_current, mu_current)
    return alpha_final

# ============================================================================
# TEST 1: What running factor does QCD produce between two scales?
# ============================================================================
print("\n" + "=" * 70)
print("TEST 1: QCD running factor between architectural and QCD scales")
print("=" * 70)

# Known: alpha_s(m_Z) = 0.1179 (PDG 2024)
alpha_s_mZ = 0.1179

print(f"\n  Reference: alpha_s(m_Z = {m_Z} GeV) = {alpha_s_mZ}")
print(f"  N_f at m_Z: {n_active_flavours(m_Z)}")

# Compute alpha_s at various scales
print(f"\n  {'mu (GeV)':>12} {'N_f':>4} {'alpha_s(1L)':>12} {'alpha_s/alpha_s(mZ)':>20}")
print("  " + "-" * 52)

test_scales = [0.5, 1.0, 2.0, 5.0, 10.0, m_Z, 200, 500, 1000, 2400, 5000, 10000]
alpha_at_scale = {}

for mu in test_scales:
    nf = n_active_flavours(mu)
    alpha = alpha_s_1loop(mu, alpha_s_mZ, m_Z)
    alpha_at_scale[mu] = alpha
    ratio = alpha / alpha_s_mZ
    print(f"  {mu:>12.1f} {nf:>4} {alpha:>12.6f} {ratio:>20.4f}")

# ============================================================================
# TEST 2: Architectural scale candidates
# ============================================================================
print("\n" + "=" * 70)
print("TEST 2: Architectural scale candidates")
print("  Testing which mu_arch gives running factor = 21.4")
print("=" * 70)

# The running factor between two scales in QCD:
# If the gap ratio at mu_arch = 4, and at mu_QCD it becomes 85.7,
# then some physical process amplifies by 21.4.
#
# The amplification comes from the RATIO of coupling constants:
# g^2(mu_QCD) / g^2(mu_arch) = alpha_s(mu_QCD) / alpha_s(mu_arch)
#
# Or from the confinement scale: the string tension sigma goes as
# sigma ~ Lambda_QCD^2 * exp(-const/g^2), so the ratio of gap values
# at different scales involves exp(const * (1/g^2(high) - 1/g^2(low)))

# Let's compute alpha_s(mu_arch) / alpha_s(m_proton) for each candidate
mu_proton = m_proton  # ~ 1 GeV

print(f"\n  Reference scale: mu_QCD = m_proton = {m_proton} GeV")
print(f"  alpha_s(m_proton) = {alpha_s_1loop(m_proton, alpha_s_mZ, m_Z):.6f}")

alpha_at_proton = alpha_s_1loop(m_proton, alpha_s_mZ, m_Z)

arch_candidates = {
    "h * Lambda_QCD = 12 * 0.2 = 2.4 GeV":   h_E6 * Lambda_QCD,
    "R_inf * Lambda_QCD = 0.296 GeV":          R_inf * Lambda_QCD,
    "56 * Lambda_QCD = 11.2 GeV":              56 * Lambda_QCD,
    "168 * Lambda_QCD = 33.6 GeV":             168 * Lambda_QCD,
    "672 * Lambda_QCD = 134.4 GeV":            672 * Lambda_QCD,
    "h * m_proton = 11.26 GeV":                h_E6 * m_proton,
    "56 * m_proton = 52.5 GeV":                56 * m_proton,
    "m_W = 80.4 GeV":                          m_W,
    "m_Z = 91.2 GeV":                          m_Z,
    "4/3 * m_W = 107 GeV":                     threshold * m_W,
    "h^2 * Lambda_QCD = 28.8 GeV":             h_E6**2 * Lambda_QCD,
    "m_glueball = 1.71 GeV":                   m_glueball_0pp,
    "4 * Lambda_QCD = 0.8 GeV":                4 * Lambda_QCD,
    "1/Delta_3D * Lambda_QCD = 24*0.2 = 4.8":  (1/Delta_3D) * Lambda_QCD,
    "1/Delta_4D * Lambda_QCD = 6*0.2 = 1.2":   (1/Delta_4D) * Lambda_QCD,
    "sqrt(672) * Lambda_QCD = 5.19 GeV":        np.sqrt(672) * Lambda_QCD,
}

print(f"\n  {'Candidate':>45} {'mu (GeV)':>10} {'alpha_s':>10} "
      f"{'alpha_s/a_p':>12} {'factor':>8} {'diff':>8}")
print("  " + "-" * 98)

best_match_name = None
best_match_diff = 1e10

for name, mu_arch in sorted(arch_candidates.items(), key=lambda x: x[1]):
    if mu_arch < 0.3:
        # Below Lambda_QCD, perturbative QCD invalid
        print(f"  {name:>45} {mu_arch:>10.3f} -- below Lambda_QCD (non-perturbative)")
        continue

    alpha_arch = alpha_s_1loop(mu_arch, alpha_s_mZ, m_Z)
    alpha_ratio = alpha_at_proton / alpha_arch if alpha_arch > 0.001 else float('inf')

    # The "factor" that converts architectural gap ratio to physical:
    # Several possible mechanisms:
    # (a) Simple coupling ratio: factor = alpha_s(low) / alpha_s(high)
    # (b) Squared: factor = (alpha_s(low) / alpha_s(high))^2
    # (c) Exponential: factor = exp(const * (1/alpha_s(high) - 1/alpha_s(low)))

    factor_a = alpha_ratio
    factor_b = alpha_ratio**2

    # Log factor (dimensional transmutation)
    # Lambda = mu * exp(-2*pi/(b0*alpha_s))
    # Ratio of Lambda values gives exponential factor
    b_low = b0(n_active_flavours(m_proton))
    b_high = b0(n_active_flavours(mu_arch))
    if alpha_arch > 0.001 and alpha_at_proton > 0.001:
        log_factor = 2*np.pi * (1/(b_high * alpha_arch) - 1/(b_low * alpha_at_proton))
        factor_c = np.exp(log_factor) if abs(log_factor) < 50 else float('inf')
    else:
        factor_c = float('inf')

    diff_a = abs(factor_a - running_factor)
    diff_b = abs(factor_b - running_factor)

    best_factor = factor_a
    best_diff_local = diff_a
    marker = ""

    if diff_a < best_match_diff:
        best_match_diff = diff_a
        best_match_name = name
        marker = " <-- BEST(a)"
    if diff_b < best_match_diff:
        best_match_diff = diff_b
        best_match_name = name + " [squared]"
        marker = " <-- BEST(b)"

    print(f"  {name:>45} {mu_arch:>10.3f} {alpha_arch:>10.6f} "
          f"{alpha_ratio:>12.4f} {factor_a:>8.2f} {diff_a:>8.2f}{marker}")

print(f"\n  Target running factor: {running_factor:.2f}")
print(f"  Best match: {best_match_name} (diff = {best_match_diff:.2f})")

# ============================================================================
# TEST 3: Invert the problem -- what mu_arch gives factor = 21.4?
# ============================================================================
print("\n" + "=" * 70)
print("TEST 3: What scale gives exactly factor = 21.4?")
print("=" * 70)

# Solve: alpha_s(m_proton) / alpha_s(mu) = 21.4
# alpha_s(mu) = alpha_s(m_proton) / 21.4
target_alpha = alpha_at_proton / running_factor
print(f"  Need: alpha_s(mu_arch) = alpha_s(proton) / {running_factor:.1f} = "
      f"{alpha_at_proton:.6f} / {running_factor:.1f} = {target_alpha:.6f}")

# Find mu where alpha_s = target_alpha
# Binary search
mu_low, mu_high = 1.0, 100000.0
for _ in range(100):
    mu_mid = np.sqrt(mu_low * mu_high)  # geometric mean
    alpha_mid = alpha_s_1loop(mu_mid, alpha_s_mZ, m_Z)
    if alpha_mid > target_alpha:
        mu_low = mu_mid
    else:
        mu_high = mu_mid

mu_solution = np.sqrt(mu_low * mu_high)
alpha_check = alpha_s_1loop(mu_solution, alpha_s_mZ, m_Z)
print(f"  Solution: mu_arch = {mu_solution:.2f} GeV")
print(f"  Check: alpha_s({mu_solution:.2f}) = {alpha_check:.6f} (target {target_alpha:.6f})")
print(f"  N_f at this scale: {n_active_flavours(mu_solution)}")

# Express in architectural units
print(f"\n  mu_arch in architectural units:")
print(f"    mu_arch / Lambda_QCD = {mu_solution / Lambda_QCD:.2f}")
print(f"    mu_arch / m_proton = {mu_solution / m_proton:.2f}")
print(f"    mu_arch / m_W = {mu_solution / m_W:.4f}")

# Test architectural expressions
print(f"\n  Architectural candidate matching for mu_arch/Lambda_QCD = {mu_solution/Lambda_QCD:.2f}:")
for name, val in [
    ("h(E6)^2 = 144", h_E6**2),
    ("dim(E6) = 78", 78),
    ("dim(E7) = 133", 133),
    ("168 = |PSL(2,7)|", 168),
    ("672/4 = 168", 672/4),
    ("56 * h/4 = 168", 56 * h_E6 / 4),
    ("4 * 56 = 224", 4 * 56),
    ("672 = total assoc", 672),
    ("alpha_inv = 137", 137),
    ("h * r * (4/3) = 96", h_E6 * r_E6 * threshold),
    ("24 * h = 288", 24 * h_E6),
    ("56^2/168 = 18.67", 56**2/168),
    ("h^3/12 = 144", h_E6**3/12),
    ("2*dim(E6) = 156", 2*78),
]:
    diff = abs(val - mu_solution / Lambda_QCD)
    print(f"    {name:30s} = {val:>8.2f}, diff = {diff:.2f}"
          + (" <-- CLOSE" if diff < 10 else ""))

# ============================================================================
# TEST 4: Alternative -- the factor comes from the MASS ratio, not coupling
# ============================================================================
print("\n" + "=" * 70)
print("TEST 4: Mass ratio via dimensional transmutation")
print("=" * 70)
print("""
  In QCD, the proton mass arises from dimensional transmutation:
    m_proton ~ Lambda_QCD * C
  where C ~ 4-5 depends on non-perturbative physics.

  The W mass arises from electroweak symmetry breaking:
    m_W = g_weak * v / 2 ~ 80.4 GeV

  The ratio m_W/m_proton = 85.7 is NOT a pure QCD ratio -- it
  involves the electroweak scale v = 246 GeV.

  Better question: what is the PURE QCD mass gap ratio?
  m_glueball / Lambda_QCD ~ 8.6
  And what is the architectural prediction for this?
""")

# Pure QCD: m_glueball / Lambda_QCD
ratio_glueball = m_glueball_0pp / Lambda_QCD
print(f"  m_glueball(0++) / Lambda_QCD = {ratio_glueball:.2f}")

# The architectural gap is Delta_3D = 1/24 in lattice units
# If the lattice spacing a = 1/mu_latt, then
# m_gap_phys = Delta_3D * mu_latt
# And m_gap_phys = m_glueball gives:
# mu_latt = m_glueball / Delta_3D = 1710 MeV / (1/24) = 41040 MeV = 41 GeV
mu_latt_from_glueball = m_glueball_0pp / Delta_3D
print(f"\n  If Delta_3D = 1/24 gives m_glueball:")
print(f"    mu_latt = m_glueball / Delta_3D = {mu_latt_from_glueball:.1f} GeV")
print(f"    mu_latt / Lambda_QCD = {mu_latt_from_glueball / Lambda_QCD:.1f}")
print(f"    mu_latt / m_proton = {mu_latt_from_glueball / m_proton:.1f}")

# What alpha_s at this lattice scale?
alpha_at_latt = alpha_s_1loop(mu_latt_from_glueball, alpha_s_mZ, m_Z)
print(f"    alpha_s(mu_latt) = {alpha_at_latt:.6f}")
print(f"    g^2 = 4*pi*alpha_s = {4*np.pi*alpha_at_latt:.4f}")

# Is mu_latt an architectural number?
print(f"\n  mu_latt / Lambda_QCD = {mu_latt_from_glueball/Lambda_QCD:.1f}")
print(f"  Compare: 4 * 56 / h = {4*56/h_E6:.1f} = {4*56//h_E6}")
# 205.2 ... close to anything?
for name, val in [
    ("672/h * h = 672", 672),
    ("168 + 37.2 = 205.2", 205.2),
    ("dim(E6) * h/r * 1/(2*pi) * h = ...", 78 * 2 / (2*np.pi) * h_E6),
    ("(4/3)^12 * 56 = ...", (4/3)**12 * 56),
    ("exp(h/2) * h = ...", np.exp(h_E6/2) * h_E6),
]:
    print(f"    {name:45s} = {val:.2f}")

# ============================================================================
# TEST 5: The correct comparison -- lattice QCD results
# ============================================================================
print("\n" + "=" * 70)
print("TEST 5: Comparison with lattice QCD mass gap calculations")
print("=" * 70)
print("""
  Lattice QCD computes the glueball spectrum at various beta values.
  The mass gap in lattice units a*m is extracted, then converted to
  physical units using the Sommer parameter r_0 ~ 0.5 fm.

  Key lattice QCD results (SU(3), quenched):
    a * m(0++) at beta = 6.0:  ~0.56  [Morningstar & Peardon 1999]
    a * m(0++) at beta = 6.2:  ~0.43
    a * m(0++) at beta = 6.4:  ~0.33

  The gap DECREASES with increasing beta (finer lattice).
  In physical units, all give m(0++) ~ 1.7 GeV.

  The merkabit prediction: Delta_3D = 1/24 = 0.0417 in lattice units.
  This is much SMALLER than lattice QCD values at any beta.

  However: the merkabit lattice is the EISENSTEIN lattice (hexagonal),
  not the hypercubic lattice used in standard lattice QCD.
  The effective beta on the Eisenstein lattice may differ.
""")

# Compute what beta the merkabit corresponds to
# Standard lattice QCD: a * m_gap ~ C * exp(-pi/(b0 * g^2)) at weak coupling
# where C ~ 1 and g^2 = 6/beta for SU(3)

# The merkabit effective beta from saddle point test was 22.9
# g^2 = 6/beta = 6/22.9 = 0.262
beta_eff_merkabit = 22.9
g2_merkabit = 6.0 / beta_eff_merkabit

print(f"  Merkabit effective beta (from saddle point): {beta_eff_merkabit:.1f}")
print(f"  g^2 = 6/beta = {g2_merkabit:.4f}")
print(f"  alpha_s = g^2/(4*pi) = {g2_merkabit/(4*np.pi):.6f}")

# At beta=22.9, lattice QCD would give a very fine lattice
# a ~ Lambda_QCD^(-1) * exp(-pi/(2*b0*g^2)) for nf=0
b_0_quenched = b0(0)  # quenched: nf = 0
# a * Lambda_QCD = exp(-6*pi/(b_0_quenched * 6/beta))
# = exp(-pi*beta/b_0_quenched)
a_Lambda = np.exp(-np.pi * beta_eff_merkabit / b_0_quenched)
print(f"\n  At beta = {beta_eff_merkabit:.1f}:")
print(f"    b_0(nf=0) = {b_0_quenched:.2f}")
print(f"    a * Lambda_QCD ~ exp(-pi*beta/b_0) = exp(-{np.pi*beta_eff_merkabit/b_0_quenched:.2f})")
print(f"    a * Lambda_QCD ~ {a_Lambda:.2e}")
print(f"    a ~ {a_Lambda/Lambda_QCD:.2e} GeV^-1 = {a_Lambda/Lambda_QCD * 0.197:.2e} fm")

# Physical mass gap at this beta
if a_Lambda > 0:
    m_gap_phys_predicted = Delta_3D / (a_Lambda / Lambda_QCD)
    print(f"    m_gap = Delta/a = (1/24) / ({a_Lambda/Lambda_QCD:.2e} GeV^-1)")
    print(f"    m_gap = {m_gap_phys_predicted:.2f} GeV = {m_gap_phys_predicted*1000:.0f} MeV")
    print(f"    Compare m_glueball(0++) = {m_glueball_0pp*1000:.0f} MeV")
    diff_pct = abs(m_gap_phys_predicted - m_glueball_0pp) / m_glueball_0pp * 100
    print(f"    Difference: {diff_pct:.1f}%")

# ============================================================================
# TEST 6: Self-consistent scale determination
# ============================================================================
print("\n" + "=" * 70)
print("TEST 6: Self-consistent scale from Delta and glueball mass")
print("=" * 70)

# The mass gap equation:  m_gap = Delta_lattice / a
# The lattice spacing:     a = f(beta, Lambda_QCD)  [asymptotic scaling]
# Self-consistency:        m_gap(expt) = Delta_lattice / a(beta)

# For the Eisenstein lattice, the relation between a and beta differs
# from the hypercubic lattice because:
# - Coordination number z = 6 (vs 8 for hypercubic in 4D)
# - Plaquettes are triangles (vs squares)
# - The lattice has Z_3 symmetry built in

# The Eisenstein-specific relation:
# On a triangular lattice, the effective action per plaquette involves
# triangles rather than squares. The string tension sigma = lim (W(C)/Area)
# where W(C) is the Wilson loop. For triangular plaquettes:
# sigma_tri = sigma_sq * (2/sqrt(3))  [area correction factor]

area_ratio = 2.0 / np.sqrt(3)  # triangle vs square area ratio at same edge length
print(f"  Area correction (triangle/square plaquette): {area_ratio:.6f}")

# If the merkabit gap 1/24 in Eisenstein lattice units corresponds to
# the glueball mass, what is the Eisenstein lattice spacing?
a_eisen = (1/24) / m_glueball_0pp  # in GeV^-1
a_eisen_fm = a_eisen * 0.197  # convert to fm (hbar*c = 0.197 GeV*fm)
print(f"\n  Eisenstein lattice spacing (if Delta_3D = 1/24 gives glueball):")
print(f"    a = Delta/m_gap = (1/24) / {m_glueball_0pp} GeV")
print(f"    a = {a_eisen:.6f} GeV^-1 = {a_eisen_fm:.4f} fm")

# Compare with standard lattice QCD spacings
# At beta = 6.0: a ~ 0.1 fm
# At beta = 6.4: a ~ 0.06 fm
print(f"  Compare standard lattice QCD:")
print(f"    beta=6.0: a ~ 0.10 fm")
print(f"    beta=6.4: a ~ 0.06 fm")
print(f"    Eisenstein: a = {a_eisen_fm:.4f} fm")

# What beta would this correspond to on a hypercubic lattice?
# a * Lambda_QCD = C * exp(-pi/(2*b0*g^2/6)) ... invert
if a_eisen * Lambda_QCD > 0:
    log_aL = np.log(a_eisen * Lambda_QCD)
    # a * Lambda = C * (b0 * 6/beta)^(b1/(2*b0^2)) * exp(-3*pi*beta/(11*b0))
    # Simplified: beta ~ -b0 * log(a*Lambda) / (pi/...) ... complex
    # Just use: exp(-pi*beta/b_0_quenched) ~ a*Lambda
    beta_equiv = -b_0_quenched * np.log(a_eisen * Lambda_QCD) / np.pi
    print(f"\n  Equivalent hypercubic beta: {beta_equiv:.2f}")
    print(f"  (Standard lattice QCD uses beta ~ 5.7 to 6.5)")

# ============================================================================
# TEST 7: The ratio 4 as RG-invariant
# ============================================================================
print("\n" + "=" * 70)
print("TEST 7: Is the ratio Delta_4D/Delta_3D = 4 RG-invariant?")
print("=" * 70)
print("""
  The ratio of gaps between dimensional levels should be a
  TOPOLOGICAL invariant -- it counts the number of dimensional
  crossings (tetrahedral faces). Topological invariants do not run.

  If Delta_4D/Delta_3D = 4 at ALL scales, then:
    m_W / m_proton should NOT equal 4 -- because m_W and m_proton
    are at DIFFERENT scales, and the coupling runs between them.

  Instead, the ratio 4 applies to masses at the SAME scale:
    m_W / m_(strong bound state at electroweak scale) = 4

  At the electroweak scale mu ~ m_W = 80 GeV, what is the
  "strong force bound state mass"?
""")

# At mu = m_W, alpha_s is:
alpha_at_mW = alpha_s_1loop(m_W, alpha_s_mZ, m_Z)
print(f"  alpha_s(m_W) = {alpha_at_mW:.6f}")

# The "constituent" mass at the W scale
# In QCD, the string tension sigma ~ (0.44 GeV)^2 at low energy
# At higher energy, sigma decreases
# A bound state at mu ~ m_W would have mass ~ sqrt(sigma(m_W)) * const

# Actually, the right comparison at the electroweak scale is:
# The 3D gap = strong confinement scale AT that energy
# The 4D gap = weak boson mass AT that energy

# At m_W, the strong coupling alpha_s ~ 0.12, giving
# Lambda_QCD(m_W) effective ~ m_W * exp(-2*pi/(b0*alpha_s(m_W)))
b_0_5 = b0(5)  # 5 active flavours at m_W
Lambda_eff_mW = m_W * np.exp(-2*np.pi / (b_0_5 * alpha_at_mW))
print(f"  Effective Lambda at m_W: {Lambda_eff_mW:.4f} GeV = {Lambda_eff_mW*1000:.1f} MeV")
print(f"  m_W / Lambda_eff = {m_W / Lambda_eff_mW:.2f}")

# What about the top quark scale?
alpha_at_top = alpha_s_1loop(173.0, alpha_s_mZ, m_Z)
b_0_6 = b0(6)
Lambda_eff_top = 173.0 * np.exp(-2*np.pi / (b_0_6 * alpha_at_top))
print(f"\n  At top quark scale:")
print(f"  alpha_s(m_t) = {alpha_at_top:.6f}")
print(f"  Lambda_eff(m_t) = {Lambda_eff_top:.4f} GeV")
print(f"  m_t / Lambda_eff = {173.0/Lambda_eff_top:.2f}")

# The ratio m_W / Lambda_QCD is the real test
print(f"\n  m_W / Lambda_QCD = {m_W / Lambda_QCD:.1f}")
print(f"  Compare: 4 * mu_latt = 4 * {mu_latt_from_glueball:.1f} = {4*mu_latt_from_glueball:.1f} GeV")
print(f"  m_W / (4 * Lambda_QCD) = {m_W / (4 * Lambda_QCD):.1f}")

# ============================================================================
# VERDICT
# ============================================================================
print("\n" + "=" * 70)
print("VERDICT: Running Coupling and Scale Identification")
print("=" * 70)

print(f"""
  FINDINGS:

  1. The running factor 21.4 = (m_W/m_proton) / (Delta_4D/Delta_3D)
     is NOT reproduced by any simple QCD coupling ratio between
     architecturally motivated scales.

  2. The best coupling ratio match:
     alpha_s(m_proton)/alpha_s(mu) ~ {running_factor:.1f} requires
     mu ~ {mu_solution:.0f} GeV, which is NOT an obvious architectural number.

  3. HOWEVER: the ratio m_W/m_proton = 85.7 mixes two DIFFERENT
     mechanisms (electroweak symmetry breaking vs QCD confinement).
     The architectural ratio 4 should not be expected to equal this.

  4. The pure QCD mass gap (glueball) gives:
     m_glueball / Lambda_QCD = {ratio_glueball:.1f}
     If Delta_3D = 1/24 and a = {a_eisen_fm:.4f} fm:
     m_gap_predicted = {(Delta_3D / a_eisen):.0f} MeV (by construction)

  5. The Eisenstein lattice spacing a = {a_eisen_fm:.4f} fm corresponds
     to beta_equiv ~ {beta_equiv:.1f} on a hypercubic lattice.
     This is in the WEAK COUPLING regime where lattice QCD operates.

  CONCLUSION:
    The scale identification problem is NOT solved by running coupling
    alone. The running factor 21.4 is an artefact of comparing
    masses from different sectors (QCD vs electroweak).

    The correct statement is:
    - Delta_3D = 1/(2h) = 1/24 IN LATTICE UNITS
    - The lattice spacing a = {a_eisen_fm:.4f} fm
    - This gives m_gap = 1710 MeV = m_glueball (by construction)
    - The lattice spacing is NOT derived from architecture alone;
      it requires one physical input (Lambda_QCD or m_glueball)

    The RATIO Delta_4D/Delta_3D = 4 is a pure prediction.
    It predicts that whatever sets the strong force scale also sets
    the weak force scale with a factor of 4 from dimensional crossing.
    This is testable but requires understanding how the electroweak
    Higgs mechanism maps to the 3D->4D threshold crossing.
""")

# Save
result_file = "C:/Users/selin/merkabit_results/yang_mills/running_coupling_results.txt"
with open(result_file, 'w') as f:
    f.write(f"RUNNING COUPLING RESULTS\n")
    f.write(f"Date: {time.strftime('%Y-%m-%d %H:%M:%S')}\n\n")
    f.write(f"Target running factor: {running_factor:.2f}\n")
    f.write(f"mu_arch for exact match: {mu_solution:.2f} GeV\n")
    f.write(f"mu_arch / Lambda_QCD: {mu_solution/Lambda_QCD:.2f}\n")
    f.write(f"Eisenstein a = {a_eisen_fm:.4f} fm\n")
    f.write(f"Equiv beta = {beta_equiv:.2f}\n")
    f.write(f"m_glueball/Lambda_QCD = {ratio_glueball:.2f}\n")

print(f"  Results saved to: {result_file}")
print("=" * 70)
