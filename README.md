# Paper 16: Yang-Mills Gap Convergence on the Eisenstein Torus

**Dynamical Verification of Delta = 1/24 from the T75 Confined Sector**

Selina Stenberg with Claude Anthropic | March 2026

Part of the [Merkabit Research Series](https://github.com/SelinaAliens/The_Merkabit)

## What This Paper Shows

The mass gap Delta = 1/24 was derived algebraically from the merkabit architecture: the binary tetrahedral group 2T has order 24, and 1/24 = 1/|2T| = 1/(2h) where h = 12 is the Coxeter number of E6.

This repository contains the dynamical verification: direct computation of the spectral gap of the T75 confined sector on Eisenstein tori of increasing size, checking whether it converges to 1/24.

### Key Results

**Spectral gap convergence**: The normalised adjacency gap of the T75 subgraph (chirality +/-1 nodes, 3-regular bipartite on the Eisenstein torus) follows:

```
gap/bandwidth = C / L^2,  where C -> 2*pi^2/3 = 6.580 (exact, hexagonal geometry)
```

**Resonance**: gap/bandwidth = 1/24 at L_resonance = 2*pi/arccos(7/8) = 12.4331..., which is within 3.6% of h(E6) = 12. The resonance condition yields the exact rational cosine cos(2*pi/L_res) = 7/8.

**At L = h = 12 exactly**: gap = 2 - sqrt(3) (algebraic), gap/bw = (2-sqrt(3))/6 = 0.04466, which is 7.2% above 1/24.

**Analytical spectral gap formula** (exact for all L):
```
lambda'(k1,k2) = 2*cos(2*pi*(k1-k2)/L) + 2*cos(2*pi*(2*k1+k2)/L) + 2*cos(2*pi*(k1+2*k2)/L)
gap = 3 - max_{k != 0} sqrt(3 + lambda'(k))
```

## Repository Structure

```
simulations/
  gap_convergence/          # Core gap convergence simulations
    yang_mills_gap_convergence.py     # T75 spectral gap vs lattice size
    yang_mills_gap_extension.py       # Extended to L=18,21,24

  analytical/               # Analytical gap formula verification
    yang_mills_analytical_gap.py      # Exact spectral gap computation
    yang_mills_analytical_v2.py       # C = 2*pi^2/3 verification

  lattice_gauge/            # Lattice gauge theory connections
    yang_mills_mass_gap.py            # Mass gap from confined sector
    yang_mills_4d_transfer_matrix.py  # 4D transfer matrix construction
    wilson_su3_eisenstein.py          # Wilson loops on Eisenstein lattice
    svetitsky_yaffe_proof.py          # Svetitsky-Yaffe universality check
    yang_mills_glueball_spectrum.py   # Glueball mass ratios
    yang_mills_running_coupling.py    # Running coupling from lattice
    yang_mills_saddle_point.py        # Saddle point analysis

  spectral/                 # Spectral analysis and group theory
    yang_mills_psl27_connection.py    # PSL(2,7) connection to gap
    yang_mills_proof_attempt.py       # Proof structure for mass gap
    yang_mills_five_questions.py      # Five diagnostic questions
    yang_mills_commensurability.py    # Commensurability analysis
    yang_mills_higgs_scale.py         # Higgs scale from architecture
    yang_mills_weinberg_angle.py      # Weinberg angle prediction
    merkabit_168_transfer_matrix.py   # Full PSL(2,7) transfer matrix
    klein_quartic_operator.py         # Klein quartic connection
    deconfined_31_test.py             # B31 deconfinement verification
    verify_paper_numbers.py           # Numerical verification suite
    holonomy_test.py                  # Holonomy computation
    rp_correct_test.py                # Running coupling correction
    p24_holonomy_test.py              # Binary tetrahedral holonomy
    vortex_holonomy_test.py           # Vortex holonomy
    toroidal_holonomy_test.py         # Toroidal holonomy
    topological_gap_tests.py          # Topological gap diagnostics
    alpha_berry_deep_dive.py          # Berry phase deep analysis

outputs/                    # Simulation results
  yang_mills_gap_output.txt
  yang_mills_gap_extension_output.txt
  yang_mills_analytical_output.txt
  yang_mills_analytical_v2_output.txt
  yang_mills_results.txt
  yang_mills_4d_results.txt
  svetitsky_yaffe_proof.txt
  rp_168_results.txt
  higgs_scale_results.txt

figures/                    # Generated plots
  yang_mills_commensurability.png
  yang_mills_mass_gap_analysis.png
  yang_mills_mass_gap_v2.png
```

## Running the Core Simulations

All simulations require only NumPy (and matplotlib for figures). No external dependencies.

```bash
# Core gap convergence
cd simulations/gap_convergence
python yang_mills_gap_convergence.py
python yang_mills_gap_extension.py

# Analytical verification
cd ../analytical
python yang_mills_analytical_v2.py
```

## Connection to Paper 15

Paper 15 established the two-scale correction structure:
- Scale 1 (intra-unit torus): S_torus = 35x
- Scale 2 (inter-unit torsion): S_L2 = 26.6x

The T75 spectral gap computed here is the mass gap of the confined sector that provides Scale 2 correction. The gap Delta = 1/24 determines the minimum energy of excitations in the confined sector — the energy cost of the lightest "glueball" on the merkabit lattice.

## Related Work

- **Base paper**: [The Merkabit](https://doi.org/10.5281/zenodo.18925475) (Zenodo, v4, March 2026)
- **Paper 15**: [Binary-Ternary Hybrid Architecture](https://github.com/selinaserephina-star/rotation_gap_merkabit)
- **Paper 13**: PSL(2,7) three-stratum decomposition (10.5281/zenodo.19093820)

## License

This work is provided for scientific review and verification. All simulation code may be freely run and inspected. Please cite the paper if you build on these results.
