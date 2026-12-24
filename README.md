# SU(3) Casimir–Koide Holonomy & Coupled Skyrme–Dirac Verification Suite

[![Zenodo Concept DOI](https://img.shields.io/badge/Zenodo%20Concept%20DOI-10.5281%2Fzenodo.24842182-blue)](https://doi.org/10.5281/zenodo.24842182)
[![ORCID](https://img.shields.io/badge/ORCID-0009--0003--1557--244X-a6ce39)](https://orcid.org/0009-0003-1557-244X)
[![Python](https://img.shields.io/badge/Python-3.8%2B-3776ab)](#4-quick-reproduction-commands)

Standalone algebraic verification, fourth-order Lobatto IIIA boundary-value solvers (quenched and unquenched Skyrme–Dirac backreaction), root-space PMNS mixing checks, and publication figure pipelines accompanying:

> Dev S. Patel, *Charged Lepton Mass Hierarchy and Neutrino Predictions from SU(3) Casimir–Koide Holonomy*, Zenodo Preprint (2026), [doi:10.5281/zenodo.24842182](https://doi.org/10.5281/zenodo.24842182).

---

## 1. Theoretical & Phenomenological Overview

This repository verifies the complete analytical and numerical pipeline for three-generation lepton mass hierarchies and neutrino mixing within an infrared SU(3) chiral-soliton flavor bundle coupled to teleparallel axial torsion:

- **1 ⊕ 8 Equipartition & Relative Casimir Holonomy:** Verifies trace-norm equipartition Tr(S_8²) = Tr(S_1²) (r = 1/√2 ⇒ Q_Koide = 2/3) and the relative forward–backward cyclic holonomy phase 2δ_B = C_2(3) / C_2(8) = 4/9 (δ_B = 2/9 rad).
- **Neutral Weak-Isospin Shift & UV ΔL = 2 Seesaw Anchoring:** Verifies det S(3π/4) = 0 for electrically neutral neutrinos (q_ν = 0 ⇒ Δθ = π/12, θ_ν = 3π/4 + 2/9), predicting Normal Mass Ordering and anchoring M_ν / M_0 = 3.0824 × 10⁻¹¹ to Λ_seesaw = 1.02 × 10¹⁰ GeV (Type-I) or Λ_UV = 56.5 TeV (double-seesaw, inside the perturbative EFT window [3.34 TeV, 1.91 PeV]).
- **Projected Z_3 Cyclic Tunneling PMNS Matrix:** Verifies the exact SO(2) generator G_2a = (1/√2) Q_⊥ (P − P^T) Q_⊥ on span{|2⟩, |a⟩} and exp(−(π/12) G_2a), reproducing TM_1 (|U_e1|² = 2/3), exact μ–τ reflection (sin²θ_23 = 0.500, δ_CP = 270°), sin²θ_13 = (2 − √3)/12, sin²θ_12 = (17 + 8√3)/97, and J_CP = −√6/72.
- **Quenched & Unquenched Skyrme–Dirac BVP:** Solves the coupled radial ODEs via `scipy.integrate.solve_bvp`, verifying Derrick virial balance, the generalized unquenched virial identity V_gen = I_2 / (I_4 + 2α_br E_kin,D) ≈ 1, and 96.87%–98.98% soliton–spinor core co-localization.

---

## 2. Repository Directory Structure

```text
CHORD-Solvers-and-Figures/
|-- README.md
`-- verification and figure-generation script/
    |-- run_chord_verification.py
    |-- CHORD_Core_Colocalization.png
    `-- CHORD_Flavor_Predictions.png
```

---

## 3. Verified Numerical Benchmarks

| Sector / Observable | Verified Output | Reference / Benchmark |
| :--- | :---: | :---: |
| Charged-lepton m_μ (θ_ℓ = 2π/3 + 2/9) | `105.6594 MeV` | `105.6584 MeV` (`0.0010%` err) |
| Charged-lepton m_τ (θ_ℓ = 2π/3 + 2/9) | `1776.98 MeV` | `1776.86 ± 0.12 MeV` (`+1.04σ`) |
| Neutrino splitting ratio R_ν = Δm₃₁² / Δm₂₁² | `32.43` (NO) | `33.89 ± 0.85` (NuFIT 5.3) |
| Neutrino masses (m₁, m₂, m₃) | `(0.3709, 8.6219, 49.0530) meV` | Σ m_ν = `58.05 meV` |
| PMNS (sin²θ₁₃, sin²θ₁₂, sin²θ₂₃) | `(0.022329, 0.318107, 0.500000)` | J_CP = `-0.034021` |
| Beta-decay (m_β, m_ββ) | `8.7715 meV`, `[1.3389, 4.0240] meV` | Normal Ordering |
| UV ΔL = 2 scales (Λ_UV, Λ_seesaw) | `56.5 TeV`, `1.02e+10 GeV` | M_ν / M_0 = `3.0824e-11` |
| Quenched BVP (ξ ∈ [10⁻⁴, 25], M̃ = 1.2) | `E/M = +0.262714`, `I2/I4 = 0.99912` | Core Overlap `98.98%` |
| Unquenched BVP (α_br = 1.0, M̃ = 1.2) | `E/M = +0.12512`, `GenVirial = 0.99800` | Core Overlap `98.62%` |
| Unquenched BVP (e_S = 5.45, M̃ = 1.2) | `E/M = -0.02013`, `GenVirial = 0.99672` | Core Overlap `96.87%` |

---

## 4. Quick Reproduction Commands

Requires Python 3 with `numpy`, `scipy`, and `matplotlib`:

```bash
python3 "verification and figure-generation script/run_chord_verification.py"
```

Executing the script asserts all algebraic identities (1 ⊕ 8 equipartition, Q_Koide = 2/3, det S(3π/4) = 0, projected G_2a rotation, and radical PMNS formulas), runs both quenched and unquenched Skyrme–Dirac BVP solvers, prints the full benchmark summary, and regenerates `CHORD_Core_Colocalization.png` and `CHORD_Flavor_Predictions.png`.

---

## 5. Citation

```bibtex
@misc{patel2026chord,
  author    = {Patel, Dev S.},
  title     = {{Charged Lepton Mass Hierarchy and Neutrino Predictions from SU(3) Casimir--Koide Holonomy}},
  year      = {2026},
  month     = {dec},
  publisher = {Zenodo},
  doi       = {10.5281/zenodo.24842182},
  url       = {[https://doi.org/10.5281/zenodo.24842182](https://doi.org/10.5281/zenodo.24842182)}
}
```