# Charged Lepton Mass Hierarchy and Neutrino Predictions from SU(3) Casimir–Koide Holonomy (CHORD) — Numerical Verification Suite

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.24842183.svg)](https://doi.org/10.5281/zenodo.24842183)
[![License: MIT](https://img.shields.io/badge/License-MIT-yellow.svg)](https://opensource.org/licenses/MIT)
[![Python 3.8+](https://img.shields.io/badge/python-3.8+-blue.svg)](https://www.python.org/downloads/)

Official computational verification script and figure generator for the preprint:

> **Charged Lepton Mass Hierarchy and Neutrino Predictions from SU(3) Casimir–Koide Holonomy**  
> Author: **Dev S. Patel** (Version 2.0, December 2026)  
> DOI: [10.5281/zenodo.24842183](https://doi.org/10.5281/zenodo.24842183)

---

## Overview & Key Physical Results

This repository packages the standalone verification script from Appendix A of the manuscript. It checks the charged-lepton spectrum, neutrino mass-splitting and beta-decay numbers, root-space PMNS mixing derivation, and both quenched and unquenched *Q* = 1 Skyrme–Dirac radial boundary-value problems (BVPs):

* **Charged leptons (`θ_ℓ = 2π/3 + 2/9`, `M₀ = 313.8592 MeV` fixed to `m_e`):**
  * `m_e = 0.510999 MeV` (input)
  * `m_μ = 105.6594 MeV` (`0.0010%` error vs. PDG `105.6584 MeV`)
  * `m_τ = 1776.98 MeV` (`0.0070%` / `1.04σ` from PDG `1776.86 ± 0.12 MeV`)
* **Quenched BVP (`α_br = 0`, `M̃ = 1.2`):**
  * Derrick virial ratio `I₂ / I₄ = 0.99912`, topological charge `Q = 1.00000`, bound `K = 0` Dirac state `Ẽ / M̃ = 0.262716`, and Bhattacharyya core overlap `98.98%` (`95.2%–99.0%` across `M̃ ∈ [0.8, 2.0]`).
* **Unquenched 4-ODE coupled BVP (`α_br > 0`, `M̃ = 1.2`):**
  * Solves the backreacted `(F, F', g, f, N)` system with cumulative normalization `N'(ξ) = ξ²(g² + f²)` on `ξ ∈ [10⁻³, 18]` (`tol = 10⁻⁷`), verifying the generalized Derrick virial identity `V_gen = I₂ / (I₄ + 2 α_br E_kin,D) = 0.99800` at `α_br = 1.0` (`Ẽ / M̃ = +0.12512`, overlap `98.62%`) and `V_gen = 0.99672` at canonical `e_S = 5.45` (`α_br = 2.364`, `Ẽ / M̃ = −0.02013`, overlap `96.87%`), and scans `M̃ ∈ [0.8, 2.0]` at `α_br = 1.0` (`V_gen ∈ [0.99793, 0.99806]`, overlap `93.88%–99.05%`).
* **Neutrino mass spectrum (`θ_ν = 3π/4 + 2/9`, Normal Mass Ordering):**
  * Splitting ratio `R_ν = Δm₃₁² / Δm₂₁² = 32.43` (NuFIT 5.3: `33.89 ± 0.85`), individual masses `(m₁, m₂, m₃) = (0.371, 8.622, 49.053) meV`, cosmological sum `∑ m_ν = 58.05 meV` (`0.05805 eV`), and `Δm₃₁² = 2.406 × 10⁻³ eV²`.
* **Root-space PMNS mixing & decay observables (Proposition 7.2 — zero external numerical mixing inputs):**
  * Derived from discrete Fourier `μ–τ` reflection (`F₃ P_μτ = F₃*`), Cartan root inner-product geometry (`J₃ − 2 G_roots`), `A₂` Dynkin folding (`Σ_fold`), and rotating the `(|2⟩, |a⟩)` plane by `−Δθ = −π/12`:
  * Exact `TM₁` (`|U_e1|² = 2/3`), exact `μ–τ` reflection (`|U_μi| = |U_τi|`, `sin²θ₂₃ = 0.500`), maximal CP violation (`δ_CP = 270°`, `J_CP = −√6/72 ≈ −0.034021`), `sin²θ₁₃ = (2 − √3)/12 ≈ 0.022329` (`8.594°`), and `sin²θ₁₂ = (17 + 8√3)/97 ≈ 0.318107` (`34.334°`).
  * Kinematic beta-decay mass `m_β = 8.7715 meV` and Majorana neutrinoless double-beta decay range `m_ββ ∈ [1.3389, 4.0240] meV` (assuming a `ΔL = 2` completion; `0` for pure Dirac).
* **Outputs:** Prints all summary numbers to stdout and writes `CHORD_Core_Colocalization.png` (Fig. 1) and `CHORD_Flavor_Predictions.png` (Fig. 2) at `300 dpi`.

---

## Scope & Assumptions

* **Open in this infrared EFT:** dynamical origin of singlet–doublet equipartition (`r = 1/√2`), first-principles derivation of `κ = 1`, ultraviolet origin of `M_ν / M₀ = 3.082 × 10⁻¹¹`, and a unified dynamical root-tunneling Hamiltonian deriving the `−Δθ = −π/12` rotation angle in the `(|2⟩, |a⟩)` plane (together with a `ΔL = 2` completion if `m_ββ ≠ 0`).
* **Phenomenological inputs / sign choices:** the `+π/4` vacuum branch selection and pole-scale matching of classical soliton rest energies to QED-dressed pole masses, with no external numerical mixing ansatz introduced.

---

## Terminal Execution Commands

### 0. Clone and Install Dependencies

    git clone https://github.com/dev-s-patel/CHORD-Solvers-and-Figures.git
    cd CHORD-Solvers-and-Figures
    pip install -r requirements.txt

### 1. Run the Verification & Figure-Generation Script

    python run_chord_verification.py

*(Replace `run_chord_verification.py` with the `.py` script filename in the repository root if named differently.)*

---

## Requirements

* Python ≥ 3.8
* `numpy >= 1.24.0`
* `scipy >= 1.10.0`
* `matplotlib >= 3.7.0`

Install all dependencies via `pip`:

    pip install numpy scipy matplotlib

---

## Citation

If you use or verify this script in your research, please cite the Zenodo preprint:

    @article{patel2026chord,
      title   = {Charged Lepton Mass Hierarchy and Neutrino Predictions from SU(3) Casimir--Koide Holonomy},
      author  = {Patel, Dev S.},
      year    = {2026},
      month   = {dec},
      doi     = {10.5281/zenodo.24842183},
      url     = {https://doi.org/10.5281/zenodo.24842183}
    }

---

## License

This project is open-source and distributed under the [MIT License](LICENSE).