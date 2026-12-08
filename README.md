# Charged Lepton Mass Hierarchy and Neutrino Predictions from $SU(3)$ Casimir–Koide Holonomy (CHORD) — Numerical Verification Suite

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.24842183.svg)](https://doi.org/10.5281/zenodo.24842183)
[![License: MIT](https://img.shields.io/badge/License-MIT-yellow.svg)](https://opensource.org/licenses/MIT)
[![Python 3.8+](https://img.shields.io/badge/python-3.8+-blue.svg)](https://www.python.org/downloads/)

Official computational verification script and figure generator for the preprint:

> **Charged Lepton Mass Hierarchy and Neutrino Predictions from $SU(3)$ Casimir–Koide Holonomy**
> Author: Dev S. Patel (Version 1.0, December 2026)
> DOI: [10.5281/zenodo.24842183](https://doi.org/10.5281/zenodo.24842183)

## Overview & Key Physical Results

This repository packages the standalone verification script from Appendix A of `main_5.tex`. It checks the charged-lepton spectrum, neutrino mass-splitting and beta-decay numbers, and both quenched and unquenched $Q = 1$ Skyrme–Dirac radial boundary-value problems (BVPs):

- **Charged leptons ($\theta_\ell = 2\pi/3 + 2/9$, $M_0 = 313.8592\ \mathrm{MeV}$ fixed to $m_e$):** $m_\mu = 105.6594\ \mathrm{MeV}$ ($0.0010\%$ error vs. PDG) and $m_\tau = 1776.98\ \mathrm{MeV}$ ($0.0070\%$, $1.04\sigma$ from $1776.86 \pm 0.12\ \mathrm{MeV}$).
- **Quenched BVP ($\alpha_{\mathrm{br}} = 0$, $\tilde{M} = 1.2$):** Derrick ratio $I_2 / I_4 = 0.99912$ (`solve_bvp`, `tol=1e-8`), bound state $\tilde{E} / \tilde{M} = 0.262716$, and Bhattacharyya core overlap $98.98\%$ ($95.2\%\text{--}99.0\%$ across $\tilde{M} \in [0.8, 2.0]$).
- **Unquenched 4-ODE BVP ($\alpha_{\mathrm{br}} > 0$, $\tilde{M} = 1.2$):** Generalized virial ratio $\mathcal{V}_{\mathrm{gen}} = I_2 / (I_4 + 2\alpha_{\mathrm{br}} E_{\mathrm{kin,D}}) = 0.99800$ at $\alpha_{\mathrm{br}} = 1.0$ ($98.62\%$ overlap) and $0.99672$ at $e_S = 5.45$, $\alpha_{\mathrm{br}} = 2.364$ ($\tilde{E} / \tilde{M} = -0.02013$, $96.87\%$ overlap).
- **Neutrino spectrum ($\theta_\nu = 3\pi/4 + 2/9$, $M_\nu = 9.6743\ \mathrm{meV}$ fixed to $\Delta m_{21}^2$):** Normal Ordering, $R_\nu = \Delta m_{31}^2 / \Delta m_{21}^2 = 32.43$ (NuFIT 5.3: $33.89 \pm 0.85$), $(m_1, m_2, m_3) = (0.371, 8.622, 49.053)\ \mathrm{meV}$, $\sum m_\nu = 58.05\ \mathrm{meV}$, and $\Delta m_{31}^2 = 2.406 \times 10^{-3}\ \mathrm{eV}^2$.
- **PMNS & decay observables ($\mathrm{TM}_1$ + $|U_{\mu i}| = |U_{\tau i}|$ + $\sin^2\theta_{13} = 1/45$):** $\sin^2\theta_{12} = 7/22 \approx 0.3182$, $\sin^2\theta_{23} = 0.500$, $\delta_{\mathrm{CP}} = 270^\circ$, $J_{\mathrm{CP}} = -0.03395$, $m_\beta = 8.757\ \mathrm{meV}$, and $m_{\beta\beta} \in [1.345, 4.020]\ \mathrm{meV}$ (assuming a $\Delta L = 2$ completion; $0$ for pure Dirac).

## Scope & Assumptions

- **Undetermined in this infrared EFT:** dynamical origin of $r = 1/\sqrt{2}$, first-principles derivation of $\kappa = 1$, UV origin of $M_\nu / M_0 = 3.082 \times 10^{-11}$, and an explicit operator generating $U_{\mathrm{PMNS}}$ (plus a $\Delta L = 2$ completion if $m_{\beta\beta} \neq 0$).
- **Phenomenological inputs / sign choices:** the $+\pi/4$ vacuum branch, $\delta_{\mathrm{CP}} = 270^\circ$, $\sin^2\theta_{13} = 1/45$, and matching classical soliton rest energies to QED-dressed pole masses.

## Terminal Execution Commands

### 0. Clone and Install Dependencies

```bash
git clone https://github.com/dev-s-patel/<REPO_NAME>.git
cd <REPO_NAME>
pip install -r requirements.txt
```

### 1. Appendix A: Spectrum, BVP & Figure Script

```bash
python chord_verify.py
```

- **Script:** `chord_verify.py` (extracted from Listing 1 in Appendix A of `main_5.tex`).
- **Function:** Evaluates Tables 1–3, integrates the quenched Skyrme–Dirac system on $\xi \in [10^{-4}, 25]$ (`tol=1e-8`) and the coupled unquenched 4-ODE + normalization system on $\xi \in [10^{-3}, 18]$ (`tol=1e-7`, `max_nodes=25000`), and scans $\tilde{M} \in [0.8, 2.0]$ at $\alpha_{\mathrm{br}} = 1.0$.
- **Outputs:** Prints all summary numbers to stdout and writes `CHORD_Core_Colocalization.png` (Fig. 1) and `CHORD_Flavor_Predictions.png` (Fig. 2) at `300 dpi`.

## Requirements

- Python $\ge 3.8$
- `numpy >= 1.24.0`
- `scipy >= 1.10.0`
- `matplotlib >= 3.7.0`

Install all dependencies via `pip`:

```bash
pip install numpy scipy matplotlib
```

## Citation

If you use or verify this script in your research, please cite the Zenodo preprint:

```bibtex
@article{patel2026chord,
  title   = {Charged Lepton Mass Hierarchy and Neutrino Predictions from SU(3) Casimir--Koide Holonomy},
  author  = {Patel, Dev S.},
  year    = {2026},
  month   = {dec},
  doi     = {10.5281/zenodo.24842183},
  url     = {https://doi.org/10.5281/zenodo.24842183}
}
```

## License

This project is open-source and distributed under the [MIT License](LICENSE).