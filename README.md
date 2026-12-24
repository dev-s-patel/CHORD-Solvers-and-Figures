# SU(3) Casimir–Koide Holonomy & Coupled Skyrme–Dirac Verification Suite

[![Zenodo Concept DOI](https://img.shields.io/badge/Zenodo%20Concept%20DOI-10.5281%2Fzenodo.24842182-blue)](https://doi.org/10.5281/zenodo.24842182)
[![ORCID](https://img.shields.io/badge/ORCID-0009--0003--1557--244X-a6ce39)](https://orcid.org/0009-0003-1557-244X)
[![Python](https://img.shields.io/badge/Python-3.8%2B-3776ab)](#4-quick-reproduction-commands)

Standalone algebraic verification, fourth-order Lobatto IIIA boundary-value solvers (quenched and unquenched Skyrme–Dirac backreaction), root-space PMNS mixing checks, and publication figure pipelines accompanying:

> Dev S. Patel, *Charged Lepton Mass Hierarchy and Neutrino Predictions from $SU(3)$ Casimir--Koide Holonomy*, Zenodo Preprint (2026), [doi:10.5281/zenodo.24842182](https://doi.org/10.5281/zenodo.24842182).

---

## 1. Theoretical & Phenomenological Overview

This repository verifies the complete analytical and numerical pipeline for three-generation lepton mass hierarchies and neutrino mixing within an infrared $SU(3)$ chiral-soliton flavor bundle coupled to teleparallel axial torsion:

- **$\mathbf{1} \oplus \mathbf{8}$ Equipartition & Relative Casimir Holonomy:** Verifies trace-norm equipartition $\mathrm{Tr}(\mathcal{S}_{\mathbf{8}}^2) = \mathrm{Tr}(\mathcal{S}_{\mathbf{1}}^2)$ ($r = 1/\sqrt{2} \implies Q_{\mathrm{Koide}} = 2/3$) and the relative forward–backward cyclic holonomy phase $2\delta_B = C_2(\mathbf{3})/C_2(\mathbf{8}) = 4/9$ ($\delta_B = 2/9\;\mathrm{rad}$).
- **Neutral Weak-Isospin Shift & UV $\Delta L = 2$ Seesaw Anchoring:** Verifies $\det\mathcal{S}(3\pi/4) = 0$ for electrically neutral neutrinos ($q_\nu = 0 \implies \Delta\theta = \pi/12$, $\theta_\nu = 3\pi/4 + 2/9$), predicting Normal Mass Ordering and anchoring $M_\nu/M_0 = 3.0824 \times 10^{-11}$ to $\Lambda_{\mathrm{seesaw}} = 1.02 \times 10^{10}\;\mathrm{GeV}$ (Type-I) or $\Lambda_{\mathrm{UV}} = 56.5\;\mathrm{TeV}$ (double-seesaw, inside the perturbative EFT window $[3.34\;\mathrm{TeV}, 1.91\;\mathrm{PeV}]$).
- **Projected $\mathbb{Z}_3$ Cyclic Tunneling PMNS Matrix:** Verifies the exact $SO(2)$ generator $\hat{G}_{2a} = \frac{1}{\sqrt{2}} Q_\perp(P - P^T)Q_\perp$ on $\mathrm{span}\{|2\rangle, |a\rangle\}$ and $\exp(-\frac{\pi}{12}\hat{G}_{2a})$, reproducing $\mathrm{TM}_1$ ($|U_{e1}|^2 = 2/3$), exact $\mu\text{--}\tau$ reflection ($\sin^2\theta_{23} = 0.500$, $\delta_{\mathrm{CP}} = 270^\circ$), $\sin^2\theta_{13} = (2-\sqrt{3})/12$, $\sin^2\theta_{12} = (17+8\sqrt{3})/97$, and $J_{\mathrm{CP}} = -\sqrt{6}/72$.
- **Quenched & Unquenched Skyrme–Dirac BVP:** Solves the coupled radial ODEs via `scipy.integrate.solve_bvp`, verifying Derrick virial balance, generalized unquenched virial identity $\mathcal{V}_{\mathrm{gen}} = I_2 / (I_4 + 2\alpha_{\mathrm{br}}E_{\mathrm{kin,D}}) \approx 1$, and $96.87\%\text{--}98.98\%$ soliton–spinor core co-localization.

---

## 2. Repository Directory Structure

```text
CHORD-Solvers-and-Figures/
|-- run_chord_verification.py
|-- CHORD_Core_Colocalization.png
|-- CHORD_Flavor_Predictions.png
`-- README.md
```

---

## 3. Verified Numerical Benchmarks

| Sector / Observable | Verified Output | Reference / Benchmark |
| :--- | :---: | :---: |
| Charged-lepton $m_\mu$ ($\theta_\ell = \frac{2\pi}{3} + \frac{2}{9}$) | `105.6594 MeV` | `105.6584 MeV` (`0.0010%` err) |
| Charged-lepton $m_\tau$ ($\theta_\ell = \frac{2\pi}{3} + \frac{2}{9}$) | `1776.98 MeV` | `1776.86 ± 0.12 MeV` (`+1.04σ`) |
| Neutrino splitting ratio $R_\nu = \Delta m_{31}^2 / \Delta m_{21}^2$ | `32.43` (NO) | `33.89 ± 0.85` (NuFIT 5.3) |
| Neutrino masses $(m_1, m_2, m_3)$ | `(0.3709, 8.6219, 49.0530) meV` | $\sum m_\nu = 58.05\;\mathrm{meV}$ |
| PMNS $(\sin^2\theta_{13},\, \sin^2\theta_{12},\, \sin^2\theta_{23})$ | `(0.022329, 0.318107, 0.500000)` | $J_{\mathrm{CP}} = -0.034021$ |
| Beta-decay $(m_\beta,\; m_{\beta\beta})$ | `8.7715 meV`, `[1.3389, 4.0240] meV` | Normal Ordering |
| UV $\Delta L = 2$ scales $(\Lambda_{\mathrm{UV}},\; \Lambda_{\mathrm{seesaw}})$ | `56.5 TeV`, `1.02e+10 GeV` | $M_\nu/M_0 = 3.0824 \times 10^{-11}$ |
| Quenched BVP ($\xi \in [10^{-4}, 25]$, $\tilde{M}=1.2$) | `E/M = +0.262714`, `I2/I4 = 0.99912` | Core Overlap `98.98%` |
| Unquenched BVP ($\alpha_{\mathrm{br}}=1.0$, $\tilde{M}=1.2$) | `E/M = +0.12512`, `GenVirial = 0.99800` | Core Overlap `98.62%` |
| Unquenched BVP ($e_S=5.45$, $\tilde{M}=1.2$) | `E/M = -0.02013`, `GenVirial = 0.99672` | Core Overlap `96.87%` |

---

## 4. Quick Reproduction Commands

Requires Python 3 with `numpy`, `scipy`, and `matplotlib`:

```bash
python3 run_chord_verification.py
```

Executing the script asserts all algebraic identities ($\mathbf{1}\oplus\mathbf{8}$ equipartition, $Q_{\mathrm{Koide}} = 2/3$, $\det\mathcal{S}(3\pi/4) = 0$, projected $\hat{G}_{2a}$ rotation, and radical PMNS formulas), runs both quenched and unquenched Skyrme–Dirac BVP solvers, prints the full benchmark summary, and regenerates `CHORD_Core_Colocalization.png` and `CHORD_Flavor_Predictions.png`.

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