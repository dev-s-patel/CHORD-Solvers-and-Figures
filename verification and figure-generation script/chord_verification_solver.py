import numpy as np
from scipy.integrate import solve_bvp
import matplotlib.pyplot as plt

trapz = getattr(np, "trapezoid", getattr(np, "trapz", None))

# ==============================================================================
# 1. CHARGED LEPTON CASIMIR-KOIDE SPECTRUM (delta_B = C2(3)/(2*C2(8)) = 2/9)
# ==============================================================================
m_e_exp = 0.51099895
m_mu_exp = 105.6583755
m_tau_exp = 1776.86

dB = 2.0 / 9.0
theta_ell = 2.0 * np.pi / 3.0 + dB
s_ell = np.array([1.0 + np.sqrt(2.0) * np.cos(theta_ell + 2.0 * np.pi * n / 3.0) for n in range(3)])
M0 = m_e_exp / (s_ell[0] ** 2)
m_ell_pred = M0 * (s_ell ** 2)

print("=== 1. CHARGED LEPTONS (theta_ell = 2*pi/3 + 2/9) ===")
print(f"M0  = {M0:.4f} MeV")
print(f"e   = {m_ell_pred[0]:.6f} MeV (input)")
print(f"mu  = {m_ell_pred[1]:.4f} MeV (PDG: {m_mu_exp:.4f} MeV, err: {abs(m_ell_pred[1]-m_mu_exp)/m_mu_exp*100:.4f}%)")
print(f"tau = {m_ell_pred[2]:.2f} MeV (PDG: {m_tau_exp:.2f} MeV, err: {abs(m_ell_pred[2]-m_tau_exp)/m_tau_exp*100:.4f}%)")

# ==============================================================================
# 2. NEUTRINO PREDICTIONS (theta_nu = theta_ell + pi/12 = 3*pi/4 + 2/9)
# ==============================================================================
dm21_exp = 7.42e-5  # eV^2
theta_nu = 3.0 * np.pi / 4.0 + dB
s_nu_raw = np.array([1.0 + np.sqrt(2.0) * np.cos(theta_nu + 2.0 * np.pi * n / 3.0) for n in range(3)])
idx = np.argsort(s_nu_raw ** 2)
s_nu = s_nu_raw[idx]

R_nu = (s_nu[2] ** 4 - s_nu[0] ** 4) / (s_nu[1] ** 4 - s_nu[0] ** 4)
M_nu = np.sqrt(dm21_exp / (s_nu[1] ** 4 - s_nu[0] ** 4))
m_nu = M_nu * (s_nu ** 2)
dm31_pred = m_nu[2] ** 2 - m_nu[0] ** 2

# Root-space PMNS derivation from Delta_theta = pi/12 in the (|2>, |a>) plane
omega = np.exp(2j * np.pi / 3.0)
F3 = np.array([
    [1.0, 1.0, 1.0],
    [1.0, omega, omega ** 2],
    [1.0, omega ** 2, omega],
], dtype=complex) / np.sqrt(3.0)

v_s = np.array([1.0, 1.0, 0.0]) / np.sqrt(2.0)
v_2 = np.array([0.0, 0.0, 1.0])
v_a = np.array([1.0, -1.0, 0.0]) / np.sqrt(2.0)

d_theta = np.pi / 12.0
v1 = v_s
v2 = np.cos(d_theta) * v_2 - np.sin(d_theta) * v_a
v3 = np.sin(d_theta) * v_2 + np.cos(d_theta) * v_a
V_root = np.column_stack([v1, v2, v3])

P_lep = np.diag([1.0, np.exp(-1j * np.pi / 3.0), np.exp(1j * np.pi / 3.0)])
U_pmns = P_lep.conj().T @ F3.conj().T @ V_root
assert np.allclose(U_pmns.conj().T @ U_pmns, np.eye(3), atol=1e-12)
assert np.allclose(np.abs(U_pmns[1, :]), np.abs(U_pmns[2, :]), atol=1e-12)

U2 = np.abs(U_pmns) ** 2
Ue1_sq, Ue2_sq, Ue3_sq = U2[0, 0], U2[0, 1], U2[0, 2]
s13_sq = Ue3_sq
s12_sq = Ue2_sq / (1.0 - s13_sq)
s23_sq = U2[1, 2] / (1.0 - s13_sq)
J_cp = np.imag(U_pmns[0, 0] * U_pmns[1, 1] * np.conj(U_pmns[0, 1]) * np.conj(U_pmns[1, 0]))

m_beta = np.sqrt(Ue1_sq * m_nu[0] ** 2 + Ue2_sq * m_nu[1] ** 2 + Ue3_sq * m_nu[2] ** 2)
m_bb_min = max(0.0, Ue2_sq * m_nu[1] - Ue1_sq * m_nu[0] - Ue3_sq * m_nu[2])
m_bb_max = Ue1_sq * m_nu[0] + Ue2_sq * m_nu[1] + Ue3_sq * m_nu[2]

print("\n=== 2. NEUTRINO PREDICTIONS (NORMAL ORDERING & ROOT-SPACE PMNS) ===")
print(f"R_nu      = dm31^2 / dm21^2 = {R_nu:.2f} (NuFIT 5.3: 33.89)")
print(f"m1        = {m_nu[0]*1e3:.4f} meV, m2 = {m_nu[1]*1e3:.4f} meV, m3 = {m_nu[2]*1e3:.4f} meV")
print(f"Sum(m_nu) = {np.sum(m_nu)*1e3:.2f} meV ({np.sum(m_nu):.5f} eV)")
print(f"dm31^2    = {dm31_pred:.4e} eV^2")
print(f"s13^2     = {s13_sq:.6f} | s12^2 = {s12_sq:.6f} | s23^2 = {s23_sq:.6f} | J_CP = {J_cp:.6f}")
print(f"m_beta    = {m_beta*1e3:.4f} meV | m_bb range = [{m_bb_min*1e3:.4f}, {m_bb_max*1e3:.4f}] meV")

# ==============================================================================
# 3. QUENCHED Q=1 SKYRME-DIRAC RADIAL BVP (CORE CO-LOCALIZATION)
# ==============================================================================
def skyrme_ode(xi, y):
    F, Fp = y
    sinF, sin2F = np.sin(F), np.sin(2.0 * F)
    Fpp = (-2.0 * xi * Fp - sin2F * (Fp ** 2 - 1.0 - sinF ** 2 / xi ** 2)) / (xi ** 2 + 2.0 * sinF ** 2)
    return np.vstack((Fp, Fpp))

def skyrme_bc(ya, yb):
    return np.array([ya[0] - 1e-4 * ya[1] - np.pi, yb[0]])

xi_grid = np.linspace(1e-4, 25.0, 500)
F_guess = 2.0 * np.arctan(1.5 / xi_grid ** 2)
sol_F = solve_bvp(skyrme_ode, skyrme_bc, xi_grid, np.vstack((F_guess, np.gradient(F_guess, xi_grid))), tol=1e-8)

xi_fine = np.linspace(1e-4, 15.0, 4000)
F_val, Fp_val = sol_F.sol(xi_fine)
I2 = trapz(xi_fine ** 2 * Fp_val ** 2 + 2.0 * np.sin(F_val) ** 2, xi_fine)
I4 = trapz(2.0 * np.sin(F_val) ** 2 * Fp_val ** 2 + np.sin(F_val) ** 4 / xi_fine ** 2, xi_fine)
rho_sol = (xi_fine ** 2 * Fp_val ** 2 + 2.0 * np.sin(F_val) ** 2) + (2.0 * np.sin(F_val) ** 2 * Fp_val ** 2 + np.sin(F_val) ** 4 / xi_fine ** 2)
rho_sol /= trapz(rho_sol, xi_fine)

M_scan = np.linspace(0.7, 2.5, 19)
overlaps = []
rho_spin_12 = None
E_over_M_12 = None

for M_tilde in M_scan:
    def spinor_ode(xi, y, p):
        g, f = y
        E_tilde = p[0]
        F, _ = sol_F.sol(xi)
        gp = -M_tilde * np.sin(F) * g + (E_tilde + M_tilde * np.cos(F)) * f
        fp = -(2.0 / xi) * f + M_tilde * np.sin(F) * f - (E_tilde - M_tilde * np.cos(F)) * g
        return np.vstack((gp, fp))

    def spinor_bc(ya, yb, p):
        E_tilde = p[0]
        kappa = np.sqrt(max(M_tilde ** 2 - E_tilde ** 2, 1e-10))
        return np.array([
            ya[0] - 1.0,
            ya[1] + (1.0 / 3.0) * (E_tilde + M_tilde) * 1e-4 * ya[0],
            yb[1] + ((M_tilde - E_tilde) / kappa) * yb[0],
        ])

    sol_psi = solve_bvp(
        spinor_ode, spinor_bc, xi_grid,
        np.vstack((np.exp(-0.8 * xi_grid), -0.4 * xi_grid * np.exp(-0.8 * xi_grid))),
        p=[0.25 * M_tilde], tol=1e-8
    )
    g_v, f_v = sol_psi.sol(xi_fine)
    norm = trapz(xi_fine ** 2 * (g_v ** 2 + f_v ** 2), xi_fine)
    g_v, f_v = g_v / np.sqrt(norm), f_v / np.sqrt(norm)
    r_sp = xi_fine ** 2 * (g_v ** 2 + f_v ** 2)
    ov = trapz(np.sqrt(rho_sol * r_sp), xi_fine)
    overlaps.append(ov)
    if np.isclose(M_tilde, 1.2):
        E_over_M_12 = sol_psi.p[0] / M_tilde
        rho_spin_12 = r_sp

print("\n=== 3. QUENCHED SKYRME-DIRAC BVP CORE CO-LOCALIZATION ===")
print(f"Virial ratio I2 / I4 = {I2 / I4:.5f}")
print(f"At M_tilde = 1.2: Bound E/M = {E_over_M_12:.6f}, Core Overlap = {overlaps[5]:.6f} ({overlaps[5]*100:.2f}%)")

# ==============================================================================
# 4. UNQUENCHED COUPLED 4-ODE BACKREACTION BVP & GENERALIZED VIRIAL CHECK
# ==============================================================================
def solve_unquenched_bvp(M_tilde=1.2, alpha_br=1.0, xi_min=1e-3, xi_max=18.0, prev_sol=None):
    xg = np.linspace(xi_min, xi_max, 400)
    xf = np.linspace(xi_min, xi_max, 4000)

    def coupled_ode(xi, y, p):
        F, Fp, g, f, N = y
        E_tilde, _ = p
        sinF, cosF, sin2F = np.sin(F), np.cos(F), np.sin(2.0 * F)
        source_F = alpha_br * M_tilde * (xi ** 2) * (-(g ** 2 - f ** 2) * sinF + 2.0 * g * f * cosF)
        Fpp = (-2.0 * xi * Fp - sin2F * (Fp ** 2 - 1.0 - sinF ** 2 / xi ** 2) + source_F) / (xi ** 2 + 2.0 * sinF ** 2)
        gp = -M_tilde * sinF * g + (E_tilde + M_tilde * cosF) * f
        fp = -(2.0 / xi) * f + M_tilde * sinF * f - (E_tilde - M_tilde * cosF) * g
        Np = (xi ** 2) * (g ** 2 + f ** 2)
        return np.vstack((Fp, Fpp, gp, fp, Np))

    def coupled_bc(ya, yb, p):
        E_tilde, g0 = p
        kappa = np.sqrt(max(M_tilde ** 2 - E_tilde ** 2, 1e-10))
        return np.array([
            ya[0] - xi_min * ya[1] - np.pi,
            yb[0],
            ya[2] - g0,
            ya[3] + (1.0 / 3.0) * (E_tilde + M_tilde) * xi_min * ya[2],
            yb[3] + ((M_tilde - E_tilde) / kappa) * yb[2],
            ya[4],
            yb[4] - 1.0,
        ])

    if prev_sol is None:
        F_init = 2.0 * np.arctan(1.5 / xg ** 2)
        Fp_init = np.gradient(F_init, xg)
        g_init = 1.6 * np.exp(-0.8 * xg)
        f_init = -0.6 * xg * np.exp(-0.8 * xg)
        norm0 = trapz(xg ** 2 * (g_init ** 2 + f_init ** 2), xg)
        g_init /= np.sqrt(norm0)
        f_init /= np.sqrt(norm0)
        N_init = np.zeros_like(xg)
        integrand = xg ** 2 * (g_init ** 2 + f_init ** 2)
        N_init[1:] = np.cumsum(0.5 * (integrand[:-1] + integrand[1:]) * np.diff(xg))
        N_init /= N_init[-1]
        y_init = np.vstack((F_init, Fp_init, g_init, f_init, N_init))
        p_init = [0.2 * M_tilde, g_init[0]]
    else:
        y_init = prev_sol.sol(xg)
        p_init = prev_sol.p

    sol = solve_bvp(coupled_ode, coupled_bc, xg, y_init, p=p_init, tol=1e-7, max_nodes=25000)

    F_v, Fp_v, g_v, f_v, _ = sol.sol(xf)
    E_tilde = sol.p[0]
    I2_u = trapz(xf ** 2 * Fp_v ** 2 + 2.0 * np.sin(F_v) ** 2, xf)
    I4_u = trapz(2.0 * np.sin(F_v) ** 2 * Fp_v ** 2 + np.sin(F_v) ** 4 / xf ** 2, xf)
    E_yuk = trapz(xf ** 2 * M_tilde * (np.cos(F_v) * (g_v ** 2 - f_v ** 2) + 2.0 * np.sin(F_v) * g_v * f_v), xf)
    E_kin_d = E_tilde - E_yuk
    gen_virial = I2_u / (I4_u + 2.0 * alpha_br * E_kin_d)

    rho_s = 0.5 * (xf ** 2 * Fp_v ** 2 + 2.0 * np.sin(F_v) ** 2 + 2.0 * np.sin(F_v) ** 2 * Fp_v ** 2 + np.sin(F_v) ** 4 / xf ** 2)
    rho_s /= trapz(rho_s, xf)
    rho_sp = xf ** 2 * (g_v ** 2 + f_v ** 2)
    rho_sp /= trapz(rho_sp, xf)
    overlap = trapz(np.sqrt(rho_s * rho_sp), xf) * 100.0

    return sol, {
        "converged": sol.success,
        "E_over_M": E_tilde / M_tilde,
        "gen_virial": gen_virial,
        "overlap": overlap,
    }

print("\n=== 4. UNQUENCHED COUPLED BVP & GENERALIZED DERRICK VIRIAL ===")
sol_q, res_q = solve_unquenched_bvp(1.2, alpha_br=0.0)
sol_u1, res_u1 = solve_unquenched_bvp(1.2, alpha_br=1.0, prev_sol=sol_q)
sol_u2, res_u2 = solve_unquenched_bvp(1.2, alpha_br=5.45 ** 2 / (4 * np.pi), prev_sol=sol_u1)

for label, r in [
    ("Quenched (alpha=0)     ", res_q),
    ("Unquenched (alpha=1.0) ", res_u1),
    ("Unquenched (e_S=5.45)  ", res_u2),
]:
    print(f"{label} | ok={r['converged']} | E/M={r['E_over_M']:+.5f} | GenVirial={r['gen_virial']:.5f} | Overlap={r['overlap']:.2f}%")

print("\n--- Unquenched Coupling Window Scan (M_tilde in [0.8, 2.0], alpha_br = 1.0) ---")
prev_u = None
for M_t in [0.8, 1.0, 1.2, 1.4, 1.6, 1.8, 2.0]:
    prev_u, r = solve_unquenched_bvp(M_t, alpha_br=1.0, prev_sol=prev_u)
    print(f"M_tilde={M_t:.1f} | E/M={r['E_over_M']:+.5f} | GenVirial={r['gen_virial']:.5f} | Overlap={r['overlap']:.2f}%")

# ==============================================================================
# 5. GENERATE HIGH-RESOLUTION FIGURES FOR CHORD.TEX
# ==============================================================================
fig1, (ax1, ax2) = plt.subplots(1, 2, figsize=(11.5, 4.5))
ax1.plot(xi_fine, rho_sol, color="#0f4c81", lw=2.2, label=r"Axial-Torsion Core $\rho_{\mathrm{sol}}(\xi)$")
ax1.plot(xi_fine, rho_spin_12, color="#d95f02", ls="--", lw=2.0, label=r"Bound $K=0$ Spinor $\rho_{\mathrm{spin}}(\xi)$ ($\tilde{M}=1.2$)")
ax1.fill_between(xi_fine, np.minimum(rho_sol, rho_spin_12), color="#1b7837", alpha=0.18, label=rf"Overlap $= {overlaps[5]*100:.2f}\%$")
ax1.set_xlim(0, 6.0)
ax1.set_xlabel(r"Dimensionless Radius $\xi = e_S f_{\mathrm{frame}} r$")
ax1.set_ylabel("Normalized Radial Density")
ax1.set_title("(a) Soliton--Spinor Core Co-Localization")
ax1.legend(fontsize=8.5)
ax1.grid(True, alpha=0.3)

ax2.plot(M_scan, np.array(overlaps) * 100.0, "o-", color="#1b7837", lw=2.0, markersize=4.5)
ax2.axvspan(0.8, 2.0, color="gray", alpha=0.12, label="Natural Coupling Window (95.2%--99.0%)")
ax2.set_xlabel(r"Dimensionless Yukawa--Torsion Coupling $\tilde{M}$")
ax2.set_ylabel("Bhattacharyya Core Overlap (%)")
ax2.set_title("(b) Co-Localization Stability Across Coupling")
ax2.set_ylim(90, 100)
ax2.legend(fontsize=8.5)
ax2.grid(True, alpha=0.3)

plt.tight_layout()
plt.savefig("CHORD_Core_Colocalization.png", dpi=300)
plt.close(fig1)

fig2, (bx1, bx2) = plt.subplots(1, 2, figsize=(11.5, 4.5))
gens = [r"$e$ ($n=0$)", r"$\mu$ ($n=1$)", r"$\tau$ ($n=2$)"]
m_exp_arr = [m_e_exp, m_mu_exp, m_tau_exp]
x = np.arange(len(gens))
w = 0.34
bx1.bar(x - w / 2, m_ell_pred, width=w, color="#0f4c81", label=r"Casimir--Koide ($\theta_\ell = \frac{2\pi}{3} + \frac{2}{9}$)")
bx1.bar(x + w / 2, m_exp_arr, width=w, color="#d95f02", label="PDG Experimental")
bx1.set_yscale("log")
bx1.set_xticks(x)
bx1.set_xticklabels(gens)
bx1.set_ylabel("Pole Mass (MeV, log scale)")
bx1.set_title("(a) Charged-Lepton Mass Hierarchy")
bx1.legend(fontsize=8.5)
bx1.grid(True, which="both", alpha=0.3)

theta_grid = np.linspace(2.45, 2.70, 500)
R_vals = []
for th in theta_grid:
    s = np.sort([(1.0 + np.sqrt(2.0) * np.cos(th + 2.0 * np.pi * n / 3.0)) ** 2 for n in range(3)])
    R_vals.append((s[2] ** 2 - s[0] ** 2) / (s[1] ** 2 - s[0] ** 2))
R_vals = np.array(R_vals)

bx2.plot(theta_grid, R_vals, color="#0f4c81", lw=2.2, label=r"$R_\nu(\theta) = \Delta m_{31}^2 / \Delta m_{21}^2$ (NO)")
bx2.axhspan(33.89 - 0.85, 33.89 + 0.85, color="#1b7837", alpha=0.22, label=r"NuFIT 5.3 ($33.89 \pm 0.85$)")
bx2.axvline(theta_nu, color="#b22222", ls="--", lw=1.6, label=r"Shifted Phase $\theta_\nu = \frac{3\pi}{4} + \frac{2}{9}$")
bx2.scatter([theta_nu], [R_nu], color="#d95f02", zorder=5, s=45, label=rf"$R_\nu^{{\mathrm{{pred}}}} = {R_nu:.2f}$")
bx2.set_xlabel(r"Neutrino Flavor Holonomy Phase $\theta_\nu$ (rad)")
bx2.set_ylabel(r"Splitting Ratio $\Delta m_{31}^2 / \Delta m_{21}^2$")
bx2.set_title("(b) Neutrino Splitting Ratio")
bx2.set_ylim(10, 80)
bx2.legend(fontsize=8.2, loc="upper left")
bx2.grid(True, alpha=0.3)

plt.tight_layout()
plt.savefig("CHORD_Flavor_Predictions.png", dpi=300)
plt.close(fig2)

print("\nSaved figures: CHORD_Core_Colocalization.png & CHORD_Flavor_Predictions.png")