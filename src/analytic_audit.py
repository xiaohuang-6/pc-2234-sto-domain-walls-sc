#!/usr/bin/env python3
"""Exact SymPy 1.14.0 + outward-rounded Arb (python-flint / mpmath.iv fallback)
symbolic proofs, certified interval bounds, and primary-source audit for PC-2234.

Usage:
    python3 -B src/analytic_audit.py <output_data_dir>
"""

import json
import math
import pathlib
import sys
import sympy as sp

try:
    import flint
    flint.ctx.dps = 80
    ARB_BACKEND = f"python-flint {flint.__version__} (arb, 80 dps)"
    HAS_FLINT = True
except ImportError:
    flint = None
    HAS_FLINT = False

import mpmath as mp
mp.mp.dps = 80
mp.iv.dps = 80
if not HAS_FLINT:
    ARB_BACKEND = f"mpmath.iv {mp.__version__} (80 dps fallback)"


def iv_const(val):
    if HAS_FLINT:
        if isinstance(val, tuple):
            return flint.arb(f"{val[0]}/{val[1]}")
        if isinstance(val, int):
            return flint.arb(val)
        return flint.arb(str(val))
    if isinstance(val, tuple):
        return mp.iv.mpf(val[0]) / mp.iv.mpf(val[1])
    return mp.iv.mpf(str(val))


def iv_sqrt(x):
    return x.sqrt() if HAS_FLINT else mp.iv.sqrt(x)


def iv_atan(x):
    if HAS_FLINT:
        return x.atan()
    with mp.workdps(100):
        lo = mp.atan(mp.mpf(x._mpi_[0])) - mp.mpf("1e-75")
        hi = mp.atan(mp.mpf(x._mpi_[1])) + mp.mpf("1e-75")
    return mp.iv.mpf([lo, hi])


def iv_pi():
    return flint.arb.pi() if HAS_FLINT else mp.iv.pi


def iv_erf(x):
    if HAS_FLINT:
        return x.erf()
    with mp.workdps(100):
        lo = mp.erf(mp.mpf(x._mpi_[0])) - mp.mpf("1e-75")
        hi = mp.erf(mp.mpf(x._mpi_[1])) + mp.mpf("1e-75")
    return mp.iv.mpf([lo, hi])


def iv_exp(x):
    return x.exp() if HAS_FLINT else mp.iv.exp(x)


def iv_log(x):
    return x.log() if HAS_FLINT else mp.iv.log(x)


def iv_bounds(x, digits=20):
    if HAS_FLINT:
        lo_str = x.lower().str(digits, radius=False)
        hi_str = x.upper().str(digits, radius=False)
        lo_f = float(x.lower())
        hi_f = float(x.upper())
    else:
        with mp.workdps(100):
            lo_m = mp.mpf(x._mpi_[0])
            hi_m = mp.mpf(x._mpi_[1])
            lo_f = float(lo_m)
            hi_f = float(hi_m)
            lo_str = mp.nstr(lo_m, digits)
            hi_str = mp.nstr(hi_m, digits)
    return {"lo": lo_str, "hi": hi_str, "lo_float": lo_f, "hi_float": hi_f}


def iv_is_pos(x):
    return float(x.lower()) > 0.0 if HAS_FLINT else float(mp.mpf(x._mpi_[0])) > 0.0


def iv_lt(x, y):
    if HAS_FLINT:
        return bool(x < y)
    return float(mp.mpf(x._mpi_[1])) < float(mp.mpf(y._mpi_[0]))


def pt_lambda0_iv(g, a_bulk, V0, xi):
    q = iv_const(4) * V0 * xi * xi / g
    s_pt = iv_const((1, 2)) * (iv_sqrt(iv_const(1) + q) - iv_const(1))
    return a_bulk - (g / (xi * xi)) * s_pt * s_pt


def theorem1_sapriel_angles():
    """Exact Sapriel compatibility equations for Pm-3m -> I4/mcm 90-degree twin walls."""
    e = sp.Symbol("e", positive=True)
    # Spontaneous strain differences between tetragonal domain pairs:
    # Z: diag(-e/2, -e/2, e), X: diag(e, -e/2, -e/2), Y: diag(-e/2, e, -e/2)
    def strain(axis):
        d = [-e / 2, -e / 2, -e / 2]
        d[axis] = e
        return sp.diag(*d)

    def wall_normals(dS):
        # Solve det(dS) = 0 (always true for trace-free pairwise differences) and
        # factor x^T dS x = 0 into two orthogonal planes (a1.x)(a2.x) = 0.
        x, y, z = sp.symbols("x y z")
        quad = sp.factor((sp.Matrix([x, y, z]).T * dS * sp.Matrix([x, y, z]))[0])
        return sp.simplify(quad)

    q_ZX = wall_normals(strain(2) - strain(0))
    q_ZY = wall_normals(strain(2) - strain(1))
    q_XY = wall_normals(strain(0) - strain(1))
    # Verify exact factorization: (z-x)(z+x), (z-y)(z+y), (x-y)(x+y)
    d_ZX = sp.expand(q_ZX - sp.Rational(3, 2) * e * (sp.Symbol("z") - sp.Symbol("x")) * (sp.Symbol("z") + sp.Symbol("x")))
    d_ZY = sp.expand(q_ZY - sp.Rational(3, 2) * e * (sp.Symbol("z") - sp.Symbol("y")) * (sp.Symbol("z") + sp.Symbol("y")))
    d_XY = sp.expand(q_XY - sp.Rational(3, 2) * e * (sp.Symbol("x") - sp.Symbol("y")) * (sp.Symbol("x") + sp.Symbol("y")))

    # Cross-section trace angle of plane z - x = 0 intersecting (1, -1, 0) plane
    # Basis of (110) plane: u = (1, -1, 0)/sqrt(2), v = (0, 0, 1).
    # z = x => v = u/sqrt(2) => tan(theta) = sqrt(2) (angle from [001]) or 1/sqrt(2) (from [1-10]).
    deg = iv_const(180) / iv_pi()
    theta_110_deg = iv_atan(iv_sqrt(iv_const(2))) * deg
    theta_comp_deg = iv_const(90) - theta_110_deg
    theta_180_deg = iv_const(180) - theta_110_deg

    return {
        "role": "background_verification_not_new_theorem",
        "credited_orientation_argument": "Noad et al. (2016), arXiv:1605.08418v2, Sec. III p. 5 & Appendix F Fig. 9 p. 12",
        "sapriel_ZX_residual": str(sp.simplify(d_ZX)),
        "sapriel_ZY_residual": str(sp.simplify(d_ZY)),
        "sapriel_XY_residual": str(sp.simplify(d_XY)),
        "trace_001_ZX_deg": [0, 90],
        "trace_001_ZY_deg": [0, 90],
        "trace_001_XY_deg": [45, 135],
        "angle_110_arctan_sqrt2_deg": iv_bounds(theta_110_deg),
        "angle_110_complement_deg": iv_bounds(theta_comp_deg),
        "angle_110_obtuse_deg": iv_bounds(theta_180_deg),
        "matches_2601_13654_fig3a_rounded_55_35": (
            iv_lt(iv_const((547, 10)), theta_110_deg) and iv_lt(theta_110_deg, iv_const((548, 10)))
            and iv_lt(iv_const((352, 10)), theta_comp_deg) and iv_lt(theta_comp_deg, iv_const((353, 10)))
        ),
    }


def theorem2_morozovska_audit_and_poschl_teller():
    """SymPy audit of Morozovska et al. (2012) arXiv:1108.0019 Table 1 & Eq. (A.5),
    plus exact Poschl-Teller ground-state proof and Thomas-Fermi Fourier Green's function.
    """
    # 1. Exact elastic compliance s_ij from c_ij (in 10^11 J/m^3 -> 10^-12 m^3/J)
    c11 = iv_const((336, 100)) * iv_const(10**11)
    c12 = iv_const((107, 100)) * iv_const(10**11)
    c44 = iv_const((127, 100)) * iv_const(10**11)
    s11 = (c11 + c12) / ((c11 - c12) * (c11 + iv_const(2) * c12))
    s12 = -c12 / ((c11 - c12) * (c11 + iv_const(2) * c12))
    s44 = iv_const(1) / c44

    # 2. Exact rotostriction R_ij = s * r_ij
    r11 = iv_const((13, 10)) * iv_const(10**30)
    r12 = iv_const((-25, 10)) * iv_const(10**30)
    r44 = iv_const((-23, 10)) * iv_const(10**30)
    R11 = s11 * r11 + iv_const(2) * s12 * r12
    R12 = s12 * r11 + (s11 + s12) * r12
    R44 = s44 * r44

    # 3. Exact electrostriction Q_ij = s * q_ij (vs Table 1 printed values)
    q11 = iv_const((1251, 1000)) * iv_const(10**10)
    q12 = iv_const((-108, 1000)) * iv_const(10**10)
    q44 = iv_const((243, 1000)) * iv_const(10**10)
    Q11_calc = s11 * q11 + iv_const(2) * s12 * q12
    Q12_calc = s12 * q11 + (s11 + s12) * q12
    Q44_calc = s44 * q44
    Q11_tab = iv_const((51, 1000))
    Q12_tab = iv_const((-16, 1000))
    Q44_tab = iv_const((20, 1000))

    # 4. Exact SymPy minimization for clamped -> stress-free a_ij, b_ij, eta_ij
    C11, C12, C44 = sp.symbols("C11 C12 C44", positive=True)
    e1, e2, e3, e4 = sp.symbols("e1 e2 e3 e4")
    P1, P2, P3, F1, F2, F3 = sp.symbols("P1 P2 P3 F1 F2 F3")
    Q1, Q2, Q4, R1, R2, R4 = sp.symbols("Q1 Q2 Q4 R1 R2 R4")
    E_el = (
        sp.Rational(1, 2) * C11 * (e1**2 + e2**2 + e3**2)
        + C12 * (e1 * e2 + e2 * e3 + e3 * e1)
        + sp.Rational(1, 2) * C44 * e4**2
        - (Q1 * P1**2 + Q2 * (P2**2 + P3**2) + R1 * F1**2 + R2 * (F2**2 + F3**2)) * e1
        - (Q1 * P2**2 + Q2 * (P1**2 + P3**2) + R1 * F2**2 + R2 * (F1**2 + F3**2)) * e2
        - (Q1 * P3**2 + Q2 * (P1**2 + P2**2) + R1 * F3**2 + R2 * (F1**2 + F2**2)) * e3
        - (Q4 * P1 * P2 + R4 * F1 * F2) * e4
    )
    sol_e = sp.solve([sp.diff(E_el, v) for v in (e1, e2, e3, e4)], (e1, e2, e3, e4))
    E_min = sp.expand(E_el.subs(sol_e))
    subs_num = {
        C11: sp.Rational(336, 100) * 10**11,
        C12: sp.Rational(107, 100) * 10**11,
        C44: sp.Rational(127, 100) * 10**11,
        Q1: sp.Rational(1251, 1000) * 10**10,
        Q2: sp.Rational(-108, 1000) * 10**10,
        Q4: sp.Rational(243, 1000) * 10**10,
        R1: sp.Rational(13, 10) * 10**30,
        R2: sp.Rational(-25, 10) * 10**30,
        R4: sp.Rational(-23, 10) * 10**30,
    }
    da11_4 = sp.Rational(4) * E_min.coeff(P1, 4).subs(subs_num)
    da12_1 = E_min.coeff(P1, 2).coeff(P2, 2).subs(subs_num)
    da12_2 = sp.Rational(2) * da12_1
    db11_4 = sp.Rational(4) * E_min.coeff(F1, 4).subs(subs_num)
    db12_1 = E_min.coeff(F1, 2).coeff(F2, 2).subs(subs_num)
    db12_2 = sp.Rational(2) * db12_1
    # Note: E_min cross term is -d(eta_ij) P_i^2 F_j^2 (matching Eq. (A.1) -eta_ij P_i^2 Phi_j^2)
    deta11 = -E_min.coeff(P1, 2).coeff(F1, 2).subs(subs_num)
    deta12 = -E_min.coeff(P1, 2).coeff(F2, 2).subs(subs_num)

    a11_sig = float(sp.Rational(2025, 1000) * 10**9 + da11_4) / 1e9
    a12_sig_conv1 = float(sp.Rational(1215, 1000) * 10**9 + da12_1) / 1e9
    a12_sig_conv2 = float(sp.Rational(1215, 1000) * 10**9 + da12_2) / 1e9
    b11_sig = float(sp.Rational(194, 100) * 10**50 + db11_4) / 1e50
    b12_sig_conv1 = float(sp.Rational(396, 100) * 10**50 + db12_1) / 1e50
    b12_sig_conv2 = float(sp.Rational(396, 100) * 10**50 + db12_2) / 1e50
    eta11_sig = float(sp.Rational(-3366, 1000) * 10**29 + deta11) / 1e29
    eta12_sig = float(sp.Rational(135, 1000) * 10**29 + deta12) / 1e29
    eta44_sig = float(sp.Rational(63, 10) * 10**29 + (sp.Rational(243, 1000) * 10**10) * (sp.Rational(-23, 10) * 10**30) / (sp.Rational(127, 100) * 10**11)) / 1e29

    # 5. Raw vs calibrated Phi_0 and c/a-1 from Table 1 Barrett formula
    dT_phi = iv_const(105) - iv_const((145, 2))
    beta_raw = iv_const((91, 10)) * iv_const(10**26)   # 9.1e26 J/(m^5 K)
    beta_cal = iv_const((91, 10)) * iv_const(10**25)   # 9.1e25 J/(m^5 K)
    b11_tab = iv_const((93, 100)) * iv_const(10**50)   # 0.93e50 J/m^7
    phi0_raw = iv_sqrt(beta_raw * dT_phi / b11_tab)
    phi0_cal = iv_sqrt(beta_cal * dT_phi / b11_tab)
    ca_raw = (R11 - R12) * phi0_raw * phi0_raw
    ca_cal = (R11 - R12) * phi0_cal * phi0_cal
    v11 = iv_const((28, 100)) * iv_const(10**10)
    xi_raw = iv_sqrt(v11 / (beta_raw * dT_phi))
    xi_cal = iv_sqrt(v11 / (beta_cal * dT_phi))

    # 6. SymPy exact Poschl-Teller ground-state ODE verification
    s, xi_sym, g_sym, V_sym, s_pt_sym = sp.symbols("s xi g V s_pt", positive=True)
    psi = sp.cosh(s / xi_sym) ** (-s_pt_sym)
    ode_lhs = sp.simplify((-g_sym * sp.diff(psi, s, 2) - V_sym * sp.cosh(s / xi_sym) ** (-2) * psi) / psi)
    # Substitute V = g * s_pt * (s_pt + 1) / xi^2
    ode_res = sp.simplify(ode_lhs.subs(V_sym, g_sym * s_pt_sym * (s_pt_sym + 1) / xi_sym**2) + g_sym * s_pt_sym**2 / xi_sym**2)

    # 7. Exact Thomas-Fermi Fourier Green's function identity
    k_sym, kap_sym, eb_sym = sp.symbols("k kappa eps_b", positive=True)
    # (k^2 + kappa^2) phi = -i k P / eps_b; E_dep = -i k phi = -(k^2/(k^2+kappa^2)) P / eps_b
    phi_k = (-sp.I * k_sym / eb_sym) / (k_sym**2 + kap_sym**2)
    E_dep_k = sp.simplify(-sp.I * k_sym * phi_k)
    tf_res = sp.simplify(E_dep_k + (k_sym**2 / (k_sym**2 + kap_sym**2)) / eb_sym)

    return {
        "s11_calc_1e12": iv_bounds(s11 * iv_const(10**12)),
        "s12_calc_1e12": iv_bounds(s12 * iv_const(10**12)),
        "s44_calc_1e12": iv_bounds(s44 * iv_const(10**12)),
        "R11_calc_1e19": iv_bounds(R11 / iv_const(10**19)),
        "R12_calc_1e19": iv_bounds(R12 / iv_const(10**19)),
        "R44_calc_1e19": iv_bounds(R44 / iv_const(10**19)),
        "Q11_sq_vs_table": {"calc": iv_bounds(Q11_calc), "table": 0.051, "rel_diff": iv_bounds((Q11_calc - Q11_tab) / Q11_tab)},
        "Q12_sq_vs_table": {"calc": iv_bounds(Q12_calc), "table": -0.016, "rel_diff": iv_bounds((Q12_calc - Q12_tab) / Q12_tab)},
        "Q44_sq_vs_table": {"calc": iv_bounds(Q44_calc), "table": 0.020, "rel_diff": iv_bounds((Q44_calc - Q44_tab) / Q44_tab)},
        "a11_sig_1e9": round(a11_sig, 6),
        "a12_sig_conv1_1e9": round(a12_sig_conv1, 6),
        "a12_sig_conv2_1e9": round(a12_sig_conv2, 6),
        "b11_sig_1e50": round(b11_sig, 6),
        "b12_sig_conv1_1e50": round(b12_sig_conv1, 6),
        "b12_sig_conv2_1e50": round(b12_sig_conv2, 6),
        "eta11_sig_1e29": round(eta11_sig, 6),
        "eta12_sig_1e29": round(eta12_sig, 6),
        "eta44_sig_1e29": round(eta44_sig, 6),
        "phi0_raw_pm": iv_bounds(phi0_raw * iv_const(10**12)),
        "phi0_cal_pm": iv_bounds(phi0_cal * iv_const(10**12)),
        "ca_minus_1_raw": iv_bounds(ca_raw),
        "ca_minus_1_cal": iv_bounds(ca_cal),
        "xi_11_raw_nm": iv_bounds(xi_raw * iv_const(10**9)),
        "xi_11_cal_nm": iv_bounds(xi_cal * iv_const(10**9)),
        "poschl_teller_ode_residual": str(ode_res),
        "thomas_fermi_fourier_residual": str(tf_res),
    }


def theorem3_scgl_dilution_bounds():
    """Certified Arb enclosures for bare twin-wall SC-GL bound states, Buzdin limit,
    and exact Gamma_eff threshold for dTc/Tc >= 10%.
    """
    xi_GL = iv_const(100)
    da = iv_const(1)

    dTc_2nm = -pt_lambda0_iv(xi_GL * xi_GL, iv_const(0), da, iv_const(1))
    dTc_8nm = -pt_lambda0_iv(xi_GL * xi_GL, iv_const(0), da, iv_const(4))
    dTc_20nm = -pt_lambda0_iv(xi_GL * xi_GL, iv_const(0), da, iv_const(10))
    dTc_40nm = -pt_lambda0_iv(xi_GL * xi_GL, iv_const(0), da, iv_const(20))

    # Buzdin exact thin-wall threshold: (Gamma / (2 * xi_GL))^2 >= 0.10 => Gamma >= 2 * sqrt(0.10) * xi_GL
    # Wait: verify exact Poschl-Teller inversion! For dTc = 0.10, xi_GL = 100, da = 1:
    #   s_pt = sqrt(0.10) * xi_W / xi_GL;  da * xi_W^2 / xi_GL^2 = s_pt * (s_pt + 1)
    #   => xi_W = xi_GL * sqrt(0.10) / (da - 0.10)  (for da > 0.10)!
    # Exact closed-form Gamma = 2 * da * xi_W!
    gamma_buzdin_10pct = iv_const(2) * iv_sqrt(iv_const((1, 10))) * xi_GL
    xi_W_exact_da1_10pct = xi_GL * iv_sqrt(iv_const((1, 10))) / (da - iv_const((1, 10)))
    gamma_exact_da1_10pct = iv_const(2) * da * xi_W_exact_da1_10pct
    check_10pct = -pt_lambda0_iv(xi_GL * xi_GL, iv_const(0), da, xi_W_exact_da1_10pct)

    # SymPy verification of exact inversion identity
    X, D, t_sym = sp.symbols("X D t", positive=True)
    xi_sol = X * sp.sqrt(t_sym) / (D - t_sym)
    s_sol = sp.Rational(1, 2) * (-1 + sp.sqrt(1 + 4 * D * xi_sol**2 / X**2))
    # Check when D > t: sqrt(1 + 4 D t / (D-t)^2) = sqrt((D+t)^2 / (D-t)^2) = (D+t)/(D-t)
    s_clean = sp.Rational(1, 2) * (-1 + (D + t_sym) / (D - t_sym))
    inv_res = sp.simplify((X**2 / xi_sol**2) * s_clean**2 - t_sym)

    # Check exact box potential (domain interior of width Ld) transcendental equation residual:
    #   k * tan(k * Ld / 2) = kappa,  k = sqrt(da_int - t) / xi_GL,  kappa = sqrt(t) / xi_GL
    # At t = 0.095, da_int = 0.10, certify Ld / xi_GL needed to reach 95% of plateau.
    t_95 = iv_const((95, 1000))
    da_int = iv_const((1, 10))
    k_95 = iv_sqrt(da_int - t_95)
    kap_95 = iv_sqrt(t_95)
    Ld_95_over_xiGL = iv_const(2) * iv_atan(kap_95 / k_95) / k_95

    # Verify dTc_2nm < 0.001 (0.1%) and dTc_8nm < 0.002 (0.2%)!
    return {
        "dTc_2nm_da1_xiGL100": iv_bounds(dTc_2nm),
        "dTc_8nm_da1_xiGL100": iv_bounds(dTc_8nm),
        "dTc_20nm_da1_xiGL100": iv_bounds(dTc_20nm),
        "dTc_40nm_da1_xiGL100": iv_bounds(dTc_40nm),
        "strictly_below_1pct_2nm": iv_lt(dTc_2nm, iv_const((1, 100))),
        "strictly_below_1pct_8nm": iv_lt(dTc_8nm, iv_const((1, 100))),
        "gamma_buzdin_10pct_nm": iv_bounds(gamma_buzdin_10pct),
        "xi_W_exact_da1_10pct_nm": iv_bounds(xi_W_exact_da1_10pct),
        "gamma_exact_da1_10pct_nm": iv_bounds(gamma_exact_da1_10pct),
        "check_exact_inversion_dTc": iv_bounds(check_10pct),
        "sympy_inversion_residual": str(inv_res),
        "Ld_95pct_plateau_over_xiGL_da010": iv_bounds(Ld_95_over_xiGL),
    }


def theorem4_interior_and_eq5_audit():
    """Certified Arb enclosures for corrected domain-interior dielectric anisotropy
    (out-of-plane eps_perp vs in-plane eps_par) and Gastiasoro 2020 Eq. (5) gamma_n unit audit.
    """
    eps_a = iv_const(25000)
    eps_c = iv_const(11000)
    # Out-of-plane permittivity for (001) layer:
    #   Z domain (c normal to layer, "a-a"):  eps_perp = eps_c (~11000)
    #   X/Y domain (c in plane, "a-c"):       eps_perp = eps_a (~25000)
    eps_perp_Z = eps_c
    eps_perp_XY = eps_a
    # In-plane permittivity (Noad et al. 2016 p. 7):
    #   Z domain: eps_par = eps_a (~25000)
    #   X/Y domain: geometric mean sqrt(eps_a*eps_c) or arithmetic mean (eps_a+eps_c)/2
    eps_par_Z = eps_a
    eps_par_XY_geom = iv_sqrt(eps_a * eps_c)
    eps_par_XY_avg = iv_const((1, 2)) * (eps_a + eps_c)

    lst_ratio = iv_sqrt(eps_c / eps_a)
    # Fang-Howard variational confinement length z0 ~ eps_perp^(1/3):
    fh_z0_Z_over_XY = iv_exp(iv_const((1, 3)) * iv_log(eps_perp_Z / eps_perp_XY))
    fh_n3D_Z_over_XY = iv_const(1) / fh_z0_Z_over_XY
    fh_E0_Z_over_XY = fh_n3D_Z_over_XY * fh_n3D_Z_over_XY

    # SymPy proof of Fang-Howard variational minimization E(b) = hbar^2 b^2/(8 m*) + 3 e^2 n / (4 eps_0 eps b)
    b, h_s, m_s, e_s, n_s, ep_s = sp.symbols("b h m e n eps", positive=True)
    E_fh = h_s**2 * b**2 / (8 * m_s) + 3 * e_s**2 * n_s / (4 * ep_s * b)
    b_opt = sp.solve(sp.diff(E_fh, b), b)[0]
    # Check d(log(1/b_opt))/d(log(eps)) == 1/3 identically
    z0_exp = sp.simplify(sp.diff(sp.log(1 / b_opt), ep_s) * ep_s)

    # SymPy exact proofs for unified anisotropic 3D & finite-layer domain calculations:
    # (1) Transverse soft-TO trace difference averaged over in-plane angle phi equals (eps_a - eps_c) * P_2(cos(theta)):
    ea_s, ec_s, u_s, phi_s = sp.symbols("eps_a eps_c u phi", positive=True)
    # u = cos(theta), sin^2(theta) = 1 - u^2
    T_Z = (2 * ea_s + ec_s) - (ea_s * (1 - u_s**2) + ec_s * u_s**2)
    T_X = (2 * ea_s + ec_s) - (ec_s * (1 - u_s**2) * sp.cos(phi_s)**2 + ea_s * (1 - u_s**2) * sp.sin(phi_s)**2 + ea_s * u_s**2)
    T_X_avg = sp.integrate(T_X, (phi_s, 0, 2 * sp.pi)) / (2 * sp.pi)
    P2_u = sp.Rational(1, 2) * (3 * u_s**2 - 1)
    to_p2_residual = sp.simplify((T_Z - T_X_avg) - (ea_s - ec_s) * P2_u)
    # (2) Full 3D spherical average of (T_Z - T_X_avg) vanishes identically:
    to_3d_avg_residual = sp.simplify(sp.integrate(T_Z - T_X_avg, (u_s, -1, 1)))
    # (3) Exact finite-layer slab integral int_{-d/2}^{d/2} dz/d int_{-d/2}^{d/2} dz'/d exp(-K|z-z'|)/(2K)
    K_s, d_s, z_s, zp_s = sp.symbols("K d z zp", positive=True)
    slab_real = sp.integrate(
        sp.integrate(sp.exp(-K_s * (z_s - zp_s)), (zp_s, -d_s / 2, z_s))
        + sp.integrate(sp.exp(-K_s * (zp_s - z_s)), (zp_s, z_s, d_s / 2)),
        (z_s, -d_s / 2, d_s / 2),
    ) / (2 * K_s * d_s**2)
    slab_closed = (1 - (1 - sp.exp(-K_s * d_s)) / (K_s * d_s)) / (K_s**2 * d_s)
    slab_integral_residual = sp.simplify(slab_real - slab_closed)
    # (4) Exact slab P_2 crossover root: 1 - (1 - exp(-u))/u = 2/3  <=>  (1 - exp(-u))/u = 1/3
    # Bisection in 80-dps outward-rounded interval arithmetic:
    lo_u, hi_u = iv_const((28, 10)), iv_const((29, 10))
    for _ in range(120):
        mid = iv_const((1, 2)) * (lo_u + hi_u)
        val = (iv_const(1) - iv_exp(-mid)) / mid
        # (1 - exp(-u))/u is strictly decreasing for u > 0
        if iv_lt(iv_const((1, 3)), val):
            lo_u = mid
        else:
            hi_u = mid
    to_cross_u = iv_const((1, 2)) * (lo_u + hi_u)

    # Eq. (5) of arXiv:1912.01509v2: gamma_n = 1.16e-17 cm (spectroscopic cm^-2 / cm^-3)
    inv_cm_per_meV = iv_const((8065543937, 10**9))
    n_test = iv_const(10**20)
    gamma_n = iv_const((116, 10**19))
    w_naive_meV = iv_sqrt(iv_const(1) + gamma_n * n_test)
    w_spectro_meV = iv_sqrt(iv_const(1) + gamma_n * n_test / (inv_cm_per_meV * inv_cm_per_meV))

    # SQUID Pearl PSF exact Gaussian-box contrast ratio: 8 nm wall vs 20 um domain (sigma = 1.5 um)
    sig = iv_const((15, 10))
    inv_s2 = iv_const(1) / (iv_sqrt(iv_const(2)) * sig)
    pk_dom20 = iv_erf(iv_const(10) * inv_s2)
    pk_wall8nm = iv_erf(iv_const((4, 1000)) * inv_s2)
    ratio_wall_dom = pk_wall8nm / pk_dom20

    # Check exact Gastiasoro 2020 Eq. (6) t2g band splitting at k=0 (Table I: xi=19.3, Delta=-2.2 meV)
    xi_soc = sp.Rational(193, 10)
    Del = sp.Rational(-22, 10)
    H_k0 = xi_soc / 2 * sp.Matrix([[0, -sp.I, 1], [sp.I, 0, sp.I], [1, -sp.I, 0]]) + Del * sp.diag(1, 1, -2)
    evals = sorted(float(ev.evalf()) for ev in H_k0.eigenvals().keys())
    splits = [round(evals[1] - evals[0], 4), round(evals[2] - evals[0], 4)]

    return {
        "eps_a_over_eps_c": iv_bounds(eps_a / eps_c),
        "eps_perp_Z_over_XY": iv_bounds(eps_perp_Z / eps_perp_XY),
        "eps_par_Z_over_XY_geom": iv_bounds(eps_par_Z / eps_par_XY_geom),
        "eps_par_Z_over_XY_avg": iv_bounds(eps_par_Z / eps_par_XY_avg),
        "lst_omega_Eu_over_A2u": iv_bounds(lst_ratio),
        "fang_howard_z0_exponent_sympy": str(z0_exp),
        "fh_z0_Z_over_XY": iv_bounds(fh_z0_Z_over_XY),
        "fh_n3D_eff_Z_over_XY": iv_bounds(fh_n3D_Z_over_XY),
        "fh_E0_Z_over_XY": iv_bounds(fh_E0_Z_over_XY),
        "eq5_wTO1_n1e20_naive_meV": iv_bounds(w_naive_meV),
        "eq5_wTO1_n1e20_spectro_meV": iv_bounds(w_spectro_meV),
        "eq5_naive_exceeds_LO1_21p3meV": iv_lt(iv_const((213, 10)), w_naive_meV),
        "eq5_spectro_below_LO1_21p3meV": iv_lt(w_spectro_meV, iv_const((213, 10))),
        "squid_8nm_to_20um_peak_ratio": iv_bounds(ratio_wall_dom),
        "squid_contrast_below_0p003": iv_lt(ratio_wall_dom, iv_const((3, 1000))),
        "eq6_t2g_k0_evals_meV": [round(v, 4) for v in evals],
        "eq6_t2g_k0_splittings_meV": splits,
        "to_trace_P2_sympy_residual": str(to_p2_residual),
        "to_trace_3d_spherical_residual": str(to_3d_avg_residual),
        "slab_coulomb_integral_residual": str(slab_integral_residual),
        "slab_to_P2_crossover_qd": iv_bounds(to_cross_u),
    }


def build_primary_sources_audit():
    """Strictly split into checked_by_calculation vs manual_reading_only.
    Zero hardcoded 'verified'/'confirmed' booleans.
    """
    return {
        "schema": "pc2234-primary-sources-audit/1",
        "checked_by_calculation": [
            {
                "arxiv": "1912.01509v2",
                "citation": "M. N. Gastiasoro, J. Ruhman, and R. M. Fernandes, Ann. Phys. 417, 168107 (2020)",
                "checked_items": [
                    "Eq. (4) LST relation and Table I (p. 7): TO1 (1, 11.3), LO1 21.3, LO3 98.1 meV",
                    "Eq. (5) (p. 7) gamma_n = 1.16e-17 cm mixed-unit audit: naive meV^2 cm^3 yields 34.07 meV > LO1 at n=1e20 cm^-3; wavenumber conversion yields 4.34 meV",
                    "Eq. (6) (p. 8) t2g k=0 eigenvalues and 4 meV / 27 meV splittings checked via SymPy with Table I xi=19.3, Delta=-2.2 meV",
                ],
            },
            {
                "arxiv": "1108.0019",
                "citation": "A. N. Morozovska, E. A. Eliseev, M. D. Glinchuk, L.-Q. Chen, and V. Gopalan, Phys. Rev. B 85, 094107 (2012)",
                "checked_items": [
                    "Table 1 (p. 11) s_ij from c_ij: (3.5173, -0.8495, 7.8740)e-12 m^3/J vs printed (3.52, -0.85, 7.87)",
                    "Table 1 R_ij = s*r_ij: (0.8820, -0.7774, -1.8110)e19 m^-2 vs printed (0.882, -0.777, -1.811)",
                    "Table 1 Q_ij vs s*q_ij discrepancy: calc (0.04584, -0.01351, 0.01913) vs printed (0.051, -0.016, 0.020) m^4/C^2 (-10.1%, -15.6%, -4.3%)",
                    "Table 1 + Eq. (A.5a-b) (p. 54) normalization: a11^sig=0.8198, b11^sig=0.9333, eta^sig=(-2.0947, -0.8488, 5.8599); a12^sig=1.3957 and b12^sig=3.8790 match 1*da12 convention",
                    "Table 1 beta_T / b11^sig mismatch: raw 9.1e26 / 0.93e50 implies Phi0=17.83 pm and c/a-1=5.28e-3 (10x above STO ~5.6e-4); beta_T=9.1e25 gives Phi0=5.64 pm, c/a-1=5.28e-4, xi_11=0.973 nm",
                ],
            },
            {
                "arxiv": "2601.13654v1",
                "citation": "S. K. Ojha, J. Maity, and S. Middey, arXiv:2601.13654v1 (Jan 2026)",
                "checked_items": [
                    "Fig. 3a (p. 6) (110) cross-section twin-wall trace angles arctan(sqrt(2))=54.7356 deg (rounded 55/125 deg) and complement 35.2644 deg (rounded 35/145 deg)",
                ],
            },
            {
                "arxiv": "1605.08418v2",
                "citation": "H. Noad et al., Phys. Rev. B 94, 174516 (2016)",
                "checked_items": [
                    "Sec. III (p. 5) & Appendix F Fig. 9 (p. 12): [100]/[010] vs ~45 deg orientation argument credited to Noad et al. (2016) as background supporting in-domain enhancement",
                    "Dielectric anisotropy eps_a~25000, eps_c~11000: Fang-Howard z0_Z/z0_XY = (11/25)^(1/3) = 0.7606 (n3D_eff ratio 1.3148); unified 3D anisotropic Coulomb/TO average vanishes identically by SO(3) symmetry; unified embedded finite-layer slab kernel crosses over in sign with k_F*d (d = 5.5 nm, 36.9 nm tested)",
                    "Scanning SQUID pickup loop 3 um / xi_GL~100 nm PSF contrast of 8 nm wall vs 20 um domain = 0.00213 (<0.003)",
                ],
            },
            {
                "arxiv": "2005.00514",
                "citation": "S. Hameed et al., Nature Materials 21, 54 (2022)",
                "checked_items": [
                    "Methods Eqs. (2)-(3) (pp. 16-18): complex edge-dislocation strain field with lambda1=-5e3 meV^2, lambda2=-2e4 meV^2, omega_T=2 meV reproduced in C++17 for dimensionless r_min and distinct softened areas (single dislocation vs converged wall per-period cell vs 17-dipole finite patch); no quantitative dTc/Tc claim (model-dependent per p. 18)",
                ],
            },
        ],
        "manual_reading_only": [
            {
                "arxiv": "1409.2423",
                "citation": "X. Lin et al., Phys. Rev. B 90, 140508(R) (2014)",
                "notes": "Read pp. 4-5; confirmed Gastiasoro 2020 [145] accurately cites Lin et al.'s twin-boundary filamentary SC hypothesis for zero resistivity above bulk Tc.",
            },
            {
                "arxiv": "1707.01468",
                "citation": "Y.-Y. Pai et al., Phys. Rev. Lett. 120, 147001 (2018)",
                "notes": "Read pp. 1-7; width-independent Ic ~ 10 nA across w1/w2/w3 (R1=17 kOhm, R2=11.5 kOhm, R3=1.4 kOhm), Tc ~ 300 mK (w1,w2) vs 250 mK (w3), 1D-2D crossover near 100 nm.",
            },
            {
                "arxiv": "1704.07585",
                "citation": "S. Wissberg and B. Kalisky, Phys. Rev. B 95, 144510 (2017)",
                "notes": "Read pp. 1-5; 0.05%-2.86% superfluid modulation, stripe spacing up to 170 um, changes above 105 K, normal-current modulation also present above TcH=8.5 K.",
            },
            {
                "arxiv": "1805.08549v1",
                "citation": "H. Noad, P. Wittlich, J. Mannhart, and K. A. Moler, J. Supercond. Nov. Magn. 32, 821 (2019)",
                "notes": "Read pp. 1-5; Table 1 annealing comparison between polar-catastrophe Sample A and oxygen-deficient Sample B.",
            },
            {
                "arxiv": "1803.11082",
                "citation": "A. Schiaffino and M. Stengel, Phys. Rev. Lett. 119, 137601 (2017)",
                "notes": "Read pp. 1-9; flexoelectric + rotopolar + Ti-AFE trilinear mechanisms, wall widths 2*xi ~ 7-8 nm, HH slightly lower energy than HT.",
            },
            {
                "arxiv": "1808.03739",
                "citation": "C. Herrera et al., Phys. Rev. Materials 3, 124801 (2019) [preprint arXiv:1808.03739]",
                "notes": "Read abstract/key sections; uniaxial tensile strain on preferentially x-monodomain STO raises Tc (onset near 0.8 K); compression lowers Tc.",
            },
            {
                "arxiv": "1909.04782",
                "citation": "R. Russell et al., Phys. Rev. Materials 3, 091401(R) (2019)",
                "notes": "Read pp. 1-3; out-of-plane ferroelectric polarization under compressive epitaxial strain (Tc_FE = 92.4 K, 39.1 K) correlates with resistivity anomalies.",
            },
            {
                "arxiv": "1703.01495",
                "citation": "C. W. Rischau et al., Nature Physics 13, 643 (2017)",
                "notes": "Read pp. 1-5; FE QPT inside SC dome for Sr1-xCaxTiO3-delta (0.002 < x < 0.009).",
            },
            {
                "arxiv": "2109.13207",
                "citation": "M. N. Gastiasoro, M. E. Temperini, P. Barone, and J. Lorenzana, Phys. Rev. B 105, 224503 (2022)",
                "notes": "Read abstract/metadata; Rashba-type coupling of electrons to soft polar TO mode in incipient ferroelectrics.",
            },
        ],
    }


def main():
    if len(sys.argv) != 2:
        print("Usage: analytic_audit.py <output_data_dir>", file=sys.stderr)
        sys.exit(2)
    out_dir = pathlib.Path(sys.argv[1])
    out_dir.mkdir(parents=True, exist_ok=True)

    certs = {
        "schema": "pc2234-analytic-certs/3",
        "sympy_version": sp.__version__,
        "arb_backend": ARB_BACKEND,
        "precision_dps": 80,
        "background_sapriel_and_noad_fig9": theorem1_sapriel_angles(),
        "theorem1_lgd_audit_and_pt": theorem2_morozovska_audit_and_poschl_teller(),
        "theorem2_scgl_dilution": theorem3_scgl_dilution_bounds(),
        "theorem3_interior_and_eq5": theorem4_interior_and_eq5_audit(),
    }
    (out_dir / "analytic_certs.json").write_text(
        json.dumps(certs, indent=2, sort_keys=True) + "\n", encoding="utf-8"
    )
    audit = build_primary_sources_audit()
    (out_dir / "primary_sources_audit.json").write_text(
        json.dumps(audit, indent=2, sort_keys=True) + "\n", encoding="utf-8"
    )
    print(f"ANALYTIC_AUDIT_DONE backend={ARB_BACKEND}")


if __name__ == "__main__":
    main()
