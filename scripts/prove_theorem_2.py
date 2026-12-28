#!/usr/bin/env python3
"""Theorem 2: Exact canonical, stability, quantum-preheating, Dicke superradiance,
and fifth-force audit of Kaneta, Oda & Yoshimura (2025), arXiv:2503.02409v2
(PC-111 card source #3 / INSPIRE 2896671).

Proves:
1. Both-branch inflationary exclusion of V_chi = V_0 (chi/M_P)^2 exp(-gamma_chi chi/M_P)
   (printed PDF Eq. 2): right branch has exact no-go (eps_V < 1 everywhere for gamma_chi <= sqrt(2)
   while late-time acceleration requires gamma_chi < sqrt(2)); left branch under BK18 (r <= 0.036)
   forces n_s <= 0.96390 (-3.06 sigma below P-ACT-LB) at N_* = 57 (and <= 0.96231, -3.53 sigma at N_* = 55).
2. Equation-by-equation mathematical audit of printed PDF Eqs. (7), (9), (14), (21), (64)-(67),
   (91)-(93), (100), (104), (109)-(111) with SymPy, 85-dps Arb, and exact Dicke ODE integration.
3. Exact fifth-force / equivalence-principle (MICROSCOPE) & alpha-variation bound on |gamma_J|
   from the authors' own Eq. (14) mapping alpha_0 = sqrt(8 pi) gamma_J.
4. Exact late-time ODE evaluation of the right-branch tail vs DESI DR2 + CMBcomp + Union3.
"""
from __future__ import annotations

import json
import math
import sys
from pathlib import Path

import flint
import mpmath as mp
import numpy as np
import sympy as sp
from scipy.integrate import solve_ivp
from scipy.interpolate import interp1d
from scipy.optimize import brentq

sys.path.insert(0, str(Path(__file__).resolve().parent))
import cosmo_lik as cl

ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / "data" / "theorem_2_koy25_audit.json"

NS_PACTLB_MEAN, NS_PACTLB_SIG = 0.9743, 0.0034
R_BK18_LIM = 0.036


def koy_left_branch_sr(gval: float, Nstar: float) -> dict:
    """High-precision slow-roll (n_s, r) on left branch 0 < x < 2/g of V = V0 x^2 exp(-g x)."""
    mp.mp.dps = 60
    g = mp.mpf(gval)
    N = mp.mpf(Nstar)
    x_end = 2 / (g + mp.sqrt(2))
    xmax = 2 / g

    def N_left(xv):
        return (x_end - xv) / g - (2 / (g * g)) * mp.log((2 - g * xv) / (2 - g * x_end))

    a = x_end + mp.mpf("1e-12")
    b = xmax - mp.mpf("1e-15")
    while N_left(b) < N:
        b = xmax - (xmax - b) / 10
    for _ in range(200):
        m = (a + b) / 2
        if N_left(m) < N:
            a = m
        else:
            b = m
    xs = (a + b) / 2
    eps = mp.mpf("0.5") * (2 / xs - g) ** 2
    eta = 2 / (xs * xs) - 4 * g / xs + g * g
    ns = 1 - 6 * eps + 2 * eta
    r = 16 * eps
    return {"gamma_chi": float(g), "N_star": float(N), "x_star": float(xs), "x_end": float(x_end),
            "x_max": float(xmax), "ns": float(ns), "r": float(r), "z_PACTLB": float((ns - NS_PACTLB_MEAN) / NS_PACTLB_SIG)}


def inflation_exclusion_analysis() -> dict:
    x, g = sp.symbols("x g", positive=True)
    V = x ** 2 * sp.exp(-g * x)
    eps_sym = sp.simplify(sp.Rational(1, 2) * (sp.diff(V, x) / V) ** 2)
    eta_sym = sp.simplify(sp.diff(V, x, 2) / V)
    lam_sym = sp.simplify(-sp.diff(V, x) / V)
    eta_peak = sp.simplify(eta_sym.subs(x, 2 / g))
    # Verify N_left derivative dN/dx = V/V' = x/(2 - g x)
    N_antideriv = -x / g - (2 / g ** 2) * sp.log(2 - g * x)
    dN_check = sp.simplify(sp.diff(N_antideriv, x) - V / sp.diff(V, x))
    assert dN_check == 0

    # Right branch no-go: for x > 2/g, 0 < g - 2/x < g => sup eps = g^2/2.
    # Graceful exit (eps = 1 reachable on x > 2/g) requires g > sqrt(2).
    # Copeland-Liddle-Wands (1998) late-time acceleration (w_inf < -1/3) requires lim lam = g < sqrt(2).
    # Disjoint!

    # Left branch exact BK18 boundary r = 0.036 across N_* = 50..65
    bk18_boundary = []
    for Ns in [50.0, 55.0, 57.0, 57.5, 60.0, 62.0, 65.0]:
        ga, gb = 0.02, 0.30
        for _ in range(70):
            gm = 0.5 * (ga + gb)
            if koy_left_branch_sr(gm, Ns)["r"] > R_BK18_LIM:
                ga = gm
            else:
                gb = gm
        b_pt = koy_left_branch_sr(gb, Ns)
        # Also verify monotonicity: scan g >= g_min to confirm max(ns) occurs at r = 0.036
        scan_pts = [koy_left_branch_sr(gb + i * 0.005, Ns) for i in range(40)]
        max_ns_bk18 = max(scan_pts, key=lambda d: d["ns"])
        # Global max ns (unconstrained by r)
        g_grid = [0.005 + i * 0.005 for i in range(50)]
        max_ns_all = max((koy_left_branch_sr(gv, Ns) for gv in g_grid), key=lambda d: d["ns"])
        bk18_boundary.append({
            "N_star": Ns,
            "gamma_min_BK18": gb,
            "ns_at_r036": b_pt["ns"],
            "r_at_bound": b_pt["r"],
            "z_PACTLB_at_r036": b_pt["z_PACTLB"],
            "max_ns_under_BK18": max_ns_bk18["ns"],
            "max_ns_unconstrained": max_ns_all["ns"],
            "r_at_unconstrained_max_ns": max_ns_all["r"],
        })

    # Sample left-branch curve at N_* = 55 for plotting/tables
    sample_55 = [koy_left_branch_sr(gv, 55.0) for gv in [0.001, 0.05, 0.10, 0.1151, 0.15, 0.20, 0.30, 0.50]]
    return {
        "eps_sym": str(eps_sym),
        "eta_sym": str(eta_sym),
        "lambda_sym": str(lam_sym),
        "eta_peak_sym": str(eta_peak),
        "dN_left_residual": str(dN_check),
        "right_branch_no_go_sqrt2": math.sqrt(2.0),
        "assumptions": {
            "potential": "Printed Eq. (2) V_chi = V_0 (chi/M_P)^2 exp(-gamma_chi chi/M_P) in the Einstein frame",
            "graceful_exit": "Standard single-field canonical slow-roll exit eps_V = 1 (no auxiliary waterfall or modified kinetic term)",
            "right_branch_tracking": "Copeland-Liddle-Wands (1998) asymptotic exponential tail acceleration w_inf < -1/3 iff gamma_chi < sqrt(2)",
            "left_branch_reheating": "Harmonic well V_HO = (V_0/M_P^2) chi^2 implies w_reh = 0 and standard horizon matching N_* <= 57.5; non-harmonic stiff reheating (e.g. N_* = 60-65) softens the P-ACT-LB tilt pull to -2.42 to -1.52 sigma",
            "branch_connectivity": "Left-branch inflation (0 < x < 2/gamma_chi) rolls toward the minimum x = 0, not across the maximum x = 2/gamma_chi onto the right-branch tail (x > 2/gamma_chi); any right-branch ODE check is a separate matched-gamma shape benchmark",
        },
        "bk18_boundary_by_Nstar": bk18_boundary,
        "sample_curve_N55": sample_55,
    }


def quantum_and_dicke_audit() -> dict:
    """Exact algebraic + 85-dps Arb + ODE checks of KOY25 printed PDF Eqs. (7), (9), (14),
    (21), (64)-(67), (91)-(93), (100), (104), (109)-(111).
    """
    flint.ctx.dps = 85
    mp.mp.dps = 80

    # 1. Trace-anomaly coupling Eq. (7) & (21) vs Appendix Eqs. (109)-(111) & Eq. (9) Gamma_B
    # App: S_int = -int (gamma_J chi / (2 M_P)) T, with T = -(b_A alpha_A / (8 pi)) F^2
    # => L_int = + (gamma_J b_A alpha_A / (16 pi M_P)) chi F^2 = - (gamma_J b_A alpha_A / (8 pi M_P)) chi (E^2 - B^2)
    # Note: Eq. (7) writes (gamma_J b_A alpha_A^2 / (8 pi M_P)) chi F^{A(1)} F^{A(2)} (extra alpha_A and factor of 2!)
    # Decay width for L = (g_eff/4) chi F^2 into two massless gauge bosons (2 polarizations, sym factor 1/2):
    # Gamma = g_eff^2 m^3 / (64 pi). Here g_eff = 4 * (gamma_J b_A alpha_A / (16 pi M_P)) = gamma_J b_A alpha_A / (4 pi M_P).
    # => Gamma_exact = gamma_J^2 (b_A alpha_A / (8 pi))^2 * m^3 / (16 pi M_P^2)
    # KOY25 Eq. (9): Gamma_B = gamma_J^2 (sum b_A alpha_A / (8 pi))^2 * m^3 / (16 pi^2 M_P^2)
    # Ratio Gamma_exact / Gamma_B_eq9 = pi (exact!).
    gamma_J, bA, alA, mchi, MP = sp.symbols("gamma_J b_A alpha_A m_chi M_P", positive=True)
    g_eff = 4 * (gamma_J * bA * alA / (16 * sp.pi * MP))
    gamma_exact = sp.simplify(g_eff ** 2 * mchi ** 3 / (64 * sp.pi))
    gamma_eq9 = gamma_J ** 2 * (bA * alA / (8 * sp.pi)) ** 2 * mchi ** 3 / (16 * sp.pi ** 2 * MP ** 2)
    gamma_ratio = sp.simplify(gamma_exact / gamma_eq9)

    # 2. Check Re<delta V_chi> sign claim after Eq. (67):
    # Eq. (67): <delta V_chi> = -i * (1/6) M_P^4 (z/z0)^6 ln(1 + E_2)
    # => Re<delta V_chi> = + (1/6) M_P^4 (z/z0)^6 Im ln(1 + E_2)
    # with E_2 = tilde_chi^2 * (exp(-2 i u) - 1 + 2 i u), u = Delta omega_k * t.
    # Small-u expansion: Im E_2 = tilde_chi^2 * (2 u - sin 2u) > 0 for ALL u > 0!
    u_sym = sp.symbols("u", positive=True)
    re_e2_small = sp.series(sp.cos(2 * u_sym) - 1, u_sym, 0, 5).removeO()
    im_e2_small = sp.series(2 * u_sym - sp.sin(2 * u_sym), u_sym, 0, 5).removeO()
    sign_tests = []
    for uval in [0.05, 0.25, 0.5, 1.0, 2.0, 3.0, 4.0]:
        u = mp.mpf(uval)
        e2 = mp.mpf("0.01") * (mp.exp(-2j * u) - 1 + 2j * u)
        im_ln = mp.im(mp.log(1 + e2))
        sign_tests.append({
            "u": uval,
            "Re_E2_norm": float(mp.re(e2) / mp.mpf("0.01")),
            "Im_E2_norm": float(mp.im(e2) / mp.mpf("0.01")),
            "Im_ln_1pE2_tc2_0p01": float(im_ln),
            "Re_deltaV_positive": bool(im_ln > 0),
        })
    # Arb 85-dps certificate at u = 1/2, tilde_chi^2 = 1/100
    u_arb = flint.arb("0.5")
    e2_arb = flint.arb("0.01") * (flint.acb(0, -2 * u_arb).exp() - 1 + flint.acb(0, 2 * u_arb))
    im_ln_arb = (1 + e2_arb).log().imag

    # 3. Check Eq. (68) vs Eq. (104) for |E_2|^2:
    # Exact from E_2 = tc * (e^{-2iu} - 1 + 2iu): |E_2|^2 / tc^2 = 2(1 - cos 2u) - 4 u sin 2u + 4 u^2
    # Eq. (68) gives sqrt of this (exact!).
    # Eq. (104) prints 4 tc^2 |1 - 2 cos 2u + 2 dw (dw - sin 2u)| (missing t in dw, extra 2 on cos 2u, factor 4 vs 2!).
    exact_mod2 = sp.expand(sp.simplify((sp.cos(2 * u_sym) - 1) ** 2 + (2 * u_sym - sp.sin(2 * u_sym)) ** 2))
    eq68_mod2 = 2 * (1 - sp.cos(2 * u_sym)) - 4 * u_sym * sp.sin(2 * u_sym) + 4 * u_sym ** 2
    eq68_res = sp.simplify(exact_mod2 - eq68_mod2)
    # Evaluate Eq. (104) literal (with dw = u/t set to t=1) at u = 0.01 (exact -> 4 u^4 = 4e-8, Eq.104 -> 4*|1 - 2 + 0| = 4!)
    eq104_at_0p01 = 4.0 * abs(1.0 - 2.0 * math.cos(0.02) + 2.0 * 0.01 * (0.01 - math.sin(0.02)))
    exact_at_0p01 = float(exact_mod2.subs(u_sym, 0.01))

    # 4. Check Eq. (91) matrix element & Eq. (93) delayed time by direct Dicke ODE integration
    def run_dicke_py(J: int):
        dim = 2 * J + 1
        P = np.zeros(dim, dtype=float)
        P[-1] = 1.0
        Ms = np.arange(-J, J + 1, dtype=float)
        c_out = (J + Ms) * (J - Ms + 1)
        c_in = np.zeros(dim, dtype=float)
        c_in[:-1] = c_out[1:]

        def rhs(_tau, y):
            dy = -c_out * y
            dy[:-1] += c_in[:-1] * y[1:]
            return dy

        tau_end = 1.2 * math.log(2 * J + 1) / float(J)
        ts = np.linspace(0.0, tau_end, 4001)
        sol = solve_ivp(rhs, (0.0, tau_end), P, t_eval=ts, method="DOP853", rtol=1e-11, atol=1e-13)
        # Flux I/J^2 = -(1/J^2) sum_M M dP_M/dtau
        fluxes = np.array([-np.sum(Ms * rhs(t, sol.y[:, i])) / (J * J) for i, t in enumerate(ts)])
        idx = int(np.argmax(fluxes))
        # Also test quadratic refinement around peak
        tp = float(ts[idx])
        if 0 < idx < len(ts) - 1:
            y0, y1, y2 = fluxes[idx - 1], fluxes[idx], fluxes[idx + 1]
            dt = ts[1] - ts[0]
            tp += 0.5 * dt * (y0 - y2) / (y0 - 2.0 * y1 + y2)
        Ns = 2 * J
        t_pred_correct = math.log(Ns) / float(Ns)  # in units of 1/Gamma_B
        t_pred_eq93 = math.log(Ns) / float(Ns * Ns)  # Eq. (93) double-counts N_s!
        return {
            "J": J, "N_s": Ns,
            "tau_peak_ode": tp,
            "peak_flux_norm": float(fluxes[idx]),
            "tau_pred_lnNs_over_Ns": t_pred_correct,
            "tau_pred_eq93_lnNs_over_Ns2": t_pred_eq93,
            "ratio_ode_to_correct": tp / t_pred_correct,
            "ratio_ode_to_eq93": tp / t_pred_eq93,
            "final_prob_sum": float(np.sum(sol.y[:, -1])),
            "final_P_minusJ": float(sol.y[0, -1]),
        }

    dicke_runs = [run_dicke_py(J) for J in [10, 25, 50, 100]]

    # 5. Fifth-force / equivalence principle & charge-free Cassini PPN bounds on |gamma_J| via Eq. (14):
    #    In KOY25 Eq. (12)-(14), A^2(chi) = exp(-alpha_0 chi / (sqrt(8 pi) M_P)), so
    #    A(chi) = exp(-gamma_J chi / (2 M_P)) = exp(-(gamma_J / sqrt(2)) varphi) with canonical DEF field varphi = chi / (sqrt(2) M_P).
    #    (a) Charge-assumption-free Cassini PPN bound (Bertotti et al. 2003, Nature 425, 374):
    #        For a universal conformal coupling to the full trace T = g_{mu nu} T^{mu nu} (no EP violation),
    #        |gamma_PPN - 1| = 2 alpha_DEF^2 / (1 + alpha_DEF^2) < 2.3e-5 => |alpha_DEF| < 3.39e-3 => |gamma_J| < 4.80e-3.
    gamma_ppn_lim = 2.3e-5
    alpha_def_cassini_max = math.sqrt(gamma_ppn_lim / (2.0 - gamma_ppn_lim))
    gamma_J_cassini_max = math.sqrt(2.0) * alpha_def_cassini_max

    #    (b) Illustrative order-of-magnitude MICROSCOPE EP estimate (Touboul et al. 2022, PRL 129, 121102):
    #        Only applies if the scalar couples specifically to the gauge trace anomaly (as in Eq. 110) without
    #        canceling quark/lepton mass couplings, and remains unscreened at m_eff ~ H_0.
    #        Uses Damour & Donoghue (2010, PRD 82, 084033) Eq. (51) semi-empirical dilaton-charge formula
    #        Q'_mhat(A, Z) = 0.093 - 0.036/A^{1/3} - 0.020 ((A-2Z)/A)^2 - 1.4e-4 Z(Z-1)/A^{4/3}
    #        for representative isotopes Ti-48 (Z=22) and Pt-195 (Z=78), giving d_g = gamma_J / sqrt(2) and
    #        |eta(Ti, Pt)| ~ d_g^2 (1 - Q'_mhat,E) |Q'_mhat(Pt) - Q'_mhat(Ti)| (with Q'_mhat,E ~ 0.08).
    def q_mhat_dd10(A: float, Z: float) -> float:
        return 0.093 - 0.036 / (A ** (1.0 / 3.0)) - 0.020 * (((A - 2.0 * Z) / A) ** 2) - 1.4e-4 * Z * (Z - 1.0) / (A ** (4.0 / 3.0))

    def q_e_dd10(A: float, Z: float) -> float:
        return (-1.4 + 8.2 * Z / A + 7.7 * Z * (Z - 1.0) / (A ** (4.0 / 3.0))) * 1e-4

    q_ti = q_mhat_dd10(48.0, 22.0)
    q_pt = q_mhat_dd10(195.0, 78.0)
    dq_mhat = abs(q_pt - q_ti)
    dq_e = abs(q_e_dd10(195.0, 78.0) - q_e_dd10(48.0, 22.0))
    eta_lim = 5.0e-15  # conservative 95% CL magnitude from Touboul et al. 2022 PRL 129, 121102
    one_minus_qe = 0.92
    dg_dd10_max = math.sqrt(eta_lim / (one_minus_qe * dq_mhat))
    gamma_J_ep_dd10_max = math.sqrt(2.0) * dg_dd10_max
    # Also retain sensitivity check under the earlier coarser illustrative pair (Q_g_avg=0.8, Delta_Q=2e-3, |d_g|=|gamma_J|/2)
    dg_max_alt = math.sqrt(eta_lim / (0.8 * 2.0e-3))
    gamma_J_ep_alt = 2.0 * dg_max_alt

    return {
        "KOY1_Gamma_exact_sym": str(gamma_exact),
        "KOY1_Gamma_eq9_over_exact": str(sp.simplify(1 / gamma_ratio)),
        "KOY1_Gamma_exact_over_eq9_ratio": float(gamma_ratio),
        "KOY2_re_e2_small_u": str(re_e2_small),
        "KOY2_im_e2_small_u": str(im_e2_small),
        "KOY2_sign_tests": sign_tests,
        "KOY2_arb_im_ln_u0p5": im_ln_arb.str(20, radius=False),
        "KOY2_arb_im_ln_u0p5_positive": bool(im_ln_arb.lower() > 0),
        "KOY3_eq68_residual": str(eq68_res),
        "KOY3_eq104_at_0p01_literal": eq104_at_0p01,
        "KOY3_exact_mod2_at_0p01": exact_at_0p01,
        "KOY4_dicke_master_eq_runs": dicke_runs,
        "KOY5_ep_bound_conservative": {
            "cassini_gamma_ppn_lim": gamma_ppn_lim,
            "alpha_def_cassini_max": alpha_def_cassini_max,
            "gamma_J_max_cassini_universal_charge_free": gamma_J_cassini_max,
            "eta_Ti_Pt_lim": eta_lim,
            "Q_mhat_Ti48_DD10": q_ti,
            "Q_mhat_Pt195_DD10": q_pt,
            "Delta_Q_mhat_Ti_Pt_DD10": dq_mhat,
            "Delta_Q_e_Ti_Pt_DD10": dq_e,
            "one_minus_Q_mhat_Earth": one_minus_qe,
            "d_g_max": dg_dd10_max,
            "gamma_J_max_from_eq14_gluon_coupling": gamma_J_ep_dd10_max,
            "alt_illustrative_Q0p8_dQ2e3_factor2_gamma_J_max": gamma_J_ep_alt,
            "note": (
                "Reports both (a) a nuclear-charge-free Cassini PPN bound for a universal conformal coupling "
                "to the full trace T (|gamma_J| < 4.80e-3), and (b) an illustrative order-of-magnitude "
                "MICROSCOPE EP estimate (|gamma_J| < 2.02e-6) strictly contingent on unscreened H0-mass "
                "propagation, pure QCD gauge-anomaly coupling without canceling quark/lepton mass terms "
                "(noting KOY25 states Eq. 14 holds for a single gauge field), and the semi-empirical "
                "Damour & Donoghue (2010) Eq. (51) dilaton charges for Ti-48 and Pt-195."
            ),
        },
        "KOY6_eq100_vs_eq67_coeff_ratio": float(math.sqrt(3.0) / 2.0 / (1.0 / 6.0)),
    }


def integrate_koy_late_time(gx: float, xf: float, data: dict, lcdm_ref: dict) -> dict:
    """Independently normalized right-branch shape fit of V(x) = c0 x^2 exp(-gx x) from z=1e5 to z=0.
    Re-solves c0 = V0 / (3 M_Pl^2 H0^2) to match Omega_DE,0 at every trial cosmology (wb, wbc, h).
    Note: left-branch inflation (0 < x < 2/gx) rolls to x = 0 and does not dynamically connect
    to this right-branch tail (x > 2/gx).
    """
    from scipy.optimize import minimize

    wb0, wbc0, h0 = lcdm_ref["wb"], lcdm_ref["wbc"], lcdm_ref["h"]
    N0 = -math.log(1.0 + 1.0e5)
    Ns = np.linspace(N0, 0.0, 2000)

    def solve_cosmo(wb: float, wbc: float, h: float):
        Om = (wbc + cl.OMEGA_NU_MASS) / (h * h)
        Or = cl.OMEGA_R_TOT / (h * h)
        Ode0 = 1.0 - Om - Or

        def shoot_res(c0: float):
            def rhs(N, y):
                p, dp = y
                e3, e4 = math.exp(-3.0 * N), math.exp(-4.0 * N)
                vp = c0 * p * p * math.exp(-gx * p)
                dvp = 3.0 * vp * (2.0 / p - gx)
                E2 = (Or * e4 + Om * e3 + vp) / (1.0 - dp * dp / 6.0)
                damp = 3.0 - 0.5 * dp * dp - (2.0 * Or * e4 + 1.5 * Om * e3) / E2
                return [dp, -damp * dp - dvp / E2]
            sol = solve_ivp(rhs, (N0, 0.0), [xf, 0.0], method="DOP853", rtol=1e-11, atol=1e-13, max_step=0.05)
            p, dp = sol.y[0, -1], sol.y[1, -1]
            vp = c0 * p * p * math.exp(-gx * p)
            E2 = (Or + Om + vp) / (1.0 - dp * dp / 6.0)
            kin = E2 * dp * dp / 6.0
            return (kin + vp) / E2 - Ode0

        c_init = Ode0 / (xf * xf * math.exp(-gx * xf))
        c_opt = brentq(shoot_res, 0.5 * c_init, 8.0 * c_init, xtol=1e-12, rtol=1e-12)

        def rhs_vec(N, y):
            p, dp = y
            e3, e4 = math.exp(-3.0 * N), math.exp(-4.0 * N)
            vp = c_opt * p * p * math.exp(-gx * p)
            dvp = 3.0 * vp * (2.0 / p - gx)
            E2 = (Or * e4 + Om * e3 + vp) / (1.0 - dp * dp / 6.0)
            damp = 3.0 - 0.5 * dp * dp - (2.0 * Or * e4 + 1.5 * Om * e3) / E2
            return [dp, -damp * dp - dvp / E2]

        sd = solve_ivp(rhs_vec, (N0, 0.0), [xf, 0.0], t_eval=Ns, method="DOP853", rtol=1e-11, atol=1e-13)
        ps, dps = sd.y[0], sd.y[1]
        e3s, e4s = np.exp(-3.0 * Ns), np.exp(-4.0 * Ns)
        vps = c_opt * ps * ps * np.exp(-gx * ps)
        E2s = (Or * e4s + Om * e3s + vps) / (1.0 - dps * dps / 6.0)
        rhophi = E2s * dps * dps / 6.0 + vps
        f_de_grid = rhophi / rhophi[-1]
        interp_fde = interp1d(Ns, f_de_grid, kind="cubic", bounds_error=False, fill_value=(f_de_grid[0], 1.0))
        lik = cl.chi2_tabulated_fde(
            lambda z: np.where(-np.log(1.0 + np.asarray(z)) < N0, f_de_grid[0], interp_fde(np.clip(-np.log(1.0 + np.asarray(z)), N0, 0.0))),
            wb, wbc, h, data, use_union3=True,
        )
        k0 = E2s[-1] * dps[-1] ** 2 / 6.0
        w0 = float((k0 - vps[-1]) / (k0 + vps[-1]))
        return lik, float(ps[-1]), float(dps[-1]), w0

    def obj(params):
        wb, wbc, h = params
        if not (0.018 < wb < 0.028 and 0.08 < wbc < 0.20 and 0.45 < h < 0.90):
            return 1e12
        return solve_cosmo(wb, wbc, h)[0]["chi2_tot"]

    res_opt = minimize(obj, [wb0, wbc0, h0], method="Nelder-Mead", options={"xatol": 1e-6, "fatol": 1e-6, "maxiter": 600})
    wb_b, wbc_b, h_b = [float(x) for x in res_opt.x]
    lik, p0, dp0, w0 = solve_cosmo(wb_b, wbc_b, h_b)
    return {
        "fit_mode": "independently_normalized_right_branch_shape_fit_reshot_per_trial_cosmology",
        "gamma_chi": gx, "x_f": xf, "x_0": p0, "dx_0": dp0,
        "w0": w0, "w_inf_asymptotic": -1.0 + gx * gx / 3.0 if gx < math.sqrt(3.0) else 0.0,
        "best_wb": wb_b, "best_wbc": wbc_b, "best_h": h_b,
        "chi2_tot": lik["chi2_tot"], "dchi2_vs_LCDM": lik["chi2_tot"] - lcdm_ref["chi2"],
    }


def main():
    infl = inflation_exclusion_analysis()
    q_audit = quantum_and_dicke_audit()
    data = cl.load_bundle()
    lcdm_ref = cl.fit_cpl_and_lcdm(data, use_union3=True)["LCDM"]

    gmin_55_row = [r for r in infl["bk18_boundary_by_Nstar"] if r["N_star"] == 55.0][0]
    gmin_55 = gmin_55_row["gamma_min_BK18"]
    # Compute actual inflation-normalized V(x=25) at gamma_chi = gmin_55 (to document the ~111-order rescaling!)
    s55_g = koy_left_branch_sr(gmin_55, 55.0)
    eps_55 = s55_g["r"] / 16.0
    V_star_55_MPl4 = 24.0 * math.pi * math.pi * 2.13e-9 * eps_55
    V_x25_infl_norm_MPl4 = V_star_55_MPl4 * ((25.0 / s55_g["x_star"]) ** 2) * math.exp(-gmin_55 * (25.0 - s55_g["x_star"]))
    infl["inflation_norm_at_right_branch_x25"] = {
        "gamma_chi": gmin_55,
        "x_star_left": s55_g["x_star"],
        "V_star_MPl4": V_star_55_MPl4,
        "V_at_x25_MPl4": V_x25_infl_norm_MPl4,
        "log10_rho_DE_over_V_x25": math.log10(1.0e-120 / V_x25_infl_norm_MPl4),
        "note": "With the inflationary A_s=2.13e-9 normalization, V(x=25) ~ 1.17e-9 M_Pl^4 (~111 orders above rho_DE,0). Right-branch shape fits rescale V0 separately and must not be joined with left-branch inflation as a single matched point.",
    }
    late_runs = []
    for gx, xf in [(gmin_55, 25.0), (0.115, 25.0), (0.5, 10.0), (1.0, 6.0), (1.4, 5.0)]:
        late_runs.append(integrate_koy_late_time(gx, xf, data, lcdm_ref))

    # C++17 benchmark (Om=0.305, Or=9e-5, gx=0.5, xf=10.0)
    Om_b, Or_b, gx_b, xf_b = 0.305, 9.0e-5, 0.5, 10.0
    c0_b = (1.0 - Om_b - Or_b) / (xf_b * xf_b * math.exp(-gx_b * xf_b))
    N0_b = -math.log(1.0 + 1.0e5)
    def rhs_b(N, y):
        p, dp = y
        e3, e4 = math.exp(-3.0 * N), math.exp(-4.0 * N)
        vp = c0_b * p * p * math.exp(-gx_b * p)
        dvp = 3.0 * vp * (2.0 / p - gx_b)
        E2 = (Or_b * e4 + Om_b * e3 + vp) / (1.0 - dp * dp / 6.0)
        damp = 3.0 - 0.5 * dp * dp - (2.0 * Or_b * e4 + 1.5 * Om_b * e3) / E2
        return [dp, -damp * dp - dvp / E2]
    sb = solve_ivp(rhs_b, (N0_b, 0.0), [xf_b, 0.0], method="DOP853", rtol=1e-12, atol=1e-14)
    pb, dpb = float(sb.y[0, -1]), float(sb.y[1, -1])
    vpb = c0_b * pb * pb * math.exp(-gx_b * pb)
    E2b = (Or_b + Om_b + vpb) / (1.0 - dpb * dpb / 6.0)
    kinb = E2b * dpb * dpb / 6.0
    cpp_bench = {
        "phi_0": pb, "dphi_0": dpb, "E_0": math.sqrt(E2b),
        "w_0": (kinb - vpb) / (kinb + vpb), "Om_phi_0": (kinb + vpb) / E2b,
    }

    res = {
        "theorem": "Theorem 2 — Kaneta-Oda-Yoshimura (arXiv:2503.02409v2) Exclusion & Preheating Audit",
        "inflation_and_right_branch_nogo": infl,
        "quantum_dicke_and_ep_audit": q_audit,
        "koy_late_time_ode": late_runs,
        "cpp_benchmark_KOY25_G05": cpp_bench,
    }
    OUT.write_text(json.dumps(res, indent=2) + "\n")
    print(f"Wrote {OUT}")
    for row in infl["bk18_boundary_by_Nstar"]:
        if row["N_star"] in (55.0, 57.0, 60.0):
            print(f"  KOY25 left N*={row['N_star']}: g_min={row['gamma_min_BK18']:.5f}, ns<={row['ns_at_r036']:.5f} ({row['z_PACTLB_at_r036']:.2f} sigma)")
    print(f"  Gamma_exact / Gamma_eq9 = {q_audit['KOY1_Gamma_exact_over_eq9_ratio']:.6f}")
    print(f"  Arb Im ln(1+E2) at u=0.5 = {q_audit['KOY2_arb_im_ln_u0p5']} (>0 => Re<dV> > 0!)")
    print(f"  Dicke J=100: ratio_to_lnNs/Ns = {q_audit['KOY4_dicke_master_eq_runs'][-1]['ratio_ode_to_correct']:.4f}, ratio_to_eq93 = {q_audit['KOY4_dicke_master_eq_runs'][-1]['ratio_ode_to_eq93']:.2f}")
    print(f"  Cassini charge-free bound |gamma_J| < {q_audit['KOY5_ep_bound_conservative']['gamma_J_max_cassini_universal_charge_free']:.4e}")
    print(f"  Illustrative DD10 EP bound |gamma_J| < {q_audit['KOY5_ep_bound_conservative']['gamma_J_max_from_eq14_gluon_coupling']:.4e}")


if __name__ == "__main__":
    main()
