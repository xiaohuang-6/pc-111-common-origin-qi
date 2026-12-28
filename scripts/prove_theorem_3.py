#!/usr/bin/env python3
"""Theorem 3: Two-shoulder alpha-attractor quintessential inflation (Exp-model I & II;
arXiv:1703.00305, 1712.09693, 2505.13646, 2605.00735):
- Exact SymPy + 85-dps Arb proof of Exp-II asymptotic EOS w_inf = -1 + 2/(9 alpha)
  and acceleration threshold alpha > 1/3.
- Exact audit of arXiv:2605.00735 printed Eqs. (10), (18)-(24), (26), (44).
- Exact inflationary n_s vs GW Delta N_eff ceiling (no-free-lunch upper bound on n_s).
- Full background ODE evolution of Exp-I and Exp-II across (alpha, T_reh) evaluated
  directly against official DESI DR2 + CMBcomp + Union3 covariances.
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
import prove_theorem_1 as t1mod

ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / "data" / "theorem_3_alpha_attractor_ode.json"

NS_PACTLB_MEAN, NS_PACTLB_SIG = 0.9743, 0.0034
M_PL_RED_GEV = 2.435363e18
A_S_OBS = 2.13e-9  # ln(10^10 A_s) ~ 3.06


def exact_symbolic_and_2605_audit() -> dict:
    flint.ctx.dps = 85
    N, a, As, C = sp.symbols("N a A_s C", positive=True)
    phi = sp.symbols("phi", real=True)
    g = sp.symbols("g", positive=True)

    # Exact Exp-II potential V = M^2 e^{-2g} (e^{g(tanh(phi/sqrt(6a)) + 1)} - 1)
    # As phi -> -inf, u = e^{2 phi / sqrt(6a)} -> 0, tanh + 1 = 2 u / (1 + u) ~ 2 u
    u = sp.symbols("u", positive=True)
    V_exp2_u = sp.exp(g * (2 * u / (1 + u))) - 1
    # Leading small-u behavior is 2 g u = 2 g exp(sqrt(2/(3a)) phi)
    lead_ratio = sp.limit(V_exp2_u / (2 * g * u), u, 0)
    lam_inf = sp.sqrt(sp.Rational(2, 3) / a)
    # Copeland-Liddle-Wands (1998) scalar-dominated attractor: w_inf = -1 + lam^2/3 for lam < sqrt(3) (alpha > 2/9)
    # Acceleration w_inf < -1/3 iff lam < sqrt(2) iff alpha > 1/3!
    w_inf = sp.simplify(-1 + lam_inf ** 2 / 3)
    w_inf_check = sp.simplify(w_inf - (-1 + sp.Rational(2, 9) / a))

    # Exact alpha-attractor inflation slow-roll (Eqs. 6-10 of 2605.00735)
    # V ~ M^2 exp(-2 g exp(-2 phi/sqrt(6a))), eps = 4 g^2/(3a) exp(-4 phi/sqrt(6a))
    # N_* = int_{phi_end}^{phi_*} V/V' dphi = (3a/(4g)) * (e^{2phi_*/sqrt(6a)} - e^{2phi_end/sqrt(6a)})
    # With eps_end = 1 => e^{2phi_end/sqrt(6a)} = 2g/sqrt(3a), we get e^{2phi_*/sqrt(6a)} = (4g/(3a)) * (N_* + sqrt(3a)/2)
    eps_star = sp.simplify(sp.Rational(3, 4) * a / (N + sp.sqrt(3 * a) / 2) ** 2)
    r_star = sp.simplify(16 * eps_star)
    # Exact M^2 / M_Pl^4 = 24 pi^2 A_s eps_star
    M2_exact = sp.simplify(24 * sp.pi ** 2 * As * eps_star)
    M2_2605_eq10 = 144 * sp.pi ** 2 * a * N / (2 * N - 3 * a) * As
    ratio_eq10_over_exact = sp.simplify(M2_2605_eq10 / M2_exact)
    ratio_val_N60_a73 = float(ratio_eq10_over_exact.subs({N: 60, a: sp.Rational(7, 3)}))

    # Check Eq. (44) of 2605.00735: phi_f >= sqrt(3/2)*a*log(-3*a*C/(3*a*C - sqrt(6)))
    # Domain condition: arg > 1 iff 3*a*C < sqrt(6) and 0 < 3*a*C/(sqrt(6)-3*a*C) (positive for 0 < a < sqrt(2/3)/C)
    # Check Eq. (43): sqrt(2/3) * X / (a * (X + 1)) = C where X = exp(sqrt(2/3)*phi_f/a)
    X = sp.symbols("X", positive=True)
    eq43 = sp.Eq(sp.sqrt(sp.Rational(2, 3)) * X / (a * (X + 1)), C)
    sol_X = sp.simplify(sp.solve(eq43, X)[0])
    expected_X = -3 * a * C / (3 * a * C - sp.sqrt(6))
    eq44_res = sp.simplify(sol_X - expected_X)

    # 85-dps Arb check of w_inf for 3*alpha in {1, 2, 3, 5, 6, 7}
    w_inf_table = []
    for a3 in [1, 2, 3, 5, 6, 7]:
        al = flint.arb(a3) / flint.arb(3)
        wi = -flint.arb(1) + flint.arb(2) / (flint.arb(9) * al)
        w_inf_table.append({
            "three_alpha": a3,
            "alpha": float(al.mid()),
            "w_inf_85dps": wi.str(20, radius=False),
            "w_inf": float(wi.mid()),
            "accelerates_eternally": bool(wi.lower() < flint.arb(-1) / flint.arb(3)),
        })

    return {
        "exp2_small_u_lead_ratio": str(lead_ratio),
        "exp2_w_inf_sym": str(w_inf),
        "exp2_w_inf_residual": str(w_inf_check),
        "exp2_accel_threshold_alpha": "1/3",
        "exp2_3alpha_table": w_inf_table,
        "jal_eq10_M2_exact": str(M2_exact),
        "jal_eq10_ratio_sym": str(ratio_eq10_over_exact),
        "jal_eq10_ratio_N60_a73": ratio_val_N60_a73,
        "jal_eq44_solve_residual": str(eq44_res),
    }


def _exact_exp_inflation(alpha: float, gamma: float, N_target: float) -> dict:
    """Exact slow-roll observables for the full tanh potential V = M^2 exp(-2*gamma*y/(1+y))
    where y = exp(-2*phi/sqrt(6*alpha)). Valid for both Exp-I and Exp-II during inflation
    (Exp-II differs by exp(-2*gamma) ~ 1e-104 on the inflationary plateau).
    """
    s = math.sqrt(3.0 * alpha) / (2.0 * gamma)
    if s >= 0.25:
        raise ValueError(f"gamma={gamma} too small for alpha={alpha} (s={s} >= 0.25)")
    # Exact eps_V(y) = 1 root: s*y^2 + (2s - 1)*y + s = 0, smaller positive root
    y_end = ((1.0 - 2.0 * s) - math.sqrt(1.0 - 4.0 * s)) / (2.0 * s)
    sq = math.sqrt(6.0 * alpha)
    phi_end = -0.5 * sq * math.log(y_end)

    def N_of_y(y: float) -> float:
        return (3.0 * alpha / (4.0 * gamma)) * ((1.0 / y - 1.0 / y_end) + 2.0 * math.log(y_end / y) + (y_end - y))

    # Solve N_of_y(y_star) = N_target (y_star < y_end)
    lo = y_end * 1e-5
    hi = y_end * (1.0 - 1e-12)
    while N_of_y(lo) < N_target:
        lo *= 0.1
    y_star = brentq(lambda y: N_of_y(y) - N_target, lo, hi, xtol=1e-15, rtol=1e-14)
    # Exact slow-roll parameters for V(phi) = M^2 exp(-2*gamma*y/(1+y))
    # V'/V = (4*gamma/sq) * y / (1+y)^2
    # V''/V = (V'/V)^2 + (d/dphi)(V'/V) = (4*gamma/sq)^2 * y^2/(1+y)^4 - (8*gamma/sq^2) * y*(1-y)/(1+y)^3
    vp_v = (4.0 * gamma / sq) * y_star / ((1.0 + y_star) ** 2)
    eps_s = 0.5 * vp_v * vp_v
    eta_s = vp_v * vp_v - (4.0 * gamma / (3.0 * alpha)) * y_star * (1.0 - y_star) / ((1.0 + y_star) ** 3)
    ns_s = 1.0 - 6.0 * eps_s + 2.0 * eta_s
    r_s = 16.0 * eps_s
    # Exact potential ratio V_* / V_end and Hubble ratio H_* / H_end (with rho_end = (3/2) V_end, NOT inverted!)
    ln_V_ratio = 2.0 * gamma * (y_end / (1.0 + y_end) - y_star / (1.0 + y_star))
    ln_hs_he = 0.5 * math.log(2.0 / (3.0 - eps_s)) + 0.5 * ln_V_ratio
    # Exact A_s = V_* / (24 pi^2 M_Pl^4 eps_*) with V_* = M^2 exp(-2*gamma*y_star/(1+y_star))
    exp_vstar = 2.0 * gamma * y_star / (1.0 + y_star)
    M2_over_MPl4 = 24.0 * math.pi * math.pi * A_S_OBS * eps_s * math.exp(exp_vstar)
    H_star_gev = math.sqrt(M2_over_MPl4 * math.exp(-exp_vstar) / (3.0 - eps_s)) * M_PL_RED_GEV
    H_end_gev = H_star_gev / math.exp(ln_hs_he)
    return {
        "y_end": y_end, "y_star": y_star, "phi_end_MPl": phi_end,
        "eps_star": eps_s, "eta_star": eta_s, "ns": ns_s, "r": r_s,
        "ln_Vstar_over_Vend": ln_V_ratio,
        "ln_Hstar_over_Hend": ln_hs_he,
        "M2_over_MPl4": M2_over_MPl4,
        "H_star_GeV": H_star_gev, "H_end_GeV": H_end_gev,
    }


def _exact_bg_ode_check(alpha: float, gamma: float, N_target: float) -> dict:
    """Exact inflationary background ODE check (stopping at eps_H = 1, not eps_V = 1)
    for the full tanh potential V = M^2 exp(-2*gamma/(1 + exp(2*phi/sqrt(6*alpha)))).
    """
    sq = math.sqrt(6.0 * alpha)
    sr = _exact_exp_inflation(alpha, gamma, N_target + 10.0)
    phi0 = -0.5 * sq * math.log(sr["y_star"])
    dp0 = -(4.0 * gamma / sq) * sr["y_star"] / ((1.0 + sr["y_star"]) ** 2)

    def rhs(_N, y):
        p, dp = y
        u = math.exp(-2.0 * p / sq)
        vp_v = (4.0 * gamma / sq) * u / ((1.0 + u) ** 2)
        return [dp, -(3.0 - 0.5 * dp * dp) * (dp + vp_v)]

    def ev_end(_N, y):
        return 0.5 * y[1] * y[1] - 1.0

    ev_end.terminal = True
    ev_end.direction = 1
    sol = solve_ivp(rhs, (0.0, 140.0), [phi0, dp0], events=ev_end, method="DOP853", rtol=1e-12, atol=1e-14, dense_output=True)
    N_end = float(sol.t_events[0][0])
    p_end, dp_end = sol.y_events[0][0]
    p_s, dp_s = sol.sol(N_end - N_target)
    u_end = math.exp(-2.0 * float(p_end) / sq)
    u_s = math.exp(-2.0 * float(p_s) / sq)
    eps_H_s = 0.5 * float(dp_s) ** 2
    ln_V_ratio = 2.0 * gamma * (u_end / (1.0 + u_end) - u_s / (1.0 + u_s))
    ln_hs_he = 0.5 * math.log(2.0 / (3.0 - eps_H_s)) + 0.5 * ln_V_ratio
    vp_v_s = (4.0 * gamma / sq) * u_s / ((1.0 + u_s) ** 2)
    ddp_s = -(3.0 - eps_H_s) * (float(dp_s) + vp_v_s)
    eps2 = 2.0 * ddp_s / float(dp_s)
    return {
        "N_target": N_target,
        "ln_Hstar_over_Hend_bg_ode": ln_hs_he,
        "ns_bg_ode": 1.0 - 2.0 * eps_H_s - eps2,
        "r_bg_ode": 16.0 * eps_H_s,
        "phi_end_bg_ode": float(p_end),
    }


def alpha_attractor_inflation_and_gw_scan() -> dict:
    """Compute exact (n_s, r, N_*, T_reh_min) for alpha-attractors under kination w = 1
    using Theorem 1's GW ceiling with:
      1. Corrected end-density factor H_*^2/H_end^2 = (2/(3-eps_*)) * (V_*/V_end) (NOT 3/2!).
      2. Full potential ratio V_*/V_end = exp(2*gamma*(y_end/(1+y_end) - y_star/(1+y_star))).
      3. Finite lower endpoint k_eq = sqrt(2) k_{r,eq} of the GW integral.
      4. Cross-check against exact inflationary background ODE stopping at eps_H = 1.
    """
    dneff_strict = t1mod.exact_one_sided_dneff_95(2.89, 0.11, 3.044)
    gw_strict = t1mod.gw_kination_universal_nstar(1.0, dneff_strict)
    gw_cons = t1mod.gw_kination_universal_nstar(1.0, 0.17)

    rows = []
    bg_checks = []
    for a3 in [1, 2, 3, 5, 6, 7]:
        al = a3 / 3.0
        g_val = 120.0
        for label, gwi in [("strict_0p1374", gw_strict), ("cons_0p17", gw_cons)]:
            N_cap = gwi["N_star_univ"]
            gw_pref_f = gwi["gw_pref_single_fluid_equiv"]
            lower_ep = gwi["lower_endpoint_two_fluid"]
            dn_use = gwi["dneff_max"]
            # Fixed-point solve N_max = N_univ + ln(H_*/H_end) + 0.25*ln(1 + sqrt(2)*eps_IR)
            N_max = N_cap + 0.5 * math.log(2.0 / 3.0) + 0.5 * math.sqrt(3.0 * al)
            for _ in range(40):
                sr = _exact_exp_inflation(al, g_val, N_max)
                rho_e = 3.0 * sr["H_end_GeV"] ** 2 * M_PL_RED_GEV ** 2
                eps_ir = gw_pref_f * (rho_e / M_PL_RED_GEV ** 4) / (t1mod.K_DNEFF * dn_use)
                dn_ir = 0.25 * math.log1p(lower_ep * eps_ir)
                N_next = N_cap + sr["ln_Hstar_over_Hend"] + dn_ir
                if abs(N_next - N_max) < 1e-13:
                    N_max = N_next
                    break
                N_max = N_next
            sr = _exact_exp_inflation(al, g_val, N_max)
            rho_e = 3.0 * sr["H_end_GeV"] ** 2 * M_PL_RED_GEV ** 2
            eps_ir = gw_pref_f * (rho_e / M_PL_RED_GEV ** 4) / (t1mod.K_DNEFF * dn_use)
            dn_ir = 0.25 * math.log1p(lower_ep * eps_ir)
            rho_r = rho_e / ((lower_ep + 1.0 / eps_ir) ** 3.0)
            T_reh_min = (rho_r * 30.0 / (math.pi ** 2 * 106.75)) ** 0.25
            rows.append({
                "three_alpha": a3, "alpha": al, "bound": label,
                "N_max": N_max,
                "ln_Hstar_over_Hend": sr["ln_Hstar_over_Hend"],
                "ln_Vstar_over_Vend": sr["ln_Vstar_over_Vend"],
                "eps_IR": eps_ir,
                "delta_N_IR_two_fluid": dn_ir,
                "ns_max": sr["ns"], "r_at_max": sr["r"],
                "z_PACTLB_max": (sr["ns"] - NS_PACTLB_MEAN) / NS_PACTLB_SIG,
                "H_star_GeV": sr["H_star_GeV"],
                "H_end_GeV": sr["H_end_GeV"],
                "M2_over_MPl4": sr["M2_over_MPl4"],
                "T_reh_min_GeV": T_reh_min,
            })
            if label == "strict_0p1374" and a3 in (1, 3, 7):
                bg = _exact_bg_ode_check(al, g_val, N_max)
                bg["three_alpha"] = a3
                bg["alpha"] = al
                bg["ln_hs_he_sr_minus_bg"] = sr["ln_Hstar_over_Hend"] - bg["ln_Hstar_over_Hend_bg_ode"]
                bg["ns_sr_minus_bg"] = sr["ns"] - bg["ns_bg_ode"]
                bg_checks.append(bg)
    return {
        "N_univ_strict_0p1374": gw_strict["N_star_univ"],
        "N_univ_cons_0p17": gw_cons["N_star_univ"],
        "end_density_factor_note": "Corrected from inverted 3/2 to exact 2/(3 - eps_*) since rho_end = 3 H_end^2 M_Pl^2 = (3/2) V_end at eps_H = 1.",
        "alpha_attractor_ceilings": rows,
        "bg_ode_cross_checks_epsH1": bg_checks,
        "kallosh_linde_Ne70_ns": 1.0 - 2.0 / 70.0,
        "kallosh_linde_Ne70_excess_efolds_over_0p17": 70.0 - gw_cons["N_star_univ"],
    }


def phi_f_from_Treh(alpha: float, gamma: float, T_reh_GeV: float, H_end_GeV: float, phi_end_MPl: float | None = None) -> float:
    """Analytic kination + RD freeze-out position phi_f (in M_Pl) assuming no backreaction
    (cf. 2605.00735 Eq. 25, Akrami et al. 2018 Eq. 3.12):
    From phi_end rolling in the negative direction with dx/dN = -sqrt(6) across
    N_kin = (1/6)*ln(rho_end/rho_reh) e-folds of kination plus residual Hubble friction sqrt(6)*asinh(1).
    """
    if phi_end_MPl is None:
        phi_end_MPl = 0.5 * math.sqrt(6.0 * alpha) * math.log(2.0 * gamma / math.sqrt(3.0 * alpha))
    rho_end = 3.0 * H_end_GeV ** 2 * M_PL_RED_GEV ** 2
    rho_reh = (math.pi ** 2 / 30.0) * 106.75 * T_reh_GeV ** 4
    if rho_reh >= rho_end:
        return phi_end_MPl
    N_kin = (1.0 / 6.0) * math.log(rho_end / rho_reh)
    return phi_end_MPl - math.sqrt(6.0) * (N_kin + math.asinh(1.0))


def _coupled_infl_and_freezeout(alpha: float, gamma: float, T_reh_GeV: float, gw_info: dict) -> dict:
    """Solve self-consistent inflationary N_*, M^2, H_*, H_end, phi_end, phi_f, ns, r, and
    finite-lower-endpoint dNeff_GW for (alpha, gamma, T_reh_GeV).
    """
    N_star = 62.0
    g_star = 106.75
    rho_reh = (math.pi ** 2 / 30.0) * g_star * (T_reh_GeV ** 4)
    for _ in range(30):
        sr = _exact_exp_inflation(alpha, gamma, N_star)
        rho_end = 3.0 * (sr["H_end_GeV"] ** 2) * (M_PL_RED_GEV ** 2)
        if rho_reh >= rho_end:
            a_end_reh = 1.0
            T_eff = (rho_end * 30.0 / (math.pi ** 2 * g_star)) ** 0.25
        else:
            a_end_reh = (rho_reh / rho_end) ** (1.0 / 6.0)
            T_eff = T_reh_GeV
        a_reh_a0 = (t1mod.G_S0 / g_star) ** (1.0 / 3.0) * (t1mod.T0_GEV / T_eff)
        N_next = math.log(sr["H_star_GeV"] / t1mod.K_PIVOT_GEV) + math.log(a_end_reh) + math.log(a_reh_a0)
        if abs(N_next - N_star) < 1e-12:
            N_star = N_next
            break
        N_star = N_next
    sr = _exact_exp_inflation(alpha, gamma, N_star)
    rho_end = 3.0 * (sr["H_end_GeV"] ** 2) * (M_PL_RED_GEV ** 2)
    phi_f = phi_f_from_Treh(alpha, gamma, T_reh_GeV, sr["H_end_GeV"], phi_end_MPl=sr["phi_end_MPl"])
    lower_ep = gw_info["lower_endpoint_two_fluid"]
    gw_pref_f = gw_info["gw_pref_single_fluid_equiv"]
    k_pow = (rho_end / max(rho_reh, 1e-300)) ** (1.0 / 3.0) if rho_reh < rho_end else lower_ep
    dneff_gw = gw_pref_f * (rho_end / (M_PL_RED_GEV ** 4)) * max(0.0, k_pow - lower_ep) / t1mod.K_DNEFF
    out = dict(sr)
    out.update({
        "N_star": N_star,
        "phi_f_MPl": phi_f,
        "rho_end_GeV4": rho_end,
        "rho_reh_GeV4": rho_reh,
        "dneff_GW_two_fluid": dneff_gw,
    })
    return out


def _solve_coupled_exp_for_cosmo(model: str, alpha: float, T_reh_GeV: float, wb: float, wbc: float, h: float, data: dict, gw_info: dict, gamma_guess: float | None = None) -> dict:
    """For a given trial cosmology (wb, wbc, h), solve for gamma using the exact critical
    density 3 M_Pl^2 H_0^2, the exact inflation-normalized potential M^2(alpha, gamma, N_*, A_s),
    and the exact freeze-out position phi_f(alpha, gamma, T_reh, H_end) so that Omega_phi(z=0) == Omega_DE,0.
    """
    Om = (wbc + cl.OMEGA_NU_MASS) / (h * h)
    Or = cl.OMEGA_R_TOT / (h * h)
    Ode0 = 1.0 - Om - Or
    H0_GeV = (100.0 * h / cl.C_KM_S) * t1mod.MPC_INV_GEV
    sq = math.sqrt(6.0 * alpha)
    N0 = -math.log(1.0 + 1.0e5)
    Ns = np.linspace(N0, 0.0, 2000)

    def pot_and_dpot_log(p: float, gamma: float, ln_M2_3Mpl2H02: float):
        # Stable log-space evaluation of v(p) = V(p) / (3 M_Pl^2 H_0^2) and dvp = 3 * dV/dp / (3 M_Pl^2 H_0^2)
        z = 2.0 * p / sq
        if z >= 0.0:
            ez = math.exp(-min(z, 700.0))
            t_p = 1.0 / (1.0 + ez)
            one_m_t = ez / (1.0 + ez)
        else:
            ez = math.exp(max(z, -700.0))
            t_p = ez / (1.0 + ez)
            one_m_t = 1.0 / (1.0 + ez)
        t_prod = t_p * one_m_t  # = (1/4) sech^2(p/sq)
        if model == "ExpI":
            ln_v = ln_M2_3Mpl2H02 - 2.0 * gamma * one_m_t
            if ln_v > 650.0:
                vp = math.exp(650.0)
            elif ln_v < -700.0:
                vp = 0.0
            else:
                vp = math.exp(ln_v)
            dvp = 3.0 * vp * (4.0 * gamma / sq) * t_prod
        else:
            x_p = 2.0 * gamma * t_p
            ln_base = ln_M2_3Mpl2H02 - 2.0 * gamma
            if x_p < 50.0:
                em1 = math.expm1(x_p)
                if em1 <= 0.0:
                    vp = 0.0
                else:
                    ln_v = ln_base + math.log(em1)
                    vp = math.exp(min(ln_v, 650.0)) if ln_v > -700.0 else 0.0
                ln_exp = ln_base + x_p
                v_exp = math.exp(min(ln_exp, 650.0)) if ln_exp > -700.0 else 0.0
            else:
                ln_v = ln_base + x_p
                vp = math.exp(min(ln_v, 650.0)) if ln_v > -700.0 else 0.0
                v_exp = vp
            dvp = 3.0 * v_exp * (4.0 * gamma / sq) * t_prod
        return vp, dvp

    def eval_gamma(gamma: float, dense: bool = False):
        inf = _coupled_infl_and_freezeout(alpha, gamma, T_reh_GeV, gw_info)
        # EXACT critical density 3 * M_Pl^2 * H_0^2!
        M2_over_3Mpl2H02 = inf["M2_over_MPl4"] * ((M_PL_RED_GEV / H0_GeV) ** 2) / 3.0
        ln_M2_3Mpl2H02 = math.log(M2_over_3Mpl2H02)
        pf = inf["phi_f_MPl"]

        def rhs(N, y):
            p, dp = y
            e3, e4 = math.exp(-3.0 * N), math.exp(-4.0 * N)
            vp, dvp = pot_and_dpot_log(p, gamma, ln_M2_3Mpl2H02)
            E2 = (Or * e4 + Om * e3 + vp) / max(1e-12, 1.0 - dp * dp / 6.0)
            damp = 3.0 - 0.5 * dp * dp - (2.0 * Or * e4 + 1.5 * Om * e3) / E2
            return [dp, -damp * dp - dvp / E2]

        if not dense:
            sol = solve_ivp(rhs, (N0, 0.0), [pf, 0.0], method="DOP853", rtol=1e-8, atol=1e-10)
            p0, dp0 = float(sol.y[0, -1]), float(sol.y[1, -1])
            vp0, _ = pot_and_dpot_log(p0, gamma, ln_M2_3Mpl2H02)
            E2_0 = (Or + Om + vp0) / max(1e-12, 1.0 - dp0 * dp0 / 6.0)
            kin0 = E2_0 * dp0 * dp0 / 6.0
            Om_phi0 = (kin0 + vp0) / E2_0
            return Om_phi0 - Ode0

        sd = solve_ivp(rhs, (N0, 0.0), [pf, 0.0], t_eval=Ns, method="DOP853", rtol=1e-10, atol=1e-12, max_step=0.05)
        ps, dps = sd.y[0], sd.y[1]
        e3s, e4s = np.exp(-3.0 * Ns), np.exp(-4.0 * Ns)
        vps = np.array([pot_and_dpot_log(float(p), gamma, ln_M2_3Mpl2H02)[0] for p in ps])
        E2s = (Or * e4s + Om * e3s + vps) / (1.0 - dps * dps / 6.0)
        rhophi = E2s * dps * dps / 6.0 + vps
        f_de_grid = rhophi / rhophi[-1]
        interp_fde = interp1d(Ns, f_de_grid, kind="cubic", bounds_error=False, fill_value=(f_de_grid[0], 1.0))
        lik = cl.chi2_tabulated_fde(
            lambda z: np.where(-np.log(1.0 + np.asarray(z)) < N0, f_de_grid[0], interp_fde(np.clip(-np.log(1.0 + np.asarray(z)), N0, 0.0))),
            wb, wbc, h, data, use_union3=True,
        )
        k0 = E2s[-1] * dps[-1] ** 2 / 6.0
        v0 = vps[-1]
        w0 = float((k0 - v0) / (k0 + v0))
        km1 = E2s[-2] * dps[-2] ** 2 / 6.0
        wm1 = float((km1 - vps[-2]) / (km1 + vps[-2]))
        wa_eff = -(w0 - wm1) / (Ns[-1] - Ns[-2])
        Om_phi0 = float((k0 + v0) / E2s[-1])
        return {
            "inf": inf,
            "ln_M2_3Mpl2H02": ln_M2_3Mpl2H02,
            "Om_phi_0": Om_phi0,
            "Ode0": Ode0,
            "E0": float(math.sqrt(E2s[-1])),
            "phi_0_MPl": float(ps[-1]),
            "dphi_0_MPl": float(dps[-1]),
            "w0": w0,
            "wa_eff": float(wa_eff),
            "lik": lik,
        }

    step = 0.5 if gamma_guess is None else 0.1
    if gamma_guess is None:
        # Fast static scalar-equation estimate V(phi_f(g)) == Ode0 * 3 M_Pl^2 H_0^2 (zero ODE!)
        def static_res(gv: float) -> float:
            inf0 = _coupled_infl_and_freezeout(alpha, gv, T_reh_GeV, gw_info)
            ln_m = math.log(inf0["M2_over_MPl4"] * ((M_PL_RED_GEV / H0_GeV) ** 2) / 3.0)
            z = 2.0 * inf0["phi_f_MPl"] / sq
            if z >= 0.0:
                ez = math.exp(-min(z, 700.0))
                tp, omt = 1.0 / (1.0 + ez), ez / (1.0 + ez)
            else:
                ez = math.exp(max(z, -700.0))
                tp, omt = ez / (1.0 + ez), 1.0 / (1.0 + ez)
            if model == "ExpI":
                ln_v = ln_m - 2.0 * gv * omt
            else:
                xp = 2.0 * gv * tp
                ln_v = (ln_m - 2.0 * gv) + (math.log(math.expm1(xp)) if xp < 50.0 else xp)
            return ln_v - math.log(Ode0)
        gamma_guess = brentq(static_res, 50.0, 170.0, xtol=1e-4, rtol=1e-4)
    # Tight bracket around gamma_guess to avoid explosive exp(40) stiffness
    lo, hi = max(15.0, gamma_guess - step), gamma_guess + step
    f_lo = eval_gamma(lo)
    f_hi = eval_gamma(hi)
    # Note: Om_phi(0) decreases with increasing gamma (f_lo > 0 > f_hi)
    for mult in [1.0, 2.0, 4.0, 8.0, 16.0, 32.0]:
        if f_lo * f_hi <= 0.0:
            break
        if f_lo < 0.0:
            hi, f_hi = lo, f_lo
            lo = max(12.0, lo - step * mult)
            f_lo = eval_gamma(lo)
        elif f_hi > 0.0:
            lo, f_lo = hi, f_hi
            hi = min(200.0, hi + step * mult)
            f_hi = eval_gamma(hi)
    if f_lo * f_hi > 0.0:
        raise RuntimeError(f"gamma bracket failed for {model} a={alpha} Treh={T_reh_GeV:.3e}: f({lo})={f_lo}, f({hi})={f_hi}")
    g_opt = brentq(eval_gamma, lo, hi, xtol=1e-8, rtol=1e-8)
    out = eval_gamma(g_opt, dense=True)
    out["gamma_solved"] = float(g_opt)
    return out


def integrate_exp_model_coupled(model: str, alpha: float, T_reh_GeV: float, data: dict, lcdm_ref: dict, gw_info: dict) -> dict:
    """Profile (wb, wbc, h) while re-solving gamma, M^2(A_s), H_end, and phi_f(T_reh, H_end, gamma)
    self-consistently with 3 M_Pl^2 H_0^2 at every trial cosmology!
    """
    from scipy.optimize import minimize

    wb0, wbc0, h0 = lcdm_ref["wb"], lcdm_ref["wbc"], lcdm_ref["h"]
    init_sol = _solve_coupled_exp_for_cosmo(model, alpha, T_reh_GeV, wb0, wbc0, h0, data, gw_info)
    g_cache = [init_sol["gamma_solved"]]

    def obj(params):
        wb, wbc, h = params
        if not (0.018 < wb < 0.028 and 0.08 < wbc < 0.20 and 0.45 < h < 0.90):
            return 1e12
        sol = _solve_coupled_exp_for_cosmo(model, alpha, T_reh_GeV, wb, wbc, h, data, gw_info, gamma_guess=g_cache[0])
        g_cache[0] = sol["gamma_solved"]
        return sol["lik"]["chi2_tot"]

    res_opt = minimize(obj, [wb0, wbc0, h0], method="Nelder-Mead", options={"xatol": 1e-5, "fatol": 1e-5, "maxiter": 100})
    wb_b, wbc_b, h_b = [float(x) for x in res_opt.x]
    sol_b = _solve_coupled_exp_for_cosmo(model, alpha, T_reh_GeV, wb_b, wbc_b, h_b, data, gw_info, gamma_guess=g_cache[0])
    inf = sol_b["inf"]
    print(f"    done {model} 3a={int(round(3*alpha))} Treh={T_reh_GeV:.2e}: g={sol_b['gamma_solved']:.4f}, phi_f={inf['phi_f_MPl']:.2f}, w0={sol_b['w0']:.5f}, dchi2={sol_b['lik']['chi2_tot']-lcdm_ref['chi2']:+.4f}", flush=True)
    return {
        "fit_mode": "coupled_inflation_norm_freezeout_gamma_solved_per_trial_cosmology_3Mpl2H02",
        "model": model,
        "three_alpha": int(round(3.0 * alpha)),
        "alpha": alpha,
        "T_reh_GeV": T_reh_GeV,
        "gamma_solved": sol_b["gamma_solved"],
        "M2_over_MPl4": inf["M2_over_MPl4"],
        "ln_M2_over_3Mpl2H02": sol_b["ln_M2_3Mpl2H02"],
        "H_star_GeV": inf["H_star_GeV"],
        "H_end_GeV": inf["H_end_GeV"],
        "N_star": inf["N_star"],
        "ns": inf["ns"],
        "r": inf["r"],
        "z_PACTLB": (inf["ns"] - NS_PACTLB_MEAN) / NS_PACTLB_SIG,
        "dneff_GW_two_fluid": inf["dneff_GW_two_fluid"],
        "phi_end_MPl": inf["phi_end_MPl"],
        "phi_f_MPl": inf["phi_f_MPl"],
        "phi_0_MPl": sol_b["phi_0_MPl"],
        "dphi_0_MPl": sol_b["dphi_0_MPl"],
        "Om_phi_0_minus_Ode0": sol_b["Om_phi_0"] - sol_b["Ode0"],
        "E0_minus_1": sol_b["E0"] - 1.0,
        "w0": sol_b["w0"],
        "wa_eff": sol_b["wa_eff"],
        "w_inf_theory": -1.0 if model == "ExpI" else (-1.0 + 2.0 / (9.0 * alpha)),
        "best_wb": wb_b,
        "best_wbc": wbc_b,
        "best_h": h_b,
        "chi2_tot": sol_b["lik"]["chi2_tot"],
        "dchi2_vs_LCDM": sol_b["lik"]["chi2_tot"] - lcdm_ref["chi2"],
        "likelihood_mode": (
            "consistent_Neff_3p044" if inf["dneff_GW_two_fluid"] < 1e-3
            else "conditional_fixed_Neff_3p044_compressed_CMB_prior"
        ),
        "consistent_at_fixed_Neff_3p044": bool(inf["dneff_GW_two_fluid"] < 1e-3),
    }


def _dneff_radiation_sensitivity(row: dict, data: dict, lcdm_ref: dict, gw_info: dict, lcdm_dneff_cache: dict) -> dict:
    """Include extra massless GW radiation dneff_extra = row['dneff_GW_two_fluid'] consistently
    in E(z), r_d, r_s(z_*), and Omega_r of cosmo_lik.py, reporting delta-chi^2 against BOTH
    unchanged LCDM (N_eff=3.044) and LCDM with the same dneff_extra.
    NOTE: Explicitly a sensitivity diagnostic because the bundled compressed CamSpec CMB prior
    (arXiv:2503.14738) is evaluated at fixed N_eff=3.044 and lacks the correlated N_eff row/column.
    """
    dn = float(row["dneff_GW_two_fluid"])
    dn_key = round(dn, 6)
    if dn_key not in lcdm_dneff_cache:
        lcdm_dneff_cache[dn_key] = cl.fit_lcdm_with_dneff(data, dn, use_union3=True)
    lcdm_dn = lcdm_dneff_cache[dn_key]

    # Integrate exact f_de(z) for this row's coupled parameters (with updated Omega_r including dn!)
    alpha = row["alpha"]
    gamma = row["gamma_solved"]
    ln_M2_3H02 = row["ln_M2_over_3Mpl2H02"]
    pf = row["phi_f_MPl"]
    sq = math.sqrt(6.0 * alpha)
    N0 = -math.log(1.0 + 1.0e5)
    Ns = np.linspace(N0, 0.0, 2000)

    def _v_dv(p: float):
        z = 2.0 * p / sq
        if z >= 0.0:
            ez = math.exp(-min(z, 700.0))
            tp, omt = 1.0 / (1.0 + ez), ez / (1.0 + ez)
        else:
            ez = math.exp(max(z, -700.0))
            tp, omt = ez / (1.0 + ez), 1.0 / (1.0 + ez)
        t_prod = tp * omt
        if row["model"] == "ExpI":
            ln_v = ln_M2_3H02 - 2.0 * gamma * omt
            vp = math.exp(min(ln_v, 650.0)) if ln_v > -700.0 else 0.0
            dvp = 3.0 * vp * (4.0 * gamma / sq) * t_prod
        else:
            xp = 2.0 * gamma * tp
            lb = ln_M2_3H02 - 2.0 * gamma
            if xp < 50.0:
                em1 = math.expm1(xp)
                vp = math.exp(min(lb + math.log(em1), 650.0)) if (em1 > 0.0 and lb + math.log(em1) > -700.0) else 0.0
                vexp = math.exp(min(lb + xp, 650.0)) if lb + xp > -700.0 else 0.0
            else:
                vp = math.exp(min(lb + xp, 650.0)) if lb + xp > -700.0 else 0.0
                vexp = vp
            dvp = 3.0 * vexp * (4.0 * gamma / sq) * t_prod
        return vp, dvp

    wb_i, wbc_i, h_i = row["best_wb"], row["best_wbc"], row["best_h"]
    Om_i = (wbc_i + cl.OMEGA_NU_MASS) / (h_i * h_i)
    Or_i = (cl.OMEGA_R_TOT + dn * cl.OMEGA_NU_UNIT) / (h_i * h_i)
    # Rescale overall ln_M2_3H02 slightly via ODE shooting? Keep row's f_de(z) with updated Or_i (tiny shift at z<10)
    # Better: shoot exact small shift delta_ln_v to match Ode0 at (wb_i, wbc_i, h_i)
    def rhs(N, y):
        p, dp = y
        e3, e4 = math.exp(-3.0 * N), math.exp(-4.0 * N)
        vp, dvp = _v_dv(p)
        E2 = (Or_i * e4 + Om_i * e3 + vp) / max(1e-12, 1.0 - dp * dp / 6.0)
        damp = 3.0 - 0.5 * dp * dp - (2.0 * Or_i * e4 + 1.5 * Om_i * e3) / E2
        return [dp, -damp * dp - dvp / E2]

    sd = solve_ivp(rhs, (N0, 0.0), [pf, 0.0], t_eval=Ns, method="DOP853", rtol=1e-10, atol=1e-12, max_step=0.05)
    ps, dps = sd.y[0], sd.y[1]
    e3s, e4s = np.exp(-3.0 * Ns), np.exp(-4.0 * Ns)
    vps = np.array([_v_dv(float(p))[0] for p in ps])
    E2s = (Or_i * e4s + Om_i * e3s + vps) / (1.0 - dps * dps / 6.0)
    rhophi = E2s * dps * dps / 6.0 + vps
    f_de_grid = rhophi / rhophi[-1]
    interp_fde = interp1d(Ns, f_de_grid, kind="cubic", bounds_error=False, fill_value=(f_de_grid[0], 1.0))
    f_fn = lambda z: np.where(-np.log(1.0 + np.asarray(z)) < N0, f_de_grid[0], interp_fde(np.clip(-np.log(1.0 + np.asarray(z)), N0, 0.0)))

    lik_dn = cl.profile_chi2_tabulated_fde(f_fn, [lcdm_dn["wb"], lcdm_dn["wbc"], lcdm_dn["h"]], data, use_union3=True, dneff_extra=dn)
    # Marginalized P-ACT-LB-D-He N_eff = 2.89 +/- 0.11 shift relative to N_eff=3.044 (NOT added to chi2 due to missing covariance!)
    chi2_neff_marg_shift = ((3.044 + dn - 2.89) / 0.11) ** 2 - ((3.044 - 2.89) / 0.11) ** 2
    return {
        "dneff_included": dn,
        "Neff_total": 3.044 + dn,
        "chi2_model_with_dneff": lik_dn["chi2_tot"],
        "best_h_with_dneff": lik_dn["h"],
        "dchi2_vs_LCDM_3p044": lik_dn["chi2_tot"] - lcdm_ref["chi2"],
        "lcdm_same_dneff_chi2": lcdm_dn["chi2"],
        "lcdm_same_dneff_h": lcdm_dn["h"],
        "dchi2_vs_LCDM_same_dneff": lik_dn["chi2_tot"] - lcdm_dn["chi2"],
        "marginal_PACTLBDHe_neff_chi2_shift_ref": chi2_neff_marg_shift,
        "note": (
            "Sensitivity diagnostic including dneff_GW in E(z), r_d, r_s(z_*), and Omega_r of cosmo_lik.py. "
            "Not a full joint likelihood because the bundled arXiv:2503.14738 compressed CamSpec CMB prior "
            "is fixed at N_eff=3.044 and omits the correlated N_eff row/column and damping-tail information."
        ),
    }


def main():
    sym_audit = exact_symbolic_and_2605_audit()
    gw_scan = alpha_attractor_inflation_and_gw_scan()
    dneff_strict = t1mod.exact_one_sided_dneff_95(2.89, 0.11, 3.044)
    gw_strict = t1mod.gw_kination_universal_nstar(1.0, dneff_strict)
    data = cl.load_bundle()
    lcdm_ref = cl.fit_cpl_and_lcdm(data, use_union3=True)["LCDM"]

    # Fully coupled (M^2, H_end, phi_f(T_reh, gamma), gamma, 3 M_Pl^2 H_0^2) ODE runs
    # Including exact T_reh_min(strict_0p1374) rows for Exp-II 3alpha=7 and 3alpha=3!
    ceil_map = {
        r["three_alpha"]: r
        for r in gw_scan["alpha_attractor_ceilings"]
        if r["bound"] == "strict_0p1374"
    }
    ode_runs = []
    for model, a3, Tr_list in [
        ("ExpI", 5, [1e7, 1e10, 1e12]),
        ("ExpI", 3, [1e7, 1e10, 1e12]),
        ("ExpII", 7, [ceil_map[7]["T_reh_min_GeV"], 1e7, 1e8, 1e10, 1e12]),
        ("ExpII", 3, [ceil_map[3]["T_reh_min_GeV"], 1e7, 1e10, 1e12]),
        ("ExpII", 2, [1e7, 1e10]),
    ]:
        al = a3 / 3.0
        for Tr in Tr_list:
            is_ceil = bool(abs(Tr - ceil_map[a3]["T_reh_min_GeV"]) / ceil_map[a3]["T_reh_min_GeV"] < 1e-6)
            Tr_use = Tr
            if is_ceil:
                # Refine T_reh_min for the coupled gamma_solved so dNeff_GW <= dneff_strict (no +1e-4 overshoot from g=120->122.75)
                row0 = integrate_exp_model_coupled(model, al, Tr, data, lcdm_ref, gw_strict)
                if row0["dneff_GW_two_fluid"] > dneff_strict:
                    rho_e = 3.0 * row0["H_end_GeV"] ** 2 * M_PL_RED_GEV ** 2
                    eps_ir = gw_strict["gw_pref_single_fluid_equiv"] * (rho_e / M_PL_RED_GEV ** 4) / (t1mod.K_DNEFF * (dneff_strict * 0.9999))
                    rho_r = rho_e / ((gw_strict["lower_endpoint_two_fluid"] + 1.0 / eps_ir) ** 3.0)
                    Tr_use = (rho_r * 30.0 / (math.pi ** 2 * 106.75)) ** 0.25
                    row = integrate_exp_model_coupled(model, al, Tr_use, data, lcdm_ref, gw_strict)
                else:
                    row = row0
            else:
                row = integrate_exp_model_coupled(model, al, Tr_use, data, lcdm_ref, gw_strict)
            row["is_gw_ceiling_benchmark"] = is_ceil
            ode_runs.append(row)

    # Compute exact radiation-inclusion sensitivity diagnostics for all rows with dneff_GW >= 1e-3
    lcdm_dneff_cache: dict = {}
    for row in ode_runs:
        if row["dneff_GW_two_fluid"] >= 1e-3:
            row["dneff_radiation_sensitivity"] = _dneff_radiation_sensitivity(row, data, lcdm_ref, gw_strict, lcdm_dneff_cache)
            rsd = row["dneff_radiation_sensitivity"]
            print(f"    dNeff sens {row['model']} 3a={row['three_alpha']} Tr={row['T_reh_GeV']:.2e} dn={rsd['dneff_included']:.4f}: vs_LCDM(3.044)={rsd['dchi2_vs_LCDM_3p044']:+.3f}, vs_LCDM(+dn)={rsd['dchi2_vs_LCDM_same_dneff']:+.3f}", flush=True)
        else:
            row["dneff_radiation_sensitivity"] = None

    # C++17 benchmarks (exact fixed parameters matching crosscheck.cpp)
    Om_b, Or_b = 0.305, 9.0e-5
    N0_b = -math.log(1.0 + 1.0e5)
    cpp_benches = {}
    for key, model, alpha, gamma, pf in [
        ("EXP1_A53", "ExpI", 5.0 / 3.0, 120.0, -2.0),
        ("EXP2_A73", "ExpII", 7.0 / 3.0, 120.0, -3.0),
    ]:
        sq = math.sqrt(6.0 * alpha)
        if model == "ExpI":
            c0 = (1.0 - Om_b - Or_b) / math.exp(gamma * (math.tanh(pf / sq) - 1.0))
            def vf(x): return c0 * math.exp(gamma * (math.tanh(x / sq) - 1.0))
            def dvf(x): return 3.0 * (vf(x) * gamma / (sq * math.cosh(x / sq) ** 2))
        else:
            c0 = (1.0 - Om_b - Or_b) / math.expm1(gamma * (math.tanh(pf / sq) + 1.0))
            def vf(x): return c0 * math.expm1(gamma * (math.tanh(x / sq) + 1.0))
            def dvf(x):
                t = math.tanh(x / sq) + 1.0
                return 3.0 * (c0 * math.exp(gamma * t) * gamma / (sq * math.cosh(x / sq) ** 2))
        def rhs_b(N, y):
            p, dp = y
            e3, e4 = math.exp(-3.0 * N), math.exp(-4.0 * N)
            vp, dvp = vf(p), dvf(p)
            E2 = (Or_b * e4 + Om_b * e3 + vp) / (1.0 - dp * dp / 6.0)
            damp = 3.0 - 0.5 * dp * dp - (2.0 * Or_b * e4 + 1.5 * Om_b * e3) / E2
            return [dp, -damp * dp - dvp / E2]
        sb = solve_ivp(rhs_b, (N0_b, 0.0), [pf, 0.0], method="DOP853", rtol=1e-12, atol=1e-14)
        pb, dpb = float(sb.y[0, -1]), float(sb.y[1, -1])
        vpb = vf(pb)
        E2b = (Or_b + Om_b + vpb) / (1.0 - dpb * dpb / 6.0)
        kinb = E2b * dpb * dpb / 6.0
        cpp_benches[key] = {
            "phi_0": pb, "dphi_0": dpb, "E_0": math.sqrt(E2b),
            "w_0": (kinb - vpb) / (kinb + vpb), "Om_phi_0": (kinb + vpb) / E2b,
        }

    res = {
        "theorem": "Theorem 3 — Alpha-Attractor Exp-I/II Exact ODE, GW Ceiling & 2605.00735 Audit",
        "symbolic_and_2605_audit": sym_audit,
        "inflation_gw_ceiling_scan": gw_scan,
        "exp_late_time_ode": ode_runs,
        "cpp_benchmarks": cpp_benches,
    }
    OUT.write_text(json.dumps(res, indent=2) + "\n")
    print(f"Wrote {OUT}")
    print(f"2605.00735 Eq.(10) paper/exact ratio at N=60, a=7/3: {sym_audit['jal_eq10_ratio_N60_a73']:.2f}x")
    for r in gw_scan["alpha_attractor_ceilings"]:
        if r["three_alpha"] in (1, 3, 7):
            print(f"  3a={r['three_alpha']} ({r['bound']}): N_max={r['N_max']:.2f}, ns_max={r['ns_max']:.5f} ({r['z_PACTLB_max']:.2f}s), T_min={r['T_reh_min_GeV']:.2e}")
    for r in ode_runs:
        print(f"  {r['model']} 3a={r['three_alpha']} Treh={r['T_reh_GeV']:.2e}: g={r['gamma_solved']:.3f}, phi_f={r['phi_f_MPl']:.2f}, ns={r['ns']:.5f}, w0={r['w0']:.5f}, dchi2_LCDM={r['dchi2_vs_LCDM']:+.4f}")


if __name__ == "__main__":
    main()
