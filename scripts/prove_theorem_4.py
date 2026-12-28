#!/usr/bin/env python3
"""Theorem 4: Universal Pole/KKLTI Attractor Classification, Mishra-Sahni Logarithmic-QI
(arXiv:2402.04316 Eq. 4.12 & Table 1 r-column swap) & Non-Flat Chaotic-QI (Eq. 4.8),
Exact Freeze-Out Phase Sensitivity Theorem, and Unified 5-Paradigm Common-Origin Trilemma.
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
from scipy.optimize import brentq

sys.path.insert(0, str(Path(__file__).resolve().parent))
import cosmo_lik as cl
import prove_theorem_1 as t1mod

ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / "data" / "theorem_4_trilemma_nonflat_logqi.json"

NS_PACTLB_MEAN, NS_PACTLB_SIG = 0.9743, 0.0034
R_BK18_LIM = 0.036
M_PL_RED_GEV = 2.435363e18
A_S_OBS = 2.13e-9


def pole_and_kklti_attractor_theorem() -> dict:
    """Symbolic proof (SymPy) of universal pole-inflation & KKLTI attractor formulas
    (Kallosh & Linde arXiv:2505.13646 Sec. 13.2 Eqs. ns, quart, D5, pol2, poinpol).
    Also checks exact mapping to Mishra-Sahni KKLT (k = 2n) and Exp plateau (k = 2n).
    """
    flint.ctx.dps = 85
    k, c, N, phi, q = sp.symbols("k c N phi q", positive=True)
    # V(phi) = V0 * (1 - c * phi^{-k}) for phi >> c^{1/k}
    V = 1 - c / phi ** k
    Vp = sp.diff(V, phi)
    Vpp = sp.diff(V, phi, 2)
    # Leading large-phi slow-roll: V ~ 1, V'/V ~ k c phi^{-(k+1)}, V''/V ~ -k(k+1) c phi^{-(k+2)}
    eps_lead = sp.Rational(1, 2) * (k * c * phi ** (-(k + 1))) ** 2
    eta_lead = -k * (k + 1) * c * phi ** (-(k + 2))
    # N = int V/V' dphi ~ int phi^{k+1}/(k c) dphi = phi^{k+2} / (k (k+2) c)
    # => phi^{k+2} = k (k+2) c N
    phi_pow = k * (k + 2) * c * N
    # Substitute into eta_lead (dominant over eps_lead for k > 0 since eps ~ N^{-2(k+1)/(k+2)} << N^{-1})
    eta_N = sp.simplify(eta_lead.subs(phi ** (-(k + 2)), 1 / phi_pow))
    ns_attr = sp.simplify(1 + 2 * eta_N)
    # Check identity with 1 - 2*(k+1)/((k+2)*N) and pole formula 1 - q/((q-1)*N) with k = 2/(q-2)
    res_pol2 = sp.simplify(ns_attr - (1 - 2 * (k + 1) / ((k + 2) * N)))
    res_ms = sp.simplify(ns_attr.subs(k, 2 * sp.Symbol("n", positive=True)) - (1 - (2 * sp.Symbol("n", positive=True) + 1) / ((sp.Symbol("n", positive=True) + 1) * N)))
    # Check r = 16 * eps_lead = 8 * k^2 * c^2 / (k(k+2) c N)^{2(k+1)/(k+2)}
    r_attr = sp.simplify(16 * sp.Rational(1, 2) * k ** 2 * c ** 2 * phi_pow ** (-2 * (k + 1) / (k + 2)))
    # Verify Kallosh-Linde Eq. (quart) k=4, c=m^4 and Eq. (D5) k=2, c=m^2:
    m = sp.symbols("m", positive=True)
    r_k4_check = sp.simplify(r_attr.subs({k: 4, c: m ** 4}) - 4 * m ** sp.Rational(4, 3) / (3 * N) ** sp.Rational(5, 3))
    r_k2_check = sp.simplify(r_attr.subs({k: 2, c: m ** 2}) - sp.sqrt(2) * m / N ** sp.Rational(3, 2))
    # Verify pole order relation: k = 2/(q-2) => (k+1)/(k+2) = q/(2(q-1))
    pole_check = sp.simplify((2 * (k + 1) / (k + 2)).subs(k, 2 / (q - 2)) - q / (q - 1))

    # Numerical table comparing KKLTI attractor n_s at N=55, 60, 62 vs P-ACT-LB
    table = []
    for n in [1, 2, 3, 4]:
        k_val = 2 * n
        for Ns in [55, 60, 62]:
            ns_v = 1.0 - (2 * n + 1) / ((n + 1) * Ns)
            table.append({"n": n, "k": k_val, "N_star": Ns, "ns_attr": ns_v,
                          "z_PACTLB": (ns_v - NS_PACTLB_MEAN) / NS_PACTLB_SIG})

    return {
        "ns_attr_sym": str(ns_attr),
        "r_attr_sym": str(r_attr),
        "residual_pol2_2505_13646": str(res_pol2),
        "residual_ms_2n_form": str(res_ms),
        "residual_k4_quart_2505_13646": str(r_k4_check),
        "residual_k2_D5_2505_13646": str(r_k2_check),
        "residual_pole_order_q": str(pole_check),
        "attractor_table": table,
    }


def log_qi_exact_analysis(data: dict, lcdm_ref: dict) -> dict:
    """Exact analysis of Mishra & Sahni (arXiv:2402.04316) Logarithmic-QI (printed Eq. 4.12 & Table 1):
    V(phi) = V0 * ln((m^2 + phi^2) / m_p^2), with m/m_p tuned to 1 + 0.5e-110 for V_DE = 1e-120 m_p^4.
    1. Verifies exact slow-roll (and checks printed Table 1 r-column swap!).
    2. Verifies exact harmonic reheating EOS w_re = 0 (quadratic near phi = 0) and computes
       self-consistent N_*(T_reh) across T_reh in [10^2, 10^15] GeV.
    3. Quantifies the exact m-tuning (m/m_p - 1) and AdS instability for m < m_p.
    """
    mp.mp.dps = 50

    def eps_fn(x):
        return mp.mpf("0.5") * (2 * x / ((1 + x * x) * mp.log(1 + x * x))) ** 2

    def eta_fn(x):
        L = mp.log(1 + x * x)
        return (2 * (1 - x * x) / (1 + x * x) ** 2) / L

    xe = mp.findroot(lambda z: eps_fn(z) - 1, mp.mpf("1.0"))

    def N_of_x(xv):
        return mp.quad(lambda u: (1 + u * u) / (2 * u) * mp.log(1 + u * u), [xe, xv])

    sr_rows = []
    for Ne in [48, 50, 52, 55, 57, 60]:
        xs = mp.findroot(lambda z: N_of_x(z) - mp.mpf(Ne), mp.mpf("8.0"))
        e, et = eps_fn(xs), eta_fn(xs)
        ns = float(1 - 6 * e + 2 * et)
        r = float(16 * e)
        # Reheating EOS = 0 (quadratic minimum V ~ (V0/m^2) phi^2)
        V0_norm = 24 * mp.pi ** 2 * mp.mpf(A_S_OBS) * e / mp.log(1 + xs * xs)
        H_star_gev = float(mp.sqrt(V0_norm * mp.log(1 + xs * xs) / 3)) * M_PL_RED_GEV
        H_end_gev = float(mp.sqrt(V0_norm * mp.log(1 + xe * xe) / 2)) * M_PL_RED_GEV  # rho_end = (3/2) V_end
        # Invert horizon matching for T_reh under w_re = 0:
        # N_* = ln(H_*/k_*) + ln(T0/T_reh) + 1/3 ln(g_s0/g_*) + (1/3) ln(rho_reh / rho_end)
        # rho_reh = (pi^2/30) g_* T_reh^4 => T_reh dependence is +(1/3)*ln(T_reh)!
        rho_end = 3.0 * H_end_gev ** 2 * M_PL_RED_GEV ** 2
        T_max_inst = (rho_end * 30.0 / (math.pi ** 2 * t1mod.G_STAR_SM)) ** 0.25
        const = (
            math.log(H_star_gev / t1mod.K_PIVOT_GEV)
            + math.log(t1mod.T0_GEV)
            + (1.0 / 3.0) * math.log(t1mod.G_S0 / t1mod.G_STAR_SM)
            + (1.0 / 3.0) * math.log((math.pi ** 2 / 30.0) * t1mod.G_STAR_SM / rho_end)
        )
        ln_Treh = 3.0 * (Ne - const)
        T_reh = math.exp(ln_Treh) if ln_Treh < 50 else float("inf")
        sr_rows.append({
            "N_e": Ne, "x_end": float(xe), "x_star": float(xs),
            "ns_sr": ns, "r_sr": r,
            "z_PACTLB": (ns - NS_PACTLB_MEAN) / NS_PACTLB_SIG,
            "inside_PACTLB_1sigma": abs(ns - NS_PACTLB_MEAN) <= NS_PACTLB_SIG,
            "passes_BK18": r <= R_BK18_LIM,
            "V0_over_MPl4": float(V0_norm),
            "H_star_GeV": H_star_gev,
            "H_end_GeV": H_end_gev,
            "T_max_inst_GeV": T_max_inst,
            "T_reh_w0_GeV": T_reh if T_reh < 1e20 else None,
            "T_reh_below_Tmax": bool(T_reh <= T_max_inst),
        })

    # Exact background ODE check for Log-QI slow-roll (confirming exact epsilon_H, eta_H and Table 1 r swap!)
    # Solve in e-folds N forward from x = 10 to eps_H = 1, then read off exact eps_H, eta_H at N_e = 50, 60 before end
    def log_ode_exact(Ne_targets):
        # y = [phi, dphi/dN], E2 = v(phi)/(1 - dp^2/6)
        def rhs(N, y):
            p, dp = y
            v = math.log(1.0 + p * p)
            dv = 2.0 * p / (1.0 + p * p)
            ddp = -(3.0 - 0.5 * dp * dp) * (dp + dv / v)
            return [dp, ddp]
        def ev_end(N, y):
            return 0.5 * y[1] * y[1] - 1.0
        ev_end.terminal = True
        ev_end.direction = 1
        # Start in slow-roll attractor at p = 10.5
        p0 = 10.5
        dp0 = -(2.0 * p0 / (1.0 + p0 * p0)) / math.log(1.0 + p0 * p0)
        sol = solve_ivp(rhs, (0.0, 120.0), [p0, dp0], events=ev_end, method="DOP853", rtol=1e-12, atol=1e-14, dense_output=True)
        N_end = float(sol.t_events[0][0])
        out = {}
        for Ne in Ne_targets:
            Nt = N_end - Ne
            p, dp = sol.sol(Nt)
            eps_H = 0.5 * dp * dp
            v = math.log(1.0 + p * p)
            dv = 2.0 * p / (1.0 + p * p)
            ddp = -(3.0 - eps_H) * (dp + dv / v)
            # Hubble second slow-roll parameter eta_H = -ddp / dp (in sign convention where n_s = 1 - 4 eps_H + 2 eta_H)
            # Check: eps_H' / eps_H = 2 ddp / dp => n_s = 1 - 2 eps_H - eps_H'/eps_H = 1 - 2 eps_H - 2 ddp/dp
            eps2 = 2.0 * ddp / dp
            ns = 1.0 - 2.0 * eps_H - eps2
            r = 16.0 * eps_H
            out[str(Ne)] = {"phi_star": float(p), "eps_H": float(eps_H), "ns_exact_bg": float(ns), "r_exact_bg": float(r)}
        return out

    ode_bg = log_ode_exact([50, 60])
    # Exact Table 1 comparison (arXiv:2402.04316 Table 1 prints: Ne=60: ns=0.97751, r=0.0311; Ne=50: ns=0.97281, r=0.0252)
    tab1_check = {
        "printed_Ne60": {"ns": 0.97751, "r": 0.0311},
        "printed_Ne50": {"ns": 0.97281, "r": 0.0252},
        "exact_bg_Ne60": ode_bg["60"],
        "exact_bg_Ne50": ode_bg["50"],
        "printed_r_monotonically_decreasing": bool(0.0311 < 0.0252),
        "exact_r_monotonically_decreasing": bool(ode_bg["60"]["r_exact_bg"] < ode_bg["50"]["r_exact_bg"]),
        "swapped_err_Ne60_r": abs(0.0311 - ode_bg["50"]["r_exact_bg"]),
        "swapped_err_Ne50_r": abs(0.0252 - ode_bg["60"]["r_exact_bg"]),
    }

    # Exact fine-tuning of m/m_p for V_DE = V0 * ln(m^2/m_p^2) = 10^{-120} m_p^4
    V0_55 = [r["V0_over_MPl4"] for r in sr_rows if r["N_e"] == 55][0]
    delta_m = 0.5 * (1.0e-120 / V0_55)  # m/m_p - 1 = 0.5 * (exp(1e-120/V0) - 1) ~ 0.5 * 1e-120/V0

    # Also audit Chaotic-QI Eq. (4.8): V(phi) = V0 (phi/mu)^{2p} / tanh^{2p}(phi/M) with p <= 1/2
    # At large phi >> M: V ~ V0 (phi/mu)^{2p}, so identical to monomial |phi|^{2p} with w_re = 0 (at phi << M, V = V0(M/mu)^{2p}(1 + 2p/3 (phi/M)^2))
    # => N_* <= 57.5; at N_* = 55, BK18 (r <= 0.036) forces p <= 0.248 (2p <= 0.497), giving n_s >= 0.9774 (+0.91 sigma above P-ACT-LB)!
    p_max_55 = (R_BK18_LIM * 55.0) / (8.0 - 0.5 * R_BK18_LIM)
    ns_min_55 = 1.0 - (p_max_55 + 1.0) / (55.0 + 0.5 * p_max_55)
    eps_ch_55 = R_BK18_LIM / 16.0
    Vstar_ch_55 = 24.0 * math.pi * math.pi * A_S_OBS * eps_ch_55
    log10_vde_over_vstar_ch = math.log10(1.0e-120 / Vstar_ch_55)

    return {
        "slow_roll_table": sr_rows,
        "table_1_swap_audit": tab1_check,
        "mass_fine_tuning_log10_delta_m": math.log10(delta_m),
        "delta_m_over_mp": delta_m,
        "late_time_w0": -1.0,
        "late_time_dchi2_vs_LCDM": 0.0,
        "late_time_dchi2_vs_CPL": -cl.fit_cpl_and_lcdm(data, use_union3=True)["w0waCDM"]["dchi2"],
        "chaotic_qi_eq48_N55": {
            "N_star": 55.0,
            "p_max_BK18": p_max_55, "2p_max_BK18": 2.0 * p_max_55,
            "ns_min_under_BK18": ns_min_55,
            "r_at_bound": R_BK18_LIM,
            "z_PACTLB_min": (ns_min_55 - NS_PACTLB_MEAN) / NS_PACTLB_SIG,
            "reheating_eos_near_origin": 0.0,
            "Vstar_over_MPl4": Vstar_ch_55,
            "log10_VDE_over_Vstar": log10_vde_over_vstar_ch,
            "late_time_w0": -1.0,
            "late_time_dchi2_vs_LCDM": 0.0,
        },
    }


def freezeout_phase_sensitivity_demo(data: dict, lcdm_ref: dict) -> dict:
    """Illustrate the exact freeze-out phase sensitivity theorem on a canonical
    oscillating floor potential V(phi) = V_inf * exp(-c * N^{2n} / (N^{2n} + phi^{2n}))
    (cf. arXiv:2402.04316 Eq. 3.16; explicitly noting open issue #10353 and its review comment #8120349833).
    Demonstrates cleanly that late-time w_0 != -1 arises whenever the field freezes partway up
    the potential wall at V(phi_f) > rho_DE, whereas deep-floor freeze-out recovers w_0 = -1!
    """
    wb, wbc, h = lcdm_ref["wb"], lcdm_ref["wbc"], lcdm_ref["h"]
    Om = (wbc + cl.OMEGA_NU_MASS) / (h * h)
    Or = cl.OMEGA_R_TOT / (h * h)
    Ode0 = 1.0 - Om - Or
    N0 = -math.log(1.0 + 1.0e4)
    # Using exact normalized steep wall V(phi)/rho_DE = exp(c * (1 - phi^{2n}/(N^{2n}+phi^{2n}))) = exp(c * N^{2n}/(N^{2n}+phi^{2n}))
    # Test frozen positions phi_f = X_f * N where c * N^{2n}/(N^{2n}+phi^{2n}) = delta_log in {0.01, 0.1, 1.0, 2.0, 5.0}!
    # At fixed n=3, N=4 M_Pl, c=254: delta_log = 254 / (1 + X_f^6) => X_f = (254/delta_log - 1)^{1/6}!
    c_val, n_val, N_scale = 254.0, 3, 4.0
    cases = []
    for delta_log in [1e-4, 0.05, 0.5, 1.5, 3.0]:
        X_f = (c_val / delta_log - 1.0) ** (1.0 / (2.0 * n_val))
        phi_f = X_f * N_scale
        def pot(p):
            u = (p / N_scale) ** (2 * n_val)
            arg = c_val / (1.0 + u)
            return Ode0 * math.exp(min(arg, 50.0))
        def dpot(p):
            u = (p / N_scale) ** (2 * n_val)
            arg = c_val / (1.0 + u)
            dv_over_v = -2.0 * n_val * c_val * u / (p * (1.0 + u) ** 2)
            return 3.0 * (Ode0 * math.exp(min(arg, 50.0)) * dv_over_v)
        def rhs(N, y):
            p, dp = y
            e3, e4 = math.exp(-3.0 * N), math.exp(-4.0 * N)
            vp = pot(p)
            dvp = dpot(p)
            E2 = (Or * e4 + Om * e3 + vp) / (1.0 - dp * dp / 6.0)
            damp = 3.0 - 0.5 * dp * dp - (2.0 * Or * e4 + 1.5 * Om * e3) / E2
            return [dp, -damp * dp - dvp / E2]
        sol = solve_ivp(rhs, (N0, 0.0), [phi_f, 0.0], method="DOP853", rtol=1e-10, atol=1e-12, max_step=0.02)
        p0, dp0 = float(sol.y[0, -1]), float(sol.y[1, -1])
        vp0 = pot(p0)
        E2_0 = (Or + Om + vp0) / (1.0 - dp0 * dp0 / 6.0)
        kin0 = E2_0 * dp0 * dp0 / 6.0
        w0 = (kin0 - vp0) / (kin0 + vp0)
        cases.append({
            "delta_lnV_at_freeze": delta_log,
            "phi_f_MPl": phi_f,
            "X_f": X_f,
            "w0_today": float(w0),
            "Om_phi_0_unrescaled": float((kin0 + vp0) / E2_0),
            "epsilon_V_at_freeze": float(0.5 * (2.0 * n_val * c_val * (X_f ** (2 * n_val)) / (phi_f * (1.0 + X_f ** (2 * n_val)) ** 2)) ** 2),
        })
    return {"n": n_val, "N_scale_MPl": N_scale, "c": c_val, "cases": cases}


def main():
    data = cl.load_bundle()
    fits = cl.fit_cpl_and_lcdm(data, use_union3=True)
    lcdm_ref = fits["LCDM"]

    pole = pole_and_kklti_attractor_theorem()
    logqi = log_qi_exact_analysis(data, lcdm_ref)
    phase = freezeout_phase_sensitivity_demo(data, lcdm_ref)

    # Load outputs of Theorems 1-3 for the unified 5-paradigm scorecard
    t1 = json.loads((ROOT / "data" / "theorem_1_pv_analysis.json").read_text())
    t2 = json.loads((ROOT / "data" / "theorem_2_koy25_audit.json").read_text())
    t3 = json.loads((ROOT / "data" / "theorem_3_alpha_attractor_ode.json").read_text())

    dneff_strict = float(t1["dneff_strict_95_PACTLB_DHe"])
    cpl_dchi2 = float(fits["w0waCDM"]["dchi2"])

    def _three_val_all(vals: list[bool | None]) -> bool | None:
        if any(v is False for v in vals):
            return False
        if any(v is None for v in vals):
            return None
        return True

    def build_row(
        paradigm: str,
        row_type: str,
        benchmark_point: str,
        source_ref: dict,
        N_star: float | None,
        ns: float | None,
        r: float | None,
        dneff_GW: float | None,
        w0: float | None,
        dchi2_vs_LCDM: float | None,
        log10_floor_tuning: float | None,
        tuning_status: str,
        withdraw_dchi2_flags: bool = False,
        dchi2_status: str = "assessed_at_consistent_Neff_3p044",
        dneff_radiation_sensitivity: dict | None = None,
        extra_note: str | None = None,
    ) -> dict:
        z_pact = None if ns is None else (ns - NS_PACTLB_MEAN) / NS_PACTLB_SIG
        passes_bk18 = None if r is None else bool(r <= R_BK18_LIM)
        passes_1s = None if z_pact is None else bool(abs(z_pact) <= 1.0)
        passes_2s = None if z_pact is None else bool(abs(z_pact) <= 2.0)
        passes_bk18_1s = None if (passes_bk18 is None or passes_1s is None) else bool(passes_bk18 and passes_1s)
        passes_bk18_2s = None if (passes_bk18 is None or passes_2s is None) else bool(passes_bk18 and passes_2s)
        dneff_ok = None if dneff_GW is None else bool(dneff_GW <= dneff_strict + 1e-12)
        if dchi2_vs_LCDM is None or withdraw_dchi2_flags:
            dchi2_lt_0 = None
            dchi2_lt_m2 = None
            cpl_level = None
            if dchi2_vs_LCDM is None:
                dchi2_status = "not_assessed_separate_diagnostic"
        else:
            dchi2_lt_0 = bool(dchi2_vs_LCDM < 0.0)
            dchi2_lt_m2 = bool(dchi2_vs_LCDM < -2.0)
            cpl_level = bool(dchi2_vs_LCDM <= 0.5 * cpl_dchi2)
        # STRICT three-valued logic: None (untested / not assessed) is NEVER coerced to True!
        no_ext_tune = None if log10_floor_tuning is None else bool(log10_floor_tuning > -10.0)
        return {
            "paradigm": paradigm,
            "row_type": row_type,
            "benchmark_point": benchmark_point,
            "source_ref": source_ref,
            "N_star": None if N_star is None else float(N_star),
            "ns_at_benchmark": None if ns is None else float(ns),
            "r_at_benchmark": None if r is None else float(r),
            "z_PACTLB": None if z_pact is None else float(z_pact),
            "dneff_GW_at_benchmark": None if dneff_GW is None else float(dneff_GW),
            "w0_at_benchmark": None if w0 is None else float(w0),
            "dchi2_vs_LCDM": None if dchi2_vs_LCDM is None else float(dchi2_vs_LCDM),
            "dchi2_status": dchi2_status,
            "dneff_radiation_sensitivity": dneff_radiation_sensitivity,
            "log10_floor_tuning": log10_floor_tuning,
            "tuning_status": tuning_status,
            "extra_note": extra_note,
            "passes_BK18": passes_bk18,
            "passes_PACTLB_1s": passes_1s,
            "passes_PACTLB_2s": passes_2s,
            "passes_BK18_and_PACTLB_1s": passes_bk18_1s,
            "passes_BK18_and_PACTLB_2s": passes_bk18_2s,
            "dneff_GW_compatible": dneff_ok,
            "beats_LCDM_dchi2_lt_0": dchi2_lt_0,
            "beats_LCDM_dchi2_lt_minus2": dchi2_lt_m2,
            "cpl_level_dchi2": cpl_level,
            "no_extreme_floor_tuning": no_ext_tune,
            "passes_all_trilemma_criteria": _three_val_all([passes_bk18, passes_1s, dneff_ok, cpl_level, no_ext_tune]),
        }

    # Gather exact source entries (NEVER joining separately rescaled PV/KOY25 diagnostics into single matched rows!)
    pv_q_ms = t1["model_specific_gw_bounds"]["quartic_strict_0p1374"]
    pv_q_inst = t1["model_specific_gw_bounds"]["quartic_instant_reheat"]
    pv_ode_63 = [r for r in t1["pv_late_time_ode"] if r["alpha"] == 4.0 and r["phi_f_MPl"] == 63.0][0]

    koy_n55 = [r for r in t2["inflation_and_right_branch_nogo"]["bk18_boundary_by_Nstar"] if r["N_star"] == 55.0][0]
    koy_v25 = t2["inflation_and_right_branch_nogo"]["inflation_norm_at_right_branch_x25"]
    koy_ode_matched = [r for r in t2["koy_late_time_ode"] if abs(r["gamma_chi"] - koy_n55["gamma_min_BK18"]) < 1e-9][0]

    exp2_a73_ceil = [r for r in t3["exp_late_time_ode"] if r["model"] == "ExpII" and r["three_alpha"] == 7 and r["is_gw_ceiling_benchmark"]][0]
    exp2_a33_ceil = [r for r in t3["exp_late_time_ode"] if r["model"] == "ExpII" and r["three_alpha"] == 3 and r["is_gw_ceiling_benchmark"]][0]
    exp2_a73_1e10 = [r for r in t3["exp_late_time_ode"] if r["model"] == "ExpII" and r["three_alpha"] == 7 and r["T_reh_GeV"] == 1e10][0]
    exp2_a33_1e10 = [r for r in t3["exp_late_time_ode"] if r["model"] == "ExpII" and r["three_alpha"] == 3 and r["T_reh_GeV"] == 1e10][0]

    log_55 = [r for r in logqi["slow_roll_table"] if r["N_e"] == 55][0]
    ch_55 = logqi["chaotic_qi_eq48_N55"]

    benchmark_table = [
        build_row(
            "Peebles-Vilenkin quartic — inflation diagnostic (astro-ph/9810509 Eq. 5)",
            "separate_diagnostic_inflation",
            f"p=2, GW-saturation N*=N_max={pv_q_ms['N_max']:.2f} (T_reh_min={pv_q_ms['T_reh_min_GeV']:.2e} GeV; instant reheat N_inst={pv_q_inst['N_inst']:.2f} gives r={pv_q_inst['r']:.5f}, ns={pv_q_inst['ns']:.5f})",
            {"inflation": "theorem_1.model_specific_gw_bounds.quartic_strict_0p1374"},
            pv_q_ms["N_max"], pv_q_ms["ns"], pv_q_ms["r"], pv_q_ms["dneff_GW_at_bound"],
            None, None, None,
            "not assessed (separate inflation diagnostic)",
            extra_note=f"Free-rolling |dphi| from T_reh_min={pv_q_ms['T_reh_min_GeV']:.2e} GeV is {pv_q_ms['abs_dphi_from_kination_Treh_min_MPl']:.2f} M_Pl, NOT phi_f=63 M_Pl.",
        ),
        build_row(
            "Peebles-Vilenkin inverse-power — late-time shape diagnostic (alpha=4, phi_f=63 M_Pl)",
            "separate_diagnostic_late_time_shape",
            "alpha=4, phi_f=63 M_Pl (PV Eq. 22 gravitational-reheating benchmark; V0/M independently rescaled to Omega_DE,0)",
            {"late_time": "theorem_1.pv_late_time_ode[alpha=4,phi_f=63]"},
            None, None, None, None,
            pv_ode_63["w0"], pv_ode_63["dchi2_vs_LCDM"], None,
            "not assessed (independently rescaled V0/M; phi_f=63 not derived from T_reh_min)",
            dchi2_status="assessed_shape_fit_Neff_3p044",
        ),
        build_row(
            "KOY25 eJBD Eq. (2) — left-branch inflation diagnostic (2503.02409v2)",
            "separate_diagnostic_inflation",
            f"gamma_chi={koy_n55['gamma_min_BK18']:.5f}, left branch N*=55 (assumes harmonic w_reh=0 & eps_V=1)",
            {"inflation": "theorem_2.bk18_boundary_by_Nstar[N=55]"},
            koy_n55["N_star"], koy_n55["ns_at_r036"], koy_n55["r_at_bound"], 0.0,
            None, None, None,
            "not assessed (separate left-branch inflation diagnostic; rolls to x=0, not right branch)",
        ),
        build_row(
            "KOY25 eJBD Eq. (2) — right-branch late-time shape diagnostic (2503.02409v2)",
            "separate_diagnostic_late_time_shape",
            f"gamma_chi={koy_n55['gamma_min_BK18']:.5f}, x_f=25 M_P (separately rescaled V0; disconnected from left branch)",
            {"late_time": "theorem_2.koy_late_time_ode[gamma_min_BK18,x_f=25]"},
            None, None, None, None,
            koy_ode_matched["w0"], koy_ode_matched["dchi2_vs_LCDM"], None,
            f"not assessed (separately rescaled V0; with inflationary norm V(x=25)={koy_v25['V_at_x25_MPl4']:.2e} M_Pl^4, log10(rho_DE/V)={koy_v25['log10_rho_DE_over_V_x25']:.2f})",
            dchi2_status="assessed_shape_fit_Neff_3p044",
        ),
        build_row(
            "Alpha-attractor Exp-II (3alpha=7, coupled ceiling, conditional N_eff=3.044)",
            "coupled_conditional_fixed_Neff",
            f"3alpha=7, gamma={exp2_a73_ceil['gamma_solved']:.3f}, T_reh={exp2_a73_ceil['T_reh_GeV']:.2e} GeV, phi_f={exp2_a73_ceil['phi_f_MPl']:.2f} M_Pl",
            {"coupled": "theorem_3.exp_late_time_ode[ExpII,3alpha=7,is_gw_ceiling_benchmark]"},
            exp2_a73_ceil["N_star"], exp2_a73_ceil["ns"], exp2_a73_ceil["r"], exp2_a73_ceil["dneff_GW_two_fluid"],
            exp2_a73_ceil["w0"], exp2_a73_ceil["dchi2_vs_LCDM"], None,
            f"not assessed by floor-ratio metric (O(100) exponent gamma={exp2_a73_ceil['gamma_solved']:.2f}, M^2={exp2_a73_ceil['M2_over_MPl4']:.2e} M_Pl^4)",
            withdraw_dchi2_flags=True,
            dchi2_status="withdrawn_conditional_fixed_Neff_3p044_dNeff_GW_0p137",
            dneff_radiation_sensitivity=exp2_a73_ceil["dneff_radiation_sensitivity"],
            extra_note="Conditional fit at fixed N_eff=3.044; dchi2 flags withdrawn because dneff_GW=0.13737 is not included in the fixed-N_eff=3.044 compressed CMB prior.",
        ),
        build_row(
            "Mishra-Sahni Logarithmic-QI (2402.04316 Eq. 4.12)",
            "matched_single_benchmark",
            f"N_e=55 (w_re=0, T_reh={log_55['T_reh_w0_GeV']:.2e} GeV < T_max), floor m/m_p-1=2.43e-111",
            {"inflation": "theorem_4.log_qi_and_chaotic_qi.slow_roll_table[N_e=55]", "late_time": "exact floor w0=-1"},
            log_55["N_e"], log_55["ns_sr"], log_55["r_sr"], 0.0,
            logqi["late_time_w0"], logqi["late_time_dchi2_vs_LCDM"], logqi["mass_fine_tuning_log10_delta_m"],
            "m/m_p - 1 ~ 10^{-110.61} (m < m_p gives AdS)",
        ),
        build_row(
            "Mishra-Sahni Chaotic-QI (2402.04316 Eq. 4.8)",
            "matched_single_benchmark",
            f"N*=55 (w_re=0), p=p_max={ch_55['p_max_BK18']:.4f}, origin V(0)=rho_DE",
            {"inflation": "theorem_4.log_qi_and_chaotic_qi.chaotic_qi_eq48_N55", "late_time": "exact origin w0=-1"},
            ch_55["N_star"], ch_55["ns_min_under_BK18"], ch_55["r_at_bound"], 0.0,
            ch_55["late_time_w0"], ch_55["late_time_dchi2_vs_LCDM"], ch_55["log10_VDE_over_Vstar"],
            "(M/mu)^{2p} floor ratio ~ 10^{-111} for V(0)=rho_DE",
        ),
    ]

    supplemental_coupled = [
        build_row(
            "Alpha-attractor Exp-II (3alpha=3, coupled ceiling, conditional N_eff=3.044)",
            "coupled_conditional_fixed_Neff",
            f"3alpha=3, gamma={exp2_a33_ceil['gamma_solved']:.3f}, T_reh={exp2_a33_ceil['T_reh_GeV']:.2e} GeV, phi_f={exp2_a33_ceil['phi_f_MPl']:.2f} M_Pl",
            {"coupled": "theorem_3.exp_late_time_ode[ExpII,3alpha=3,is_gw_ceiling_benchmark]"},
            exp2_a33_ceil["N_star"], exp2_a33_ceil["ns"], exp2_a33_ceil["r"], exp2_a33_ceil["dneff_GW_two_fluid"],
            exp2_a33_ceil["w0"], exp2_a33_ceil["dchi2_vs_LCDM"], None,
            f"not assessed by floor-ratio metric (O(100) exponent gamma={exp2_a33_ceil['gamma_solved']:.2f}, M^2={exp2_a33_ceil['M2_over_MPl4']:.2e} M_Pl^4)",
            withdraw_dchi2_flags=True,
            dchi2_status="withdrawn_conditional_fixed_Neff_3p044_dNeff_GW_0p137",
            dneff_radiation_sensitivity=exp2_a33_ceil["dneff_radiation_sensitivity"],
        ),
        build_row(
            "Alpha-attractor Exp-II (3alpha=7, coupled T_reh=1e10 GeV, Neff=3.044 consistent)",
            "coupled_consistent_Neff_3p044",
            f"3alpha=7, gamma={exp2_a73_1e10['gamma_solved']:.3f}, T_reh=1.00e+10 GeV, phi_f={exp2_a73_1e10['phi_f_MPl']:.2f} M_Pl",
            {"coupled": "theorem_3.exp_late_time_ode[ExpII,3alpha=7,T_reh=1e10]"},
            exp2_a73_1e10["N_star"], exp2_a73_1e10["ns"], exp2_a73_1e10["r"], exp2_a73_1e10["dneff_GW_two_fluid"],
            exp2_a73_1e10["w0"], exp2_a73_1e10["dchi2_vs_LCDM"], None,
            f"not assessed by floor-ratio metric (O(100) exponent gamma={exp2_a73_1e10['gamma_solved']:.2f})",
            withdraw_dchi2_flags=False,
            dchi2_status="assessed_at_consistent_Neff_3p044",
        ),
        build_row(
            "Alpha-attractor Exp-II (3alpha=3, coupled T_reh=1e10 GeV, Neff=3.044 consistent)",
            "coupled_consistent_Neff_3p044",
            f"3alpha=3, gamma={exp2_a33_1e10['gamma_solved']:.3f}, T_reh=1.00e+10 GeV, phi_f={exp2_a33_1e10['phi_f_MPl']:.2f} M_Pl",
            {"coupled": "theorem_3.exp_late_time_ode[ExpII,3alpha=3,T_reh=1e10]"},
            exp2_a33_1e10["N_star"], exp2_a33_1e10["ns"], exp2_a33_1e10["r"], exp2_a33_1e10["dneff_GW_two_fluid"],
            exp2_a33_1e10["w0"], exp2_a33_1e10["dchi2_vs_LCDM"], None,
            f"not assessed by floor-ratio metric (O(100) exponent gamma={exp2_a33_1e10['gamma_solved']:.2f})",
            withdraw_dchi2_flags=False,
            dchi2_status="assessed_at_consistent_Neff_3p044",
        ),
    ]

    res = {
        "theorem": "Theorem 4 — Pole/KKLTI Attractor, Log-QI Audit, Phase Sensitivity & Diagnostics Table",
        "pole_kklti_attractor_theorem": pole,
        "log_qi_and_chaotic_qi": logqi,
        "freezeout_phase_sensitivity": phase,
        "benchmark_diagnostics_table": benchmark_table,
        "supplemental_coupled_exp2_rows": supplemental_coupled,
        "pv_generalized_reheating_summary": {
            "global_min_instant_reheat": t1["model_specific_gw_bounds"]["generalized_bk18_global_min_instant_reheat"],
            "example_p0p24_N57": t1["model_specific_gw_bounds"]["generalized_example_p0p24_N57"],
            "gw_saturation_strict": t1["model_specific_gw_bounds"]["generalized_bk18_boundary_at_gw_saturation"][0],
        },
        "baseline_cpl_dchi2_vs_lcdm": cpl_dchi2,
        "scope_note": (
            "PV and KOY25 inflation and late-time shape-fit diagnostics are presented as separate rows and never described "
            "as single matched points. Floor tuning uses strict three-valued logic: untested/not-assessed entries are None "
            "(never coerced to True). Exp-II ceiling rows predict dneff_GW ~ 0.137, so their fixed-N_eff=3.044 likelihoods "
            "are labeled conditional and their dchi2-based flags are withdrawn (None), alongside explicit radiation-inclusion "
            "sensitivity diagnostics and consistent T_reh=1e10 GeV (dneff_GW < 1e-9) coupled rows."
        ),
    }
    OUT.write_text(json.dumps(res, indent=2) + "\n")
    print(f"Wrote {OUT}")
    print(f"Log-QI Table 1 swap check: printed r(60)=0.0311 vs exact r(50)={logqi['table_1_swap_audit']['exact_bg_Ne50']['r_exact_bg']:.5f}, printed r(50)=0.0252 vs exact r(60)={logqi['table_1_swap_audit']['exact_bg_Ne60']['r_exact_bg']:.5f}")
    print(f"Log-QI fine-tuning: log10(m/m_p - 1) = {logqi['mass_fine_tuning_log10_delta_m']:.2f}")
    print(f"Freeze-out phase sensitivity (n=3, N=4, c=254): delta_lnV=3.0 => w0={phase['cases'][-1]['w0_today']:.4f}, delta_lnV=1e-4 => w0={phase['cases'][0]['w0_today']:.6f}")


if __name__ == "__main__":
    main()
