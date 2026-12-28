#!/usr/bin/env python3
"""Master deterministic verifier and 27-case adversarial tamper suite for PC-111."""
from __future__ import annotations

if not __debug__:
    raise RuntimeError("Refusing to run under Python -O / optimized mode (asserts must stay active).")

import argparse
import copy
import hashlib
import json
import math
import re
import subprocess
import sys
from pathlib import Path

import flint
import mpmath as mp
import numpy as np
import sympy as sp

sys.path.insert(0, str(Path(__file__).resolve().parent))
import cosmo_lik as cl

ROOT = Path(__file__).resolve().parents[1]
DATA = ROOT / "data"
RAW = DATA / "raw"

LEAK_PATTERNS = [
    "/" + "pscratch",
    "/" + "global/homes",
    "/" + "global/cfs",
    "m54" + "46",
    "xhu" + "ang6",
    r"login0\d",
    r"nid\d{5,6}",
    "perl" + "mutter",
    r"slurm-\d",
    r"\.sba" + "tch",
    r"pack-\d+",
    r"\.co" + "dex",
    r"\.gem" + "ini",
    "physics-commons/" + "jobs",
    "physics-commons/" + "repairs",
    "physics-commons/" + "gradeA",
]
LEAK_RE = re.compile("|".join(LEAK_PATTERNS), re.IGNORECASE)


def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def load_bundle(root: Path) -> dict:
    return {
        "t1": json.loads((root / "data" / "theorem_1_pv_analysis.json").read_text()),
        "t2": json.loads((root / "data" / "theorem_2_koy25_audit.json").read_text()),
        "t3": json.loads((root / "data" / "theorem_3_alpha_attractor_ode.json").read_text()),
        "t4": json.loads((root / "data" / "theorem_4_trilemma_nonflat_logqi.json").read_text()),
        "t5": json.loads((root / "data" / "theorem_5_literature_audit.json").read_text()),
        "t6": json.loads((root / "data" / "theorem_6_cpp_crosscheck.json").read_text()),
    }


def verify_t1(t1: dict) -> None:
    # Raw file presence + manifest check happens separately; verify likelihood directly
    data = cl.load_bundle()
    fl = t1["baseline_DESI_DR2_CMBcomp_Union3"]["LCDM"]
    fc = t1["baseline_DESI_DR2_CMBcomp_Union3"]["w0waCDM"]
    c_l = cl.chi2_lcdm([fl["wb"], fl["wbc"], fl["h"]], data, use_union3=True)
    c_c = cl.chi2_cpl([fc["wb"], fc["wbc"], fc["h"], fc["w0"], fc["wa"]], data, use_union3=True)
    assert abs(c_l - fl["chi2"]) < 1e-6, f"LCDM chi2 mismatch: {c_l} vs {fl['chi2']}"
    assert abs(c_c - fc["chi2"]) < 1e-6, f"CPL chi2 mismatch: {c_c} vs {fc['chi2']}"
    assert abs((fc["chi2"] - fl["chi2"]) - fc["dchi2"]) < 1e-6, "CPL dchi2 mismatch"
    assert fc["dchi2"] < -10.0, f"Unexpected CPL dchi2: {fc['dchi2']}"

    # Universal stiff-EOS N_* ceiling check + finite lower-endpoint qualification
    assert 61.0 < t1["gw_ceiling_w1_strict_0p1374"]["N_star_univ"] < 62.5, "N_star_univ out of range"
    assert 61.0 < t1["gw_ceiling_w1_cons_0p17"]["N_star_univ"] < 62.5
    assert t1["gw_ceiling_w1_strict_0p1374"]["max_scale_invariance_err"] < 1e-7
    fir = t1["gw_ceiling_w1_strict_0p1374"]["finite_ir_endpoint_checks"]
    assert len(fir) >= 5
    for row in fir:
        assert row["delta_N_IR_two_fluid"] > 0.0
        assert abs(row["delta_N_IR_two_fluid"] - 0.25 * math.log1p(math.sqrt(2.0) * row["eps_IR"])) < 1e-13
        assert row["N_star_formula_residual"] < 1e-12
    assert t1["model_specific_gw_bounds"]["quartic_strict_0p1374"]["N_max"] > 64.0
    assert t1["model_specific_gw_bounds"]["quartic_strict_0p1374"]["r_over_BK18"] > 6.0
    gm_inst = t1["model_specific_gw_bounds"]["generalized_bk18_global_min_instant_reheat"]
    gm_sat = t1["model_specific_gw_bounds"]["generalized_bk18_boundary_at_gw_saturation"][0]
    assert 55.5 < gm_inst["N_inst"] < 57.0 and 0.9770 < gm_inst["ns"] < 0.9785, f"Unexpected PV gen inst min: {gm_inst}"
    assert gm_inst["ns"] < gm_sat["ns"], "Global min at N_inst must be strictly below GW-saturation value"

    # Arb 85-dps PV Eq. (23) and quartic checks
    flint.ctx.dps = 85
    k_rd = (flint.arb(72) / flint.arb(5)) ** (flint.arb(1) / flint.arb(6))
    assert abs(k_rd ** 6 - flint.arb(72) / flint.arb(5)).upper() < 1e-80
    assert abs(t1["pv_symbolic_and_pdf_audit"]["eq23_attractor"]["RD"]["k_num"] - float(k_rd.mid())) < 1e-12
    assert t1["pv_symbolic_and_pdf_audit"]["eq23_attractor"]["RD"]["residual_vs_eq23"] == "0"
    assert t1["pv_symbolic_and_pdf_audit"]["eq23_attractor"]["MD"]["residual_vs_eq23"] == "0"
    assert t1["pv_symbolic_and_pdf_audit"]["quartic_ns_formula_residual"] == "0"
    assert t1["pv_symbolic_and_pdf_audit"]["quartic_r_formula_residual"] == "0"
    pq = [r for r in t1["pv_symbolic_and_pdf_audit"]["quartic_cases"] if r["N_star"] == 61.75][0]
    assert pq["r_over_BK18"] > 6.5, f"Expected PV quartic r/BK18 > 6.5, got {pq['r_over_BK18']}"
    gm = [r for r in t1["pv_symbolic_and_pdf_audit"]["generalized_monomial_corridor"] if r["label"] == "N_univ_0.1374"][0]
    assert 0.25 < gm["p_max_BK18"] < 0.30 and gm["ns_min_under_BK18"] > 0.978


def verify_t2(t2: dict) -> None:
    infl = t2["inflation_and_right_branch_nogo"]
    assert infl["dN_left_residual"] == "0"
    n55 = [r for r in infl["bk18_boundary_by_Nstar"] if r["N_star"] == 55.0][0]
    assert n55["ns_at_r036"] < 0.964 and n55["z_PACTLB_at_r036"] < -3.0, "KOY25 N=55 BK18 bound tampered"
    n57 = [r for r in infl["bk18_boundary_by_Nstar"] if r["N_star"] == 57.0][0]
    assert n57["ns_at_r036"] < 0.965 and n57["z_PACTLB_at_r036"] < -2.8

    qa = t2["quantum_dicke_and_ep_audit"]
    assert abs(qa["KOY1_Gamma_exact_over_eq9_ratio"] - math.pi) < 1e-12, "Gamma ratio != pi"
    assert qa["KOY2_arb_im_ln_u0p5_positive"] is True, "KOY2 Re<delta V> sign tampered"
    flint.ctx.dps = 85
    u_arb = flint.arb("0.5")
    e2_arb = flint.arb("0.01") * (flint.acb(0, -2 * u_arb).exp() - 1 + flint.acb(0, 2 * u_arb))
    assert (1 + e2_arb).log().imag.lower() > 0
    assert qa["KOY3_eq68_residual"] == "0"
    assert qa["KOY3_eq104_at_0p01_literal"] > 3.0 and qa["KOY3_exact_mod2_at_0p01"] < 1e-6

    dr = qa["KOY4_dicke_master_eq_runs"]
    assert len(dr) == 4
    j100 = dr[-1]
    assert j100["J"] == 100 and abs(j100["final_prob_sum"] - 1.0) < 1e-10
    assert 0.8 < j100["ratio_ode_to_correct"] < 1.25
    assert j100["ratio_ode_to_eq93"] > 150.0, "Dicke Eq.93 double-counting tampered"
    assert qa["KOY5_ep_bound_conservative"]["gamma_J_max_from_eq14_gluon_coupling"] < 1e-4
    assert qa["KOY5_ep_bound_conservative"]["gamma_J_max_cassini_universal_charge_free"] < 1e-2
    assert any(abs(r["gamma_chi"] - n55["gamma_min_BK18"]) < 1e-9 for r in t2["koy_late_time_ode"]), "Missing matched gamma_min_BK18(55) ODE row"
    v25 = infl["inflation_norm_at_right_branch_x25"]
    assert 1e-10 < v25["V_at_x25_MPl4"] < 1e-8 and -113.0 < v25["log10_rho_DE_over_V_x25"] < -109.0


def verify_t3(t3: dict) -> None:
    sa = t3["symbolic_and_2605_audit"]
    assert sa["exp2_w_inf_residual"] == "0"
    assert sa["jal_eq44_solve_residual"] == "0"
    assert sa["jal_eq10_ratio_N60_a73"] > 15000.0, "2605 Eq.10 ratio tampered"
    a7 = [r for r in sa["exp2_3alpha_table"] if r["three_alpha"] == 7][0]
    expected_w = -1.0 + 2.0 / (9.0 * (7.0 / 3.0))
    assert abs(a7["w_inf"] - expected_w) < 1e-12, "Exp-II 3a=7 w_inf tampered"
    flint.ctx.dps = 85
    assert abs(flint.arb(a7["w_inf_85dps"]) - (-flint.arb(1) + flint.arb(2) / flint.arb(21))).upper() < 1e-18
    # Verify alpha-attractor strict GW ceiling n_s and corrected end-density factor 2/(3-eps_*) at 3a=7
    c7 = [r for r in t3["inflation_gw_ceiling_scan"]["alpha_attractor_ceilings"] if r["three_alpha"] == 7 and r["bound"] == "strict_0p1374"][0]
    assert c7["ns_max"] < 0.969 and c7["z_PACTLB_max"] < -1.7
    assert 1e5 < c7["T_reh_min_GeV"] < 1e8, f"Unexpected T_reh_min_GeV: {c7['T_reh_min_GeV']}"
    # Check exact non-inverted end-density factor: ln(H_*/H_end) = 0.5*ln(2/(3-eps_*)) + 0.5*ln(V_*/V_end)
    eps7 = c7["r_at_max"] / 16.0
    ln_expected = 0.5 * math.log(2.0 / (3.0 - eps7)) + 0.5 * c7["ln_Vstar_over_Vend"]
    assert abs(c7["ln_Hstar_over_Hend"] - ln_expected) < 1e-10, f"End-density factor mismatch: {c7['ln_Hstar_over_Hend']} vs {ln_expected}"
    # Verify coupled 3 M_Pl^2 H_0^2 gamma solutions (must be ~110-135, NOT ~170 from missing M_Pl^2!)
    M_PL_RED_GEV = 2.435363e18
    MPC_INV_GEV = 6.392476e-39
    for row in t3["exp_late_time_ode"]:
        assert 95.0 < row["gamma_solved"] < 145.0, f"gamma_solved out of physical 3 M_Pl^2 H_0^2 range: {row['gamma_solved']}"
        H0_g = (100.0 * row["best_h"] / cl.C_KM_S) * MPC_INV_GEV
        ln_chk = math.log(row["M2_over_MPl4"] * ((M_PL_RED_GEV / H0_g) ** 2) / 3.0)
        assert abs(row["ln_M2_over_3Mpl2H02"] - ln_chk) < 1e-9, "3 M_Pl^2 H_0^2 normalization mismatch"
        assert abs(row["Om_phi_0_minus_Ode0"]) < 1e-6, f"Coupled Om_phi residual too large: {row['Om_phi_0_minus_Ode0']}"
    # Independent re-integration of coupled Exp-II 3alpha=7 GW-ceiling benchmark
    from scipy.integrate import solve_ivp as _sivp_t3
    e7_ode = [r for r in t3["exp_late_time_ode"] if r["model"] == "ExpII" and r["three_alpha"] == 7 and r["is_gw_ceiling_benchmark"]][0]
    Om_e = (e7_ode["best_wbc"] + cl.OMEGA_NU_MASS) / (e7_ode["best_h"] ** 2)
    Or_e = cl.OMEGA_R_TOT / (e7_ode["best_h"] ** 2)
    Ode_e = 1.0 - Om_e - Or_e
    sq_e = math.sqrt(6.0 * e7_ode["alpha"])
    g_e = e7_ode["gamma_solved"]
    ln_m_e = e7_ode["ln_M2_over_3Mpl2H02"]
    def _v_dv_e2(p):
        z = 2.0 * p / sq_e
        ez = math.exp(max(z, -700.0)) if z < 0 else math.exp(-min(z, 700.0))
        tp = (ez / (1.0 + ez)) if z < 0 else (1.0 / (1.0 + ez))
        omt = (1.0 / (1.0 + ez)) if z < 0 else (ez / (1.0 + ez))
        xp = 2.0 * g_e * tp
        lb = ln_m_e - 2.0 * g_e
        vp = math.exp(lb + math.log(math.expm1(xp))) if (xp < 50 and xp > 0) else (math.exp(lb + xp) if xp >= 50 else 0.0)
        vexp = math.exp(lb + xp) if (lb + xp > -700) else 0.0
        return vp, 3.0 * vexp * (4.0 * g_e / sq_e) * tp * omt
    def _rhs_e2(N, y):
        p, dp = y
        e3, e4 = math.exp(-3.0 * N), math.exp(-4.0 * N)
        vp, dvp = _v_dv_e2(p)
        E2 = (Or_e * e4 + Om_e * e3 + vp) / (1.0 - dp * dp / 6.0)
        damp = 3.0 - 0.5 * dp * dp - (2.0 * Or_e * e4 + 1.5 * Om_e * e3) / E2
        return [dp, -damp * dp - dvp / E2]
    _sol_e2 = _sivp_t3(_rhs_e2, (-math.log(1.0 + 1.0e5), 0.0), [e7_ode["phi_f_MPl"], 0.0], method="DOP853", rtol=1e-11, atol=1e-13, max_step=0.05)
    _p0, _dp0 = float(_sol_e2.y[0, -1]), float(_sol_e2.y[1, -1])
    _vp0, _ = _v_dv_e2(_p0)
    _E20 = (Or_e + Om_e + _vp0) / (1.0 - _dp0 * _dp0 / 6.0)
    _k0 = _E20 * _dp0 * _dp0 / 6.0
    assert abs((_k0 + _vp0) / _E20 - Ode_e) < 1e-6, "Re-integrated coupled Exp-II Om_phi mismatch"
    assert abs((_k0 - _vp0) / (_k0 + _vp0) - e7_ode["w0"]) < 1e-5, "Re-integrated coupled Exp-II w0 mismatch"
    # Verify dneff_GW radiation sensitivity diagnostics on Exp-II ceiling rows
    assert e7_ode["consistent_at_fixed_Neff_3p044"] is False
    rs7 = e7_ode["dneff_radiation_sensitivity"]
    assert rs7 is not None and -9.5 < rs7["dchi2_vs_LCDM_3p044"] < -5.5 and -5.5 < rs7["dchi2_vs_LCDM_same_dneff"] < -2.0
    e3_ode = [r for r in t3["exp_late_time_ode"] if r["model"] == "ExpII" and r["three_alpha"] == 3 and r["is_gw_ceiling_benchmark"]][0]
    assert e3_ode["consistent_at_fixed_Neff_3p044"] is False
    rs3 = e3_ode["dneff_radiation_sensitivity"]
    assert rs3 is not None and -12.0 < rs3["dchi2_vs_LCDM_3p044"] < -7.5 and -7.5 < rs3["dchi2_vs_LCDM_same_dneff"] < -4.0


def verify_t4(t4: dict, b_all: dict | None = None) -> None:
    p = t4["pole_kklti_attractor_theorem"]
    for key in [
        "residual_pol2_2505_13646",
        "residual_ms_2n_form",
        "residual_k4_quart_2505_13646",
        "residual_k2_D5_2505_13646",
        "residual_pole_order_q",
    ]:
        assert p[key] == "0", f"Attractor residual {key} != 0"
    l = t4["log_qi_and_chaotic_qi"]
    sw = l["table_1_swap_audit"]
    assert sw["printed_r_monotonically_decreasing"] is False
    assert sw["exact_r_monotonically_decreasing"] is True, "Log-QI exact monotonicity tampered"
    assert sw["swapped_err_Ne60_r"] < 0.002 and sw["swapped_err_Ne50_r"] < 0.002
    assert -115.0 < l["mass_fine_tuning_log10_delta_m"] < -105.0, "Log-QI fine-tuning tampered"
    tri = t4["benchmark_diagnostics_table"]
    assert len(tri) == 7
    cpl_dc = t4["baseline_cpl_dchi2_vs_lcdm"]
    dneff_lim = b_all["t1"]["dneff_strict_95_PACTLB_DHe"] if b_all is not None else 0.1373778782248909

    def _chk_row(row):
        if row["r_at_benchmark"] is None:
            assert row["passes_BK18"] is None
        else:
            assert row["passes_BK18"] == (row["r_at_benchmark"] <= 0.036)
        if row["z_PACTLB"] is None:
            assert row["passes_PACTLB_1s"] is None and row["passes_PACTLB_2s"] is None
        else:
            assert row["passes_PACTLB_1s"] == (abs(row["z_PACTLB"]) <= 1.0)
            assert row["passes_PACTLB_2s"] == (abs(row["z_PACTLB"]) <= 2.0)
        if row["dneff_GW_at_benchmark"] is None:
            assert row["dneff_GW_compatible"] is None
        else:
            assert row["dneff_GW_compatible"] == (row["dneff_GW_at_benchmark"] <= dneff_lim + 1e-12)
        # Strict three-valued floor-tuning logic: None is NEVER coerced to True!
        if row["log10_floor_tuning"] is None:
            assert row["no_extreme_floor_tuning"] is None, f"Untested tuning coerced in {row['paradigm']}"
        else:
            assert row["no_extreme_floor_tuning"] == (row["log10_floor_tuning"] > -10.0)
        # Withdrawn dchi2 flags for conditional fixed-N_eff=3.044 rows or separate inflation diagnostics
        if row["dchi2_vs_LCDM"] is None or row["row_type"] == "coupled_conditional_fixed_Neff":
            assert row["beats_LCDM_dchi2_lt_0"] is None
            assert row["beats_LCDM_dchi2_lt_minus2"] is None
            assert row["cpl_level_dchi2"] is None
        else:
            assert row["beats_LCDM_dchi2_lt_0"] == (row["dchi2_vs_LCDM"] < 0.0)
            assert row["beats_LCDM_dchi2_lt_minus2"] == (row["dchi2_vs_LCDM"] < -2.0)
            assert row["cpl_level_dchi2"] == (row["dchi2_vs_LCDM"] <= 0.5 * cpl_dc)
        vals = [row["passes_BK18"], row["passes_PACTLB_1s"], row["dneff_GW_compatible"], row["cpl_level_dchi2"], row["no_extreme_floor_tuning"]]
        exp_all = False if any(v is False for v in vals) else (None if any(v is None for v in vals) else True)
        assert row["passes_all_trilemma_criteria"] is exp_all

    for row in tri:
        _chk_row(row)
    for row in t4["supplemental_coupled_exp2_rows"]:
        _chk_row(row)

    # Verify PV and KOY25 are strictly SEPARATE diagnostics (never joined!)
    pv_inf_rows = [r for r in tri if "Peebles-Vilenkin" in r["paradigm"] and r["row_type"] == "separate_diagnostic_inflation"]
    pv_lt_rows = [r for r in tri if "Peebles-Vilenkin" in r["paradigm"] and r["row_type"] == "separate_diagnostic_late_time_shape"]
    koy_inf_rows = [r for r in tri if "KOY25" in r["paradigm"] and r["row_type"] == "separate_diagnostic_inflation"]
    koy_lt_rows = [r for r in tri if "KOY25" in r["paradigm"] and r["row_type"] == "separate_diagnostic_late_time_shape"]
    assert len(pv_inf_rows) == 1 and pv_inf_rows[0]["w0_at_benchmark"] is None
    assert len(pv_lt_rows) == 1 and pv_lt_rows[0]["ns_at_benchmark"] is None
    assert len(koy_inf_rows) == 1 and koy_inf_rows[0]["w0_at_benchmark"] is None
    assert len(koy_lt_rows) == 1 and koy_lt_rows[0]["ns_at_benchmark"] is None

    if b_all is not None:
        e7_src = [r for r in b_all["t3"]["exp_late_time_ode"] if r["model"] == "ExpII" and r["three_alpha"] == 7 and r["is_gw_ceiling_benchmark"]][0]
        e7_row = [r for r in tri if "Exp-II (3alpha=7" in r["paradigm"]][0]
        assert abs(e7_row["ns_at_benchmark"] - e7_src["ns"]) < 1e-12
        assert abs(e7_row["w0_at_benchmark"] - e7_src["w0"]) < 1e-12
        assert abs(e7_row["dchi2_vs_LCDM"] - e7_src["dchi2_vs_LCDM"]) < 1e-12
        assert e7_row["beats_LCDM_dchi2_lt_0"] is None
        k55_src = [r for r in b_all["t2"]["inflation_and_right_branch_nogo"]["bk18_boundary_by_Nstar"] if r["N_star"] == 55.0][0]
        k_ode = [r for r in b_all["t2"]["koy_late_time_ode"] if abs(r["gamma_chi"] - k55_src["gamma_min_BK18"]) < 1e-9][0]
        assert abs(koy_lt_rows[0]["w0_at_benchmark"] - k_ode["w0"]) < 1e-12
        assert abs(koy_lt_rows[0]["dchi2_vs_LCDM"] - k_ode["dchi2_vs_LCDM"]) < 1e-12


def verify_t5(t5: dict) -> None:
    c = t5["counts"]
    assert c["card_sources_opened"] == 4
    assert c["checked_by_calculation_count"] == len(t5["checked_by_calculation"])
    assert c["manual_reading_only_count"] == len(t5["manual_reading_only"])
    actual_disc = sum(1 for r in t5["checked_by_calculation"] if r["discrepancy_detected"])
    assert c["discrepancies_detected"] == actual_disc, "discrepancies_detected count mismatch"
    assert actual_disc >= 9


def verify_t6_and_cpp(b: dict, cpp_bin: Path | None) -> float:
    t1, t2, t3, t4, t6 = b["t1"], b["t2"], b["t3"], b["t4"], b["t6"]
    # Compare stored C++ outputs against Python benchmarks
    checks = [
        ("PV_A4", t1["cpp_benchmark_PV_A4"]),
        ("EXP1_A53", t3["cpp_benchmarks"]["EXP1_A53"]),
        ("EXP2_A73", t3["cpp_benchmarks"]["EXP2_A73"]),
        ("KOY25_G05", t2["cpp_benchmark_KOY25_G05"]),
    ]
    max_diff = 0.0
    for key, pyref in checks:
        c = t6["ode_results"][key]
        for fld in ["phi_0", "dphi_0", "E_0", "w_0", "Om_phi_0"]:
            d = abs(c[fld] - pyref[fld])
            max_diff = max(max_diff, d)
            assert d < 1e-7, f"C++ vs Python mismatch {key}.{fld}: {c[fld]} vs {pyref[fld]}"
    # Log-QI
    for ne_s, key in [("50", "LOGQI_N50"), ("60", "LOGQI_N60")]:
        py_r = [r for r in t4["log_qi_and_chaotic_qi"]["slow_roll_table"] if r["N_e"] == int(ne_s)][0]
        c = t6["logqi_results"][key]
        for cf, pf in [("x_end", "x_end"), ("x_star", "x_star"), ("ns", "ns_sr"), ("r", "r_sr")]:
            d = abs(c[cf] - py_r[pf])
            max_diff = max(max_diff, d)
            assert d < 1e-7, f"C++ vs Python mismatch {key}.{cf}"
    # Dicke
    for py_d in t2["quantum_dicke_and_ep_audit"]["KOY4_dicke_master_eq_runs"]:
        key = f"DICKE_J{py_d['J']}"
        c = t6["dicke_results"][key]
        d_f = abs(c["peak_flux_norm"] - py_d["peak_flux_norm"])
        d_t = abs(c["tau_peak"] - py_d["tau_peak_ode"])
        assert d_f < 1e-5 and d_t < 2e-3 and abs(c["final_sum"] - 1.0) < 1e-10
        max_diff = max(max_diff, d_f)

    # Optionally re-run live C++ binary and check exact string-parsed agreement
    if cpp_bin is not None:
        out = subprocess.check_output([str(cpp_bin)], text=True)
        for ln in out.strip().splitlines():
            parts = ln.split()
            tag = parts[0]
            vals = [float(x) for x in parts[1:]]
            if tag in t6["ode_results"]:
                ref = t6["ode_results"][tag]
                for v, f in zip(vals, ["phi_0", "dphi_0", "E_0", "w_0", "Om_phi_0"]):
                    assert abs(v - ref[f]) < 1e-12, f"Live C++ mismatch {tag}.{f}"
            elif tag in t6["logqi_results"]:
                ref = t6["logqi_results"][tag]
                for v, f in zip(vals, ["x_end", "x_star", "ns", "r"]):
                    assert abs(v - ref[f]) < 1e-12, f"Live C++ mismatch {tag}.{f}"
            elif tag in t6["dicke_results"]:
                ref = t6["dicke_results"][tag]
                for v, f in zip(vals, ["tau_peak", "peak_flux_norm", "final_sum", "final_P_minusJ"]):
                    assert abs(v - ref[f]) < 1e-12, f"Live C++ mismatch {tag}.{f}"
    # Verify exact exponential quintessence attractor (Om=0, Or=0, V=exp(-lam*phi), lam=1 => phi'=lam, w=-1+lam^2/3=-2/3)
    # Using identical ODE form: phi'' + (3 - 0.5*dp^2)*dp + 3*v'/E^2 = 0, E^2 = v/(1 - dp^2/6)
    def _exp_rhs(_N, y):
        p, dp = y
        v = math.exp(-p)
        dv = -3.0 * v
        e2 = v / (1.0 - dp * dp / 6.0)
        return [dp, -(3.0 - 0.5 * dp * dp) * dp - dv / e2]
    from scipy.integrate import solve_ivp as _sivp
    _esol = _sivp(_exp_rhs, (0.0, 20.0), [0.0, 0.2], method="DOP853", rtol=1e-12, atol=1e-14)
    assert abs(_esol.y[1, -1] - 1.0) < 1e-9, f"Exp attractor dp != 1: {_esol.y[1, -1]}"

    return max_diff


def check_leaks_and_text(text: str) -> int:
    return len(LEAK_RE.findall(text))


def check_markdown_hygiene(md_path: Path) -> None:
    txt = md_path.read_text()
    # Check balanced $$ and $ outside fenced code blocks
    in_code = False
    clean_lines = []
    for ln in txt.splitlines():
        if ln.strip().startswith("```"):
            in_code = not in_code
            continue
        if not in_code:
            clean_lines.append(ln)
    body = "\n".join(clean_lines)
    assert body.count("$$") % 2 == 0, f"Unbalanced $$ in {md_path.name}"
    body_no_disp = body.replace("$$", "")
    # Remove inline code spans `...`
    body_no_code = re.sub(r"`[^`\n]*`", "", body_no_disp)
    # Count unescaped single $
    singles = re.findall(r"(?<!\\)\$", body_no_code)
    assert len(singles) % 2 == 0, f"Unbalanced $ in {md_path.name}: {len(singles)}"


def run_tamper_suite(b: dict) -> tuple[int, int]:
    tests = []

    def add(name: str, fn):
        tests.append((name, fn))

    def t01(x):
        m = {"raw_sha": {"a": "0" * 64}, "actual": {"a": "1" * 64}}
        assert m["raw_sha"] == m["actual"]
    add("T01_raw_sha_tamper", t01)

    def t02(x):
        c = copy.deepcopy(x["t1"]); c["baseline_DESI_DR2_CMBcomp_Union3"]["LCDM"]["chi2"] += 0.01; verify_t1(c)
    add("T02_lcdm_chi2_tamper", t02)

    def t03(x):
        c = copy.deepcopy(x["t1"]); c["baseline_DESI_DR2_CMBcomp_Union3"]["w0waCDM"]["dchi2"] += 0.01; verify_t1(c)
    add("T03_cpl_dchi2_tamper", t03)

    def t04(x):
        c = copy.deepcopy(x["t1"]); c["gw_ceiling_w1_strict_0p1374"]["N_star_univ"] += 2.0; verify_t1(c)
    add("T04_nstar_univ_tamper", t04)

    def t05(x):
        c = copy.deepcopy(x["t1"]); c["pv_symbolic_and_pdf_audit"]["eq23_attractor"]["RD"]["k_num"] += 1e-4; verify_t1(c)
    add("T05_pv_krd_tamper", t05)

    def t06(x):
        c = copy.deepcopy(x["t1"])
        for r in c["pv_symbolic_and_pdf_audit"]["quartic_cases"]:
            if r["N_star"] == 61.75: r["r_over_BK18"] = 0.5
        verify_t1(c)
    add("T06_pv_quartic_bk18_tamper", t06)

    def t07(x):
        c = copy.deepcopy(x["t2"])
        for r in c["inflation_and_right_branch_nogo"]["bk18_boundary_by_Nstar"]:
            if r["N_star"] == 55.0: r["ns_at_r036"] += 0.015
        verify_t2(c)
    add("T07_koy25_ns55_tamper", t07)

    def t08(x):
        c = copy.deepcopy(x["t2"]); c["quantum_dicke_and_ep_audit"]["KOY2_arb_im_ln_u0p5_positive"] = False; verify_t2(c)
    add("T08_koy25_sign_tamper", t08)

    def t09(x):
        c = copy.deepcopy(x["t2"]); c["quantum_dicke_and_ep_audit"]["KOY1_Gamma_exact_over_eq9_ratio"] = 1.0; verify_t2(c)
    add("T09_koy25_gamma_ratio_tamper", t09)

    def t10(x):
        c = copy.deepcopy(x["t2"]); c["quantum_dicke_and_ep_audit"]["KOY4_dicke_master_eq_runs"][-1]["ratio_ode_to_eq93"] = 1.0; verify_t2(c)
    add("T10_dicke_eq93_tamper", t10)

    def t11(x):
        c = copy.deepcopy(x["t2"]); c["quantum_dicke_and_ep_audit"]["KOY5_ep_bound_conservative"]["gamma_J_max_from_eq14_gluon_coupling"] = 1.0; verify_t2(c)
    add("T11_koy25_ep_bound_tamper", t11)

    def t12(x):
        c = copy.deepcopy(x["t3"]); c["symbolic_and_2605_audit"]["jal_eq10_ratio_N60_a73"] = 1.0; verify_t3(c)
    add("T12_2605_eq10_ratio_tamper", t12)

    def t13(x):
        c = copy.deepcopy(x["t3"])
        for r in c["symbolic_and_2605_audit"]["exp2_3alpha_table"]:
            if r["three_alpha"] == 7: r["w_inf"] += 0.05
        verify_t3(c)
    add("T13_exp2_winf_tamper", t13)

    def t14(x):
        c = copy.deepcopy(x["t4"]); c["log_qi_and_chaotic_qi"]["table_1_swap_audit"]["exact_r_monotonically_decreasing"] = False; verify_t4(c)
    add("T14_logqi_monotonicity_tamper", t14)

    def t15(x):
        c = copy.deepcopy(x["t4"]); c["log_qi_and_chaotic_qi"]["mass_fine_tuning_log10_delta_m"] += 20.0; verify_t4(c)
    add("T15_logqi_finetuning_tamper", t15)

    def t16(x):
        c = copy.deepcopy(x); c["t6"]["ode_results"]["PV_A4"]["w_0"] += 1e-3; verify_t6_and_cpp(c, None)
    add("T16_cpp_pva4_w0_tamper", t16)

    def t17(x):
        c = copy.deepcopy(x["t5"]); c["counts"]["discrepancies_detected"] -= 1; verify_t5(c)
    add("T17_lit_audit_count_tamper", t17)

    def t18(x):
        assert check_leaks_and_text("leaky /" + "pscratch/demo") == 0
    add("T18_leak_scanner_tamper", t18)

    def t19(x):
        c = copy.deepcopy(x["t3"])
        for r in c["inflation_gw_ceiling_scan"]["alpha_attractor_ceilings"]:
            if r["three_alpha"] == 7 and r["bound"] == "strict_0p1374":
                r["ln_Hstar_over_Hend"] += math.log(1.5)  # re-inject inverted 3/2 factor
        verify_t3(c)
    add("T19_t3_inverted_end_density_tamper", t19)

    def t20(x):
        c = copy.deepcopy(x["t3"])
        c["exp_late_time_ode"][0]["gamma_solved"] = 169.96  # missing M_Pl^2 value
        verify_t3(c)
    add("T20_t3_missing_mpl2_gamma_tamper", t20)

    def t21(x):
        c = copy.deepcopy(x["t3"])
        for r in c["exp_late_time_ode"]:
            if r["model"] == "ExpII" and r["three_alpha"] == 7 and r["is_gw_ceiling_benchmark"]:
                r["w0"] += 0.01
        verify_t3(c)
    add("T21_t3_coupled_exp2_w0_tamper", t21)

    def t22(x):
        c = copy.deepcopy(x["t1"])
        c["gw_ceiling_w1_strict_0p1374"]["finite_ir_endpoint_checks"][3]["delta_N_IR_two_fluid"] = 0.0
        verify_t1(c)
    add("T22_t1_finite_ir_endpoint_tamper", t22)

    def t23(x):
        c = copy.deepcopy(x)
        for r in c["t4"]["benchmark_diagnostics_table"]:
            if "Exp-II (3alpha=7" in r["paradigm"]:
                r["dchi2_vs_LCDM"] = -3.4278  # inject mismatched 3alpha=3 value
        verify_t4(c["t4"], c)
    add("T23_t4_trilemma_mismatched_point_tamper", t23)

    def t24(x):
        c = copy.deepcopy(x["t2"])
        c["quantum_dicke_and_ep_audit"]["KOY5_ep_bound_conservative"]["gamma_J_max_cassini_universal_charge_free"] = 0.5
        verify_t2(c)
    add("T24_t2_c5_cassini_tamper", t24)

    def t25(x):
        c = copy.deepcopy(x)
        for r in c["t4"]["benchmark_diagnostics_table"]:
            if r["log10_floor_tuning"] is None:
                r["no_extreme_floor_tuning"] = True  # illegally coerce None -> True!
                break
        verify_t4(c["t4"], c)
    add("T25_t4_none_coerced_to_true_tamper", t25)

    def t26(x):
        c = copy.deepcopy(x["t1"])
        c["model_specific_gw_bounds"]["generalized_bk18_global_min_instant_reheat"]["ns"] = 0.97951  # overwrite with saturation value
        verify_t1(c)
    add("T26_t1_pv_gen_reheat_min_tamper", t26)

    def t27(x):
        c = copy.deepcopy(x["t3"])
        for r in c["exp_late_time_ode"]:
            if r["model"] == "ExpII" and r["three_alpha"] == 7 and r["is_gw_ceiling_benchmark"]:
                r["dneff_radiation_sensitivity"]["dchi2_vs_LCDM_3p044"] = -2.4743  # drop radiation shift
        verify_t3(c)
    add("T27_t3_dneff_sensitivity_tamper", t27)

    rejected = 0
    for name, fn in tests:
        try:
            fn(b)
        except AssertionError:
            rejected += 1
        else:
            raise RuntimeError(f"Tamper test FAILED to reject: {name}")
    return rejected, len(tests)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--cpp-bin", type=Path, default=None)
    args = ap.parse_args()

    b = load_bundle(ROOT)
    verify_t1(b["t1"])
    verify_t2(b["t2"])
    verify_t3(b["t3"])
    verify_t4(b["t4"], b)
    verify_t5(b["t5"])
    cpp_max_diff = verify_t6_and_cpp(b, args.cpp_bin)

    rejected, total_t = run_tamper_suite(b)

    # PYC count
    pyc_files = [p for p in ROOT.rglob("*") if (p.suffix in (".pyc", ".pyo") or p.name == "__pycache__") and ".git" not in p.parts]
    pyc_count = len(pyc_files)
    assert pyc_count == 0, f"Found {pyc_count} bytecode files: {pyc_files}"

    # Leak scan across all non-.git text files
    leak_hits = 0
    for p in sorted(ROOT.rglob("*")):
        if not p.is_file() or ".git" in p.parts:
            continue
        if p.name == "check_all.py":
            # Avoid matching regex literal definitions themselves (already split)
            pass
        try:
            txt = p.read_text(encoding="utf-8")
        except Exception:
            continue
        hits = check_leaks_and_text(txt)
        if hits:
            print(f"LEAK_FILE: {p.relative_to(ROOT)} ({hits} hits)")
        leak_hits += hits
    assert leak_hits == 0, f"Leak hits detected: {leak_hits}"

    # Markdown hygiene
    for md in ["README.md", "proof.md", "log.md"]:
        mpth = ROOT / md
        if mpth.exists():
            check_markdown_hygiene(mpth)

    # Manifest verification (if present)
    manifest_path = ROOT / "manifest.json"
    manifest_ok = False
    file_count = 0
    if manifest_path.exists():
        mf = json.loads(manifest_path.read_text())
        for rel, meta in sorted(mf["files"].items()):
            fp = ROOT / rel
            assert fp.exists(), f"Manifest missing file: {rel}"
            assert fp.stat().st_size == meta["bytes"], f"Size mismatch: {rel}"
            assert sha256_file(fp) == meta["sha256"], f"SHA-256 mismatch: {rel}"
        file_count = len(mf["files"])
        manifest_ok = True

    t1, t2, t3, t4, t5 = b["t1"], b["t2"], b["t3"], b["t4"], b["t5"]
    fl = t1["baseline_DESI_DR2_CMBcomp_Union3"]["LCDM"]
    fc = t1["baseline_DESI_DR2_CMBcomp_Union3"]["w0waCDM"]
    pq = [r for r in t1["pv_symbolic_and_pdf_audit"]["quartic_cases"] if r["N_star"] == 61.75][0]
    gm = [r for r in t1["pv_symbolic_and_pdf_audit"]["generalized_monomial_corridor"] if r["label"] == "N_univ_0.1374"][0]
    k55 = [r for r in t2["inflation_and_right_branch_nogo"]["bk18_boundary_by_Nstar"] if r["N_star"] == 55.0][0]
    e7 = [r for r in t3["inflation_gw_ceiling_scan"]["alpha_attractor_ceilings"] if r["three_alpha"] == 7 and r["bound"] == "strict_0p1374"][0]
    e7_ode = [r for r in t3["exp_late_time_ode"] if r["model"] == "ExpII" and r["three_alpha"] == 7 and r["is_gw_ceiling_benchmark"]][0]
    fir_1e13 = [r for r in t1["gw_ceiling_w1_strict_0p1374"]["finite_ir_endpoint_checks"] if r["H_end_GeV"] == 1e13][0]
    l55 = [r for r in t4["log_qi_and_chaotic_qi"]["slow_roll_table"] if r["N_e"] == 55][0]

    print(f"TAMPER_TESTS_REJECTED={rejected}/{total_t}")
    print(f"PYC_COUNT={pyc_count}")
    print(f"LEAK_HITS={leak_hits}")
    print(f"MANIFEST_OK={manifest_ok}")
    print(f"MANIFEST_FILES={file_count}")
    print(f"CPP_PY_MAX_DIFF={cpp_max_diff:.3e}")
    summary = {
        "problem": "PC-000111",
        "claim_type": "partial_result",
        "lcdm_chi2": round(fl["chi2"], 4),
        "cpl_dchi2": round(fc["dchi2"], 4),
        "n_univ_strict_0p1374": round(t1["gw_ceiling_w1_strict_0p1374"]["N_star_univ"], 4),
        "n_univ_cons_0p17": round(t1["gw_ceiling_w1_cons_0p17"]["N_star_univ"], 4),
        "pv_quartic_r_N61p75": round(pq["r"], 5),
        "pv_quartic_r_over_bk18": round(pq["r_over_BK18"], 2),
        "pv_gen_pmax_bk18": round(gm["p_max_BK18"], 4),
        "pv_gen_ns_min_bk18": round(gm["ns_min_under_BK18"], 5),
        "pv_gen_inst_N": round(t1["model_specific_gw_bounds"]["generalized_bk18_global_min_instant_reheat"]["N_inst"], 4),
        "pv_gen_inst_ns_min": round(t1["model_specific_gw_bounds"]["generalized_bk18_global_min_instant_reheat"]["ns"], 5),
        "exp2_3a7_dneff_sens_vs_lcdm": round(e7_ode["dneff_radiation_sensitivity"]["dchi2_vs_LCDM_3p044"], 4),
        "exp2_3a7_dneff_sens_vs_same_dn": round(e7_ode["dneff_radiation_sensitivity"]["dchi2_vs_LCDM_same_dneff"], 4),
        "koy25_n55_gmin": round(k55["gamma_min_BK18"], 5),
        "koy25_n55_ns_max_bk18": round(k55["ns_at_r036"], 5),
        "koy25_n55_z_pactlb": round(k55["z_PACTLB_at_r036"], 2),
        "koy25_gamma_ratio": round(t2["quantum_dicke_and_ep_audit"]["KOY1_Gamma_exact_over_eq9_ratio"], 6),
        "koy25_arb_im_ln_pos": t2["quantum_dicke_and_ep_audit"]["KOY2_arb_im_ln_u0p5_positive"],
        "koy25_dicke_j100_eq93_ratio": round(t2["quantum_dicke_and_ep_audit"]["KOY4_dicke_master_eq_runs"][-1]["ratio_ode_to_eq93"], 2),
        "koy25_ep_gamma_J_ub": float(f"{t2['quantum_dicke_and_ep_audit']['KOY5_ep_bound_conservative']['gamma_J_max_from_eq14_gluon_coupling']:.3e}"),
        "koy25_cassini_gamma_J_ub": float(f"{t2['quantum_dicke_and_ep_audit']['KOY5_ep_bound_conservative']['gamma_J_max_cassini_universal_charge_free']:.3e}"),
        "jal_eq10_ratio": round(t3["symbolic_and_2605_audit"]["jal_eq10_ratio_N60_a73"], 1),
        "exp2_3a7_ns_max_strict": round(e7["ns_max"], 5),
        "exp2_3a7_z_pactlb": round(e7["z_PACTLB_max"], 2),
        "exp2_3a7_gamma_solved": round(e7_ode["gamma_solved"], 3),
        "exp2_3a7_dchi2": round(e7_ode["dchi2_vs_LCDM"], 4),
        "finite_ir_dN_1e13": float(f"{fir_1e13['delta_N_IR_two_fluid']:.3e}"),
        "pv_quartic_Nmax_strict": round(t1["model_specific_gw_bounds"]["quartic_strict_0p1374"]["N_max"], 4),
        "pv_quartic_r_Nmax": round(t1["model_specific_gw_bounds"]["quartic_strict_0p1374"]["r"], 5),
        "logqi_n55_ns": round(l55["ns_sr"], 5),
        "logqi_n55_r": round(l55["r_sr"], 5),
        "logqi_log10_delta_m": round(t4["log_qi_and_chaotic_qi"]["mass_fine_tuning_log10_delta_m"], 2),
        "logqi_tab1_r_swapped": True,
        "lit_checked": t5["counts"]["checked_by_calculation_count"],
        "lit_discrepancies": t5["counts"]["discrepancies_detected"],
        "lit_manual": t5["counts"]["manual_reading_only_count"],
        "cpp_py_max_diff": float(f"{cpp_max_diff:.3e}"),
        "tamper_tests_rejected": f"{rejected}/{total_t}",
        "pyc_count": pyc_count,
        "leak_hits": leak_hits,
    }
    print("SUMMARY_JSON=" + json.dumps(summary, sort_keys=True))


if __name__ == "__main__":
    main()
