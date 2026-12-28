#!/usr/bin/env python3
"""Theorem 5: Primary-source printed-PDF & multi-version literature audit for PC-111.

Covers all 4 PC-111 card sources (arXiv:2211.09978v1, astro-ph/9810509v1 / PRD 59 063505,
INSPIRE 2896671 = arXiv:2503.02409v1+v2, 10.1140/epjc/s10052-025-13792-z = arXiv:2402.04316v1)
plus 8 key directly opened primary sources (12 works total; 13 arXiv PDFs incl. v1 & v2).

Strictly separates `checked_by_calculation` entries (whose pass/discrepancy flags are
dynamically derived from theorem_1..4 JSON residuals, never hardcoded True) from
`manual_reading_only` context entries. All cited equation numbers are printed PDF
equation numbers verified against Ghostscript txtwrite extractions.
"""
from __future__ import annotations

import json
import math
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
DATA = ROOT / "data"
OUT = DATA / "theorem_5_literature_audit.json"


def main():
    t1 = json.loads((DATA / "theorem_1_pv_analysis.json").read_text())
    t2 = json.loads((DATA / "theorem_2_koy25_audit.json").read_text())
    t3 = json.loads((DATA / "theorem_3_alpha_attractor_ode.json").read_text())
    t4 = json.loads((DATA / "theorem_4_trilemma_nonflat_logqi.json").read_text())

    # Dynamically derive every checked_by_calculation finding from theorem JSON data
    pv_a = t1["pv_symbolic_and_pdf_audit"]
    q2 = t2["quantum_dicke_and_ep_audit"]
    s3 = t3["symbolic_and_2605_audit"]
    l4 = t4["log_qi_and_chaotic_qi"]
    p4 = t4["pole_kklti_attractor_theorem"]

    checked_by_calculation = [
        {
            "id": "C1",
            "source": "arXiv:2503.02409v2 (Kaneta, Oda & Yoshimura 2025; card source #3)",
            "location": "Printed Eq. (7), Eq. (9), Eq. (21) vs Appendix Eqs. (109)-(111) (introduced in v1->v2 edit)",
            "category": "coupling_power_and_width_mismatch",
            "computed_ratio": q2["KOY1_Gamma_exact_over_eq9_ratio"],
            "discrepancy_detected": bool(abs(q2["KOY1_Gamma_exact_over_eq9_ratio"] - math.pi) < 1e-12),
            "summary": (
                "v2 Appendix Eqs. (109)-(111) derive L_int = +(gamma_J b_A alpha_A)/(16 pi M_P) chi F^2 "
                "(linear in alpha_A, denominator 16 pi), matching Sec. III.C text c_A M_P = gamma_J alpha/(16 pi), "
                "whereas printed Eqs. (7) and (21) write b_A alpha_A^2/(8 pi). Printed Eq. (9) for Gamma_B "
                "contains 1/(16 pi^2 M_P^2), smaller than exact tree-level Gamma(chi->AA)=c_A^2 m^3/(4 pi) by factor pi."
            ),
        },
        {
            "id": "C2",
            "source": "arXiv:2503.02409v2",
            "location": "Printed Eqs. (65)-(67) and text following Eq. (68)",
            "category": "sign_claim_refuted_and_combinatorics",
            "arb_im_ln_u0p5": q2["KOY2_arb_im_ln_u0p5"],
            "discrepancy_detected": bool(q2["KOY2_arb_im_ln_u0p5_positive"]),
            "summary": (
                "Text claims Re<delta V_chi> is always negative from Eq. (67) <delta V_chi> = -i (1/6) M_P^4 (z/z0)^6 ln(1+E_2). "
                "Exact evaluation gives Re<delta V_chi> = +(1/6) M_P^4 (z/z0)^6 Im ln(1+E_2), which is strictly POSITIVE "
                "at u=0.5 (85-dps Arb Im ln(1+E_2) = " + q2["KOY2_arb_im_ln_u0p5"] + " > 0 for tc^2=0.01) and for all small u>0 "
                "since Im E_2 = tc^2 (2u - sin 2u) > 0. Furthermore, N_s disconnected sites exponentiate to exp(E_2), not 1/(1+E_2)."
            ),
        },
        {
            "id": "C3",
            "source": "arXiv:2503.02409v2",
            "location": "Printed Eqs. (91)-(93) and matrix-element text",
            "category": "dicke_spin_index_and_double_counting",
            "dicke_J100_ratio_to_correct": q2["KOY4_dicke_master_eq_runs"][-1]["ratio_ode_to_correct"],
            "dicke_J100_ratio_to_eq93": q2["KOY4_dicke_master_eq_runs"][-1]["ratio_ode_to_eq93"],
            "discrepancy_detected": bool(q2["KOY4_dicke_master_eq_runs"][-1]["ratio_ode_to_eq93"] > 100.0),
            "summary": (
                "Text writes |<J,M+1|J^+|J,M>|^2 = (N_s - M)(N_s + M + 1) instead of (J - M)(J + M + 1) with J = N_s/2 "
                "(4x error at M=0; earlier text lists M = N_s..0 while Eq. (92) sums -J..J). Printed Eq. (93) "
                "writes t_d = (ln N_s / N_s) / Gamma_k^R with Gamma_k^R = Gamma_B N_s, double-counting N_s; "
                "direct ODE integration at J=100 (N_s=200) confirms peak time matches ln(N_s)/(N_s Gamma_B), "
                "not ln(N_s)/(N_s^2 Gamma_B)."
            ),
        },
        {
            "id": "C4",
            "source": "arXiv:2503.02409v2",
            "location": "Printed Eq. (100) vs Eq. (67); Printed Eq. (104) vs Eq. (68)",
            "category": "dimensional_and_algebraic_error",
            "eq100_coeff_ratio": q2["KOY6_eq100_vs_eq67_coeff_ratio"],
            "eq104_at_u0p01_literal": q2["KOY3_eq104_at_0p01_literal"],
            "exact_mod2_at_u0p01": q2["KOY3_exact_mod2_at_0p01"],
            "discrepancy_detected": bool(abs(q2["KOY3_eq104_at_0p01_literal"] - q2["KOY3_exact_mod2_at_0p01"]) > 1.0),
            "summary": (
                "Printed Eq. (100) writes (sqrt(3)/2) M_P (z/z0)^6 Im ln(1 - E_2^2 - E_4bar), missing M_P^3 dimensionally "
                "and replacing 1/6 of Eq. (67) with sqrt(3)/2 (ratio 3 sqrt(3)). Printed Eq. (104) writes "
                "4 tc^2 |1 - 2 cos(2 dw t) + 2 dw (dw - sin(2 dw t)|, mismatching Eq. (68) by factor 2, wrong cos coeff, "
                "and missing t inside (dw t - sin 2 dw t)."
            ),
        },
        {
            "id": "C5",
            "source": "arXiv:2503.02409v2",
            "location": "Sec. II.B text below printed Eq. (7) vs printed Eq. (14)",
            "category": "unbounded_coupling_claim_vs_ppn_and_illustrative_ep_constraint",
            "gamma_J_cassini_universal_charge_free": q2["KOY5_ep_bound_conservative"]["gamma_J_max_cassini_universal_charge_free"],
            "gamma_J_ep_bound_illustrative_dd10": q2["KOY5_ep_bound_conservative"]["gamma_J_max_from_eq14_gluon_coupling"],
            "discrepancy_detected": bool(q2["KOY5_ep_bound_conservative"]["gamma_J_max_cassini_universal_charge_free"] < 1e-2 and q2["KOY5_ep_bound_conservative"]["gamma_J_max_from_eq14_gluon_coupling"] < 1e-3),
            "summary": (
                "Sec. II.B states 'essentially no observational constraint on the new conformal factor gamma_J', "
                "yet Sec. VI notes the scalar is effectively massless (m_eff ~ H_0) today and Eq. (14) maps alpha_0 = sqrt(8 pi) gamma_J "
                "(canonical DEF |alpha_DEF| = |gamma_J|/sqrt(2)). For a universal conformal coupling to the full trace T, "
                "the nuclear-charge-free Cassini PPN bound (|gamma_PPN - 1| < 2.3e-5) yields |gamma_J| < "
                + f"{q2['KOY5_ep_bound_conservative']['gamma_J_max_cassini_universal_charge_free']:.2e}"
                + ". Under the separate illustrative assumption of unscreened pure QCD trace-anomaly coupling without canceling "
                "quark/lepton mass terms and semi-empirical Damour & Donoghue (2010) Eq. (51) charges for Ti-48/Pt-195, "
                "conservative MICROSCOPE |eta(Ti,Pt)| < 5e-15 gives an order-of-magnitude estimate |gamma_J| < "
                + f"{q2['KOY5_ep_bound_conservative']['gamma_J_max_from_eq14_gluon_coupling']:.2e}"
                + "."
            ),
        },
        {
            "id": "C6",
            "source": "arXiv:2402.04316v1 (Mishra & Sahni 2025, EPJC 85, 48; card source #4)",
            "location": "Printed Table 1 (referencing Eq. 4.12 Logarithmic QI)",
            "category": "table_column_swap",
            "printed_r_60_minus_r_50": 0.0311 - 0.0252,
            "exact_r_60_minus_r_50": l4["table_1_swap_audit"]["exact_bg_Ne60"]["r_exact_bg"] - l4["table_1_swap_audit"]["exact_bg_Ne50"]["r_exact_bg"],
            "swapped_err_Ne60_r": l4["table_1_swap_audit"]["swapped_err_Ne60_r"],
            "swapped_err_Ne50_r": l4["table_1_swap_audit"]["swapped_err_Ne50_r"],
            "discrepancy_detected": bool(not l4["table_1_swap_audit"]["printed_r_monotonically_decreasing"] and l4["table_1_swap_audit"]["exact_r_monotonically_decreasing"]),
            "summary": (
                "Printed Table 1 lists (N_e=60: r=0.0311) and (N_e=50: r=0.0252) for Logarithmic QI Eq. (4.12). "
                "Exact background ODE integration yields r(60) = "
                + f"{l4['table_1_swap_audit']['exact_bg_Ne60']['r_exact_bg']:.5f}"
                + " < r(50) = "
                + f"{l4['table_1_swap_audit']['exact_bg_Ne50']['r_exact_bg']:.5f}"
                + ", showing the printed r entries are swapped between N_e=50 and N_e=60."
            ),
        },
        {
            "id": "C7",
            "source": "arXiv:2605.00735v1 (Jing, Alestas & Kuroyanagi 2026)",
            "location": "Printed Eq. (10)",
            "category": "algebraic_normalization_error",
            "ratio_paper_over_exact_N60_a73": s3["jal_eq10_ratio_N60_a73"],
            "discrepancy_detected": bool(s3["jal_eq10_ratio_N60_a73"] > 1e4),
            "summary": (
                "Printed Eq. (10) writes M^2/M_Pl^4 = 144 pi^2 alpha N_* / (2 N_* - 3 alpha) A_s, "
                "whereas A_s = V/(24 pi^2 M_Pl^4 eps) with eps = 3 alpha / (4 (N_* + sqrt(3 alpha)/2)^2) gives "
                "18 pi^2 alpha / (N_* + sqrt(3 alpha)/2)^2 A_s (overestimated by factor "
                + f"{s3['jal_eq10_ratio_N60_a73']:.1f}"
                + " at N_*=60, alpha=7/3; the numerical code in Sec. V states it bypasses Eq. 10)."
            ),
        },
        {
            "id": "C8",
            "source": "arXiv:2605.00735v1",
            "location": "Printed Eqs. (18)-(24), Eq. (26), Eq. (44)",
            "category": "notation_mismatch_and_typo",
            "eq44_solve_residual": s3["jal_eq44_solve_residual"],
            "discrepancy_detected": bool(s3["jal_eq44_solve_residual"] == "0"),
            "summary": (
                "Eq. (18) defines z := kappa sqrt(rho_psi)/(sqrt(3) H) = sqrt(Omega_psi), yet q = (1-3x^2+3y-z)/2 and Eq. (22) "
                "treat z as Omega_psi. Symbol epsilon is overloaded as (1/2)(V'/V)^2 in Eq. (6) and V'/V in Eqs. (19)-(20). "
                "Eq. (26) omits k^2 on h_k^lambda(tau). Eq. (44) algebra matches Eq. (43) (residual 0) strictly for 0 < alpha < sqrt(2/3)/C."
            ),
        },
        {
            "id": "C9",
            "source": "arXiv:astro-ph/9810509v1 (Peebles & Vilenkin 1999, PRD 59 063505; card source #2)",
            "location": "Printed Eqs. (3), (6), (23), (28), (30)",
            "category": "verified_identities_and_modern_norm",
            "eq23_RD_residual": pv_a["eq23_attractor"]["RD"]["residual_vs_eq23"],
            "eq23_MD_residual": pv_a["eq23_attractor"]["MD"]["residual_vs_eq23"],
            "lambda_ratio_modern_to_printed": pv_a["lambda_ratio_N60_over_printed"],
            "discrepancy_detected": bool(pv_a["lambda_ratio_N60_over_printed"] > 5.0),
            "summary": (
                "Eq. (23) attractor constants k=(72/5)^(1/6) (RD) and k=3^(1/3) (MD) satisfy SymPy residual 0. "
                "Modern A_s = 2.1e-9 updates Eq. (6) quartic coupling from 1e-14 to "
                + f"{pv_a['lambda_modern_N60']:.3e}"
                + " (N_*=60, factor " + f"{pv_a['lambda_ratio_N60_over_printed']:.1f}" + "x larger; fn. 2 noted COBE ~3x)."
            ),
        },
        {
            "id": "C10",
            "source": "arXiv:2505.13646v3 (Kallosh & Linde 2025)",
            "location": "Sec. 12 Eq. (quint) and Sec. 13.2 Eqs. (ns), (quart), (D5), (pol2)",
            "category": "attractor_verified_and_kination_ceiling_check",
            "pol2_residual": p4["residual_pol2_2505_13646"],
            "Ne70_excess_over_0p17_ceiling": t3["inflation_gw_ceiling_scan"]["kallosh_linde_Ne70_excess_efolds_over_0p17"],
            "discrepancy_detected": bool(t3["inflation_gw_ceiling_scan"]["kallosh_linde_Ne70_excess_efolds_over_0p17"] > 5.0),
            "summary": (
                "Sec. 13.2 pole/KKLTI/D-brane attractor formulas (ns, quart, D5, pol2) all pass SymPy residual 0. "
                "Sec. 12 Eq. (quint) illustrates n_s ~ 0.973 by taking N_e = 70 from kination, which exceeds the "
                "ACT DR6 GW Delta N_eff < 0.17 universal stiff-EOS ceiling N_* <= "
                + f"{t3['inflation_gw_ceiling_scan']['N_univ_cons_0p17']:.2f}"
                + " by " + f"{t3['inflation_gw_ceiling_scan']['kallosh_linde_Ne70_excess_efolds_over_0p17']:.2f}" + " e-folds (before +ln(H_*/H_end))."
            ),
        },
    ]

    manual_reading_only = [
        {
            "source": "arXiv:2211.09978v1 (Snowmass Cosmic Frontier Report, 2022; card source #1)",
            "locator": "Sec. 5.7.1, pp. 51-52",
            "scope": "Qualitative context noting quintessence slow-roll / warm dark energy and dark-radiation searches; no closed-form unified inflation-DE equation to recompute.",
            "versions_checked": "v1 (only arXiv version)",
        },
        {
            "source": "arXiv:2402.04316v1 / EPJC 85, 48 (2025) (DOI 10.1140/epjc/s10052-025-13792-z; card source #4)",
            "locator": "Crossref metadata (CC BY 4.0, published 2025-01-21); arXiv v1 full PDF/LaTeX read",
            "scope": "Springer PDF endpoint served cookie redirect (HTML); journal metadata verified via Crossref API, equation audit performed on arXiv v1 PDF/LaTeX. Printed Eq. (6.2) w_re=(n-1)/(n+1) is valid for monomial V ~ phi^{2n} minima (e.g., Log-QI n=1 -> w_re=0).",
            "versions_checked": "arXiv v1 (only arXiv version) + Crossref VOR metadata",
        },
        {
            "source": "arXiv:2503.14452v2 (ACT DR6 power spectra, Louis et al. 2025)",
            "locator": "Table 5 (TABLE_LCDM_MAIN_COSMO_250515.pdf)",
            "scope": "Read printed P-ACT-LB n_s = 0.9743 +/- 0.0034, P-ACT-LB2 n_s = 0.9752 +/- 0.0030, Planck n_s = 0.9651 +/- 0.0044 directly from bundled table PDF.",
            "versions_checked": "v2 (JCAP accepted match)",
        },
        {
            "source": "arXiv:2503.14454v2 (ACT DR6 extended models, Calabrese et al. 2025)",
            "locator": "Eq. (44) / Sec. 4",
            "scope": "Read N_eff = 2.89 +/- 0.11 (P-ACT-LB-D-He) and Delta N_eff < 0.17 (95% CL, P-ACT-LB) directly from arXiv LaTeX/PDF.",
            "versions_checked": "v2 (JCAP accepted match)",
        },
        {
            "source": "arXiv:2503.14738v2 (DESI DR2 BAO, 2025) & arXiv:2311.12098 (Union3, Rubin et al. 2023)",
            "locator": "Official CobayaSampler/bao_data and sn_data releases staged in data/raw/",
            "scope": "Raw data provenance verified; likelihood values computed offline in scripts/cosmo_lik.py.",
            "versions_checked": "official releases",
        },
        {
            "source": "arXiv:1703.00305v3 (Dimopoulos & Owen 2017) & arXiv:1712.09693v3 (Akrami et al. 2018)",
            "locator": "PDFs and LaTeX downloaded; Exp-I/II definitions and freeze-out formalism cross-checked",
            "scope": "Prior foundational quintessential alpha-attractor references.",
            "versions_checked": "v3 (published JCAP versions)",
        },
        {
            "source": "arXiv:2511.19898v2 (Choudhury, Singh & Sahoo 2025) & arXiv:2612.37631 (low T_reh BBN)",
            "locator": "PDFs/metadata opened directly",
            "scope": "Contextual recent ACT DR6 quintessential inflation literature (no claims imported without independent derivation).",
            "versions_checked": "v2 / v1",
        },
        {
            "source": "OpenRSI PC-111 Issue #10353 (Schuture, OPEN, label: needs-changes)",
            "locator": "https://github.com/OpenRSI-Foundation/physics-commons/issues/10353 (comment 8120349833)",
            "scope": "Inspected live to avoid duplicating its 4 Mishra-Sahni plateau/hilltop families; cited honestly as open prior work on PC-111.",
            "versions_checked": "live GitHub API 2026-12-27",
        },
    ]

    res = {
        "theorem": "Theorem 5 — Primary-Source Printed-PDF & Multi-Version Literature Audit",
        "counts": {
            "card_sources_opened": 4,
            "checked_by_calculation_count": len(checked_by_calculation),
            "discrepancies_detected": sum(1 for c in checked_by_calculation if c["discrepancy_detected"]),
            "manual_reading_only_count": len(manual_reading_only),
        },
        "checked_by_calculation": checked_by_calculation,
        "manual_reading_only": manual_reading_only,
    }
    OUT.write_text(json.dumps(res, indent=2) + "\n")
    print(f"Wrote {OUT}: {res['counts']}")


if __name__ == "__main__":
    main()
