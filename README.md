# PC-111 — Do Primordial Inflation and Late-Time Acceleration Have a Common Origin?

**Claim type:** `partial result` (Revision 2; scoped strictly to the tested canonical single-field GR and eJBD benchmarks, priors, and reheating/exit assumptions; see Honest Limits in [proof.md](proof.md)).

This repository provides six independently verified analytical, numerical, C++17 cross-checked, and primary-source audit results toward OpenRSI Physics Commons problem **[PC-111](https://openrsi.foundation/openrsi-physics/#commons/p/PC-000111)** (`PC-000111`):

1. **Theorem 1 — Peebles–Vilenkin (1999) & Stiff-EOS GW Ceiling** (`scripts/prove_theorem_1.py`, `data/theorem_1_pv_analysis.json`): Exact symbolic/85-dps Arb audit of `astro-ph/9810509` (PRD 59, 063505; card source #2), stiff-EOS GW ceiling $N_* \le N_*^{\rm univ}(w, \Delta N_{\rm eff}^{\rm GW}) + \ln(H_*/H_{\rm end}) + \frac{1}{4}\ln(1 + 2^{\alpha_w/2}\varepsilon_{\rm IR})$ with explicit finite lower-endpoint qualification, model-specific Hubble-ratio bounds for quartic PV and generalized $|\phi|^{2p}$, and independently normalized late-time shape fits (re-solving $v_0$ at each trial cosmology) on official `DESI DR2 + CMBcomp + Union3` covariances.
2. **Theorem 2 — Kaneta–Oda–Yoshimura (2025) eJBD Benchmark Audit** (`scripts/prove_theorem_2.py`, `data/theorem_2_koy25_audit.json`): Both-branch analysis of `arXiv:2503.02409v2` printed Eq. (2) (card source #3 / INSPIRE `2896671`) explicitly stating canonical $\epsilon_V = 1$ exit and harmonic $w_{\rm reh} = 0$ assumptions, 85-dps Arb refutation of $\Re\langle\delta V_\chi\rangle < 0$, trace-anomaly / $\Gamma_B$ / Eq. (100) / Eq. (104) audits, Dicke master-equation integration exposing Eq. (93) double-counting, charge-free Cassini PPN bound ($|\gamma_J| < 4.80\times 10^{-3}$) plus illustrative DD10/MICROSCOPE estimate ($|\gamma_J| < 2.02\times 10^{-6}$), and matched-$\gamma_{\min}$ right-branch late-time shape fits.
3. **Theorem 3 — Two-Shoulder $\alpha$-Attractor (`Exp-I`/`Exp-II`) Coupled ODEs, GW Ceiling & `2605.00735` Audit** (`scripts/prove_theorem_3.py`, `data/theorem_3_alpha_attractor_ode.json`): Symbolic/85-dps Arb proof of $w_\infty = -1 + 2/(9\alpha)$, corrected model-specific $n_s$–$\Delta N_{\rm eff}^{\rm GW}$ ceiling (exact `2/(3-\epsilon_*)` end-density factor, full `tanh` potential ratio, finite lower endpoint, and $\epsilon_H = 1$ background ODE cross-check), fully coupled late-time ODE likelihoods solving $\gamma$ with `3 M_Pl^2 H_0^2`, inflation-normalized $M^2$, and freeze-out $\phi_f(T_{\rm reh}, H_{\rm end}, \gamma)$ at every trial cosmology, and printed-PDF audit of `arXiv:2605.00735v1`.
4. **Theorem 4 — Universal Pole/KKLTI Attractor, Logarithmic-QI & Chaotic-QI, Phase Sensitivity & Separate Diagnostics Table** (`scripts/prove_theorem_4.py`, `data/theorem_4_trilemma_nonflat_logqi.json`): Symbolic proof of Kallosh–Linde (`arXiv:2505.13646`) Sec. 13.2 attractors, full analysis of Mishra–Sahni (`arXiv:2402.04316`, card source #4) Logarithmic-QI Eq. (4.12) (Table 1 swapped $r$ column, $T_{\rm reh} \le T_{\max}^{\rm inst}$ check, and $10^{-111}$ mass tuning) and Chaotic-QI Eq. (4.8), freeze-out phase sensitivity demonstration, and diagnostics table keeping PV/KOY25 inflation vs. shape-fit rows separate, enforcing strict three-valued floor-tuning logic (`None` never coerced to `True`), and withdrawing $\Delta\chi^2$ flags on conditional fixed-$N_{\rm eff}=3.044$ `Exp-II` ceiling rows (alongside `dneff_extra` sensitivity diagnostics and consistent $T_{\rm reh}=10^{10}\,\mathrm{GeV}$ rows).
5. **Theorem 5 — Primary-Source Printed-PDF & Multi-Version Audit** (`scripts/audit_literature.py`, `data/theorem_5_literature_audit.json`): Separates `checked_by_calculation` findings (dynamically derived from JSON residuals) from `manual_reading_only` entries across all 4 card sources and 8 additional primary sources (including open PC-111 Issue `#10353`).
6. **Independent C++17 Cross-Check** (`scripts/crosscheck.cpp`, `data/theorem_6_cpp_crosscheck.json`): Zero-dependency C++17 RK4 integrator independently verifying late-time ODEs, Logarithmic-QI slow-roll quadrature, and the Dicke master equation.

## Reproduce offline

```bash
PYTHONDONTWRITEBYTECODE=1 bash verify.sh
```

Requires `bash`, `g++` (C++17), `python3` with `numpy`, `scipy`, `sympy`, `mpmath`, and `python-flint`. Optimized mode (`python3 -O scripts/check_all.py` and `PYTHONOPTIMIZE=1 python3 scripts/check_all.py`) is explicitly refused. All official raw BAO/CMB/SN files (`data/raw/`) are bundled for offline replay. Verification includes **27/27** adversarial tamper tests (`T01`–`T27`), `PYC_COUNT=0`, `LEAK_HITS=0`, independent coupled `Exp-II` re-integration, and SHA-256 manifest verification.

## License

Text and data: CC BY 4.0. Code (`scripts/`, `verify.sh`): Apache-2.0. See [LICENSE](LICENSE).

## Contributors

Xiao Huang | Duke University | https://orcid.org/0000-0002-8680-7029 | xiaohuang-6 | solver
