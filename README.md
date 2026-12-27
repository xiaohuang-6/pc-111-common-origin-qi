# PC-111 — Do Primordial Inflation and Late-Time Acceleration Have a Common Origin?

**Claim type:** `partial result` (within canonical single-field GR and extended Jordan–Brans–Dicke gravity as tested below; see Honest Scope in [proof.md](proof.md)).

This repository provides six independently verified analytical, numerical, C++17 cross-checked, and primary-source audit results toward OpenRSI Physics Commons problem **[PC-111](https://openrsi.foundation/openrsi-physics/#commons/p/PC-000111)** (`PC-000111`):

1. **Theorem 1 — Peebles–Vilenkin (1999) & Universal Stiff-EOS GW Ceiling** (`scripts/prove_theorem_1.py`, `data/theorem_1_pv_analysis.json`): Exact symbolic/85-dps Arb audit of `astro-ph/9810509` (PRD 59, 063505; card source #2), first-principles universal stiff-EOS ceiling $N_* \le N_*^{\rm univ}(w, \Delta N_{\rm eff}^{\rm GW}) + \ln(H_*/H_{\rm end})$, generalized monomial $|\phi|^{2p}$ BK18 vs. P-ACT-LB corridor, and exact late-time ODE fits to official `DESI DR2 + CMBcomp + Union3` covariances.
2. **Theorem 2 — Kaneta–Oda–Yoshimura (2025) eJBD Exclusion & Preheating Audit** (`scripts/prove_theorem_2.py`, `data/theorem_2_koy25_audit.json`): Complete both-branch exclusion of `arXiv:2503.02409v2` printed Eq. (2) (card source #3 / INSPIRE `2896671`), 85-dps Arb refutation of the $\Re\langle\delta V_\chi\rangle < 0$ claim, exact trace-anomaly / $\Gamma_B$ / Eq. (100) / Eq. (104) audits, direct Dicke master-equation integration exposing the Eq. (93) $N_s$ double-counting, and conservative MICROSCOPE equivalence-principle bound on $|\gamma_J|$ via Eq. (14).
3. **Theorem 3 — Two-Shoulder $\alpha$-Attractor (`Exp-I`/`Exp-II`) Exact ODE, GW Ceiling & `2605.00735` Audit** (`scripts/prove_theorem_3.py`, `data/theorem_3_alpha_attractor_ode.json`): Symbolic and 85-dps Arb proof of $w_\infty = -1 + 2/(9\alpha)$, exact $n_s$–$\Delta N_{\rm eff}^{\rm GW}$ ceiling, full late-time ODE likelihood scans on `DESI DR2 + CMBcomp + Union3`, and printed-PDF audit of `arXiv:2605.00735v1`.
4. **Theorem 4 — Universal Pole/KKLTI Attractor, Logarithmic-QI & Chaotic-QI, Phase Sensitivity & 5-Paradigm Trilemma** (`scripts/prove_theorem_4.py`, `data/theorem_4_trilemma_nonflat_logqi.json`): Symbolic proof of Kallosh–Linde (`arXiv:2505.13646`) Sec. 13.2 attractors, full analysis of Mishra–Sahni (`arXiv:2402.04316`, card source #4) Logarithmic-QI Eq. (4.12) (exposing the swapped $r$ column in printed Table 1 and $10^{-111}$ mass tuning) and Chaotic-QI Eq. (4.8), freeze-out phase sensitivity demonstration, and unified 5-paradigm scorecard.
5. **Theorem 5 — Primary-Source Printed-PDF & Multi-Version Audit** (`scripts/audit_literature.py`, `data/theorem_5_literature_audit.json`): Separates `checked_by_calculation` findings (dynamically derived from JSON residuals) from `manual_reading_only` entries across all 4 card sources and 8 additional primary sources (including open PC-111 Issue `#10353`).
6. **Independent C++17 Cross-Check** (`scripts/crosscheck.cpp`, `data/theorem_6_cpp_crosscheck.json`): Zero-dependency C++17 RK4 integrator independently verifying late-time ODEs, Logarithmic-QI slow-roll quadrature, and the Dicke master equation.

## Reproduce offline

```bash
PYTHONDONTWRITEBYTECODE=1 bash verify.sh
```

Requires `bash`, `g++` (C++17), `python3` with `numpy`, `scipy`, `sympy`, `mpmath`, and `python-flint`. Optimized mode (`python3 -O scripts/check_all.py`) is explicitly refused. All official raw BAO/CMB/SN files (`data/raw/`, 36 KB) are bundled for offline replay.

## License

Text and data: CC BY 4.0. Code (`scripts/`, `verify.sh`): Apache-2.0. See [LICENSE](LICENSE).

## Contributors

Xiao Huang | Duke University | https://orcid.org/0000-0002-8680-7029 | xiaohuang-6 | solver
