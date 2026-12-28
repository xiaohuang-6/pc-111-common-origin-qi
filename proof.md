# PC-111: Common-Origin Tests, Exclusion Theorems, and Primary-Source Audits for Single-Field Quintessential Inflation

**Problem:** [PC-111 — Do primordial inflation and late-time acceleration have a common origin?](https://openrsi.foundation/openrsi-physics/#commons/p/PC-000111) (`PC-000111`)

**Claim type:** `partial result` (Revision 2)

## Executive Summary and Honest Scope

This work does **not** settle whether primordial inflation and late-time cosmic acceleration share a common physical origin across all extensions of General Relativity or multi-field/non-canonical theories. It delivers **five certified analytical, numerical, and primary-source results** plus an **independent C++17 cross-check** restricted to the tested benchmark potentials, priors, and reheating/freeze-out histories for canonical single-field quintessential-inflation (QI) models and the extended Jordan–Brans–Dicke (eJBD) potential cited on the `PC-111` problem card:

- **Relation to open prior work:** Open submission `#10353` (labeled `needs-changes`) analyzed the four Mishra–Sahni (`arXiv:2402.04316`) plateau and hilltop families (`KKLT` and `Exp` plateau/hilltop). To avoid duplication and contribute genuinely novel work, we address: (i) the foundational **Peebles–Vilenkin (1999)** family (`astro-ph/9810509`, card source #2); (ii) the **Kaneta–Oda–Yoshimura (2025)** eJBD model (`arXiv:2503.02409v2`, card source #3 / `INSPIRE 2896671`), untouched by `#10353`; (iii) coupled inflation-to-dark-energy ODEs and `arXiv:2605.00735v1` equation audit of **two-shoulder $\alpha$-attractors** (`Exp-I` and `Exp-II`); (iv) **Mishra–Sahni Logarithmic-QI (Eq. 4.12) and Chaotic-QI (Eq. 4.8)** (`arXiv:2402.04316v1`, card source #4), untouched by `#10353`, plus the **universal pole/KKLTI attractor theorem** and a **freeze-out phase sensitivity demonstration** motivated by reviewer comment `8120349833` on `#10353`; and (v) an independent **C++17 RK4 cross-check** across ODE, quadrature, and Dicke systems.

All late-time cosmological likelihoods use the official bundled `DESI DR2` BAO (`13x13`), `arXiv:2503.14738` compressed CMB (`CamSpec` $(\theta_*, \omega_b, \omega_{bc})$), and `Union3` (`22x22`) covariances (`data/raw/`). Re-minimizing $(\omega_b, \omega_{bc}, h)$ yields baseline $\Lambda$CDM $\chi^2 = 43.2291$ and CPL $w_0w_a$CDM $\chi^2 = 29.5052$ ($\Delta\chi^2 = -13.7239$, $w_0 = -0.6871$, $w_a = -0.9947$). Inflationary benchmarks use ACT DR6 `P-ACT-LB` $n_s = 0.9743 \pm 0.0034$ (`arXiv:2503.14452v2` Table 5), `P-ACT-LB-D-He` $N_{\rm eff} = 2.89 \pm 0.11$ (`arXiv:2503.14454v2` Eq. 44), conservative `P-ACT-LB` $\Delta N_{\rm eff} < 0.17$ (95% CL), and `BICEP/Keck BK18` $r < 0.036$ (95% CL).

## Theorem 1 — Peebles–Vilenkin (1999) and Stiff-EOS GW Ceiling

**Source audited:** P. J. E. Peebles and A. Vilenkin, *Phys. Rev. D* 59, 063505 (1999), `arXiv:astro-ph/9810509v1` (card source #2). Verified in `scripts/prove_theorem_1.py` (`data/theorem_1_pv_analysis.json`).

### 1.1 Stiff-EOS $N_*$ Ceiling and Finite Lower-Endpoint Qualification

For any canonical single-field model with post-inflationary constant EOS $w \in (1/3, 1]$, horizon matching gives

$$N_* = \ln\!\left(\frac{H_*}{k_*}\right) + \ln\!\left(\frac{T_0}{T_{\rm reh}}\right) + \frac{1}{3}\ln\!\left(\frac{g_{*s,0}}{g_{*,\rm reh}}\right) - \frac{1}{3(1+w)}\ln\!\left(\frac{\rho_{\rm end}}{\rho_{\rm reh}}\right),$$

with $\rho_{\rm reh} = \frac{\pi^2}{30}g_{*,\rm reh} T_{\rm reh}^4$ and $\rho_{\rm end} = 3 H_{\rm end}^2 M_{\rm Pl}^2$. The stiff-era tensor transfer amplitude (with $p_\tau = 2/(1+3w)$, $\nu_w = (3-3w)/(2(1+3w))$, $\alpha_w = 2(3w-1)/(1+3w)$) yields

$$A(w) = \frac{2}{\pi}\,2^{2\nu_w}\,\Gamma(1+\nu_w)^2\,p_\tau^{-(1+2\nu_w)}, \qquad A(1) = \frac{4}{\pi} = 1.27324,$$

and two-fluid equality factor $C(w) = A(w)2^{\alpha_w/2}$ ($C(1) = 4\sqrt{2}/\pi = 1.80063$). Integrating the sharp-cutoff gravitational-wave spectrum from the finite lower endpoint $k_{\rm eq} = \sqrt{2}\,k_{r,\rm eq}$ to $k_{\rm end}$,

$$\int_{k_{\rm eq}}^{k_{\rm end}} d\ln k\, h^2\Omega_{\rm GW}(k) = g_{\rm gw}(w)\,\frac{\rho_{\rm end}}{M_{\rm Pl}^4}\left[\left(\frac{\rho_{\rm end}}{\rho_{\rm reh}}\right)^{\frac{3w-1}{3(1+w)}} - 2^{\alpha_w/2}\right] \le K_{\Delta N_{\rm eff}}\Delta N_{\rm eff}^{\rm GW},$$

with $K_{\Delta N_{\rm eff}} = \frac{7}{8}(4/11)^{4/3}\Omega_{\gamma,0}h^2$ and $g_{\rm gw}(1) = 5.8087 \times 10^{-8}$ ($g_* = 106.75$), yields the exact bound

$$N_* \le N_*^{\rm univ}(w, \Delta N_{\rm eff}^{\rm GW}) + \ln\!\left(\frac{H_*}{H_{\rm end}}\right) + \frac{1}{4}\ln\!\left(1 + 2^{\alpha_w/2}\,\varepsilon_{\rm IR}\right), \qquad \varepsilon_{\rm IR} \equiv \frac{g_{\rm gw}(w)\,\rho_{\rm end}/M_{\rm Pl}^4}{K_{\Delta N_{\rm eff}}\Delta N_{\rm eff}^{\rm GW}}.$$

**Qualification of scale cancellation:** Exact cancellation of $H_{\rm end}$ and $T_{\rm reh}$ holds strictly in the asymptotic UV-dominated limit $k_{\rm end}/k_{\rm eq} \gg 1$ ($\varepsilon_{\rm IR} \ll 1$; 80-dps `mpmath` check across $H_{\rm end} \in [10^8, 10^{13}]\,\mathrm{GeV}$ has max asymptotic error $7.11 \times 10^{-15}$). Retaining the finite lower endpoint adds the strictly positive, $H_{\rm end}$-dependent term $\Delta N_{\rm IR}^{\rm 2f} = \frac{1}{4}\ln(1 + 2^{\alpha_w/2}\varepsilon_{\rm IR})$ (single-fluid $k_{\rm reh}=k_{r,\rm eq}$ replaces $2^{\alpha_w/2}$ by $1$). Across the physical range tested here, $\Delta N_{\rm IR}^{\rm 2f}$ is tiny: for `P-ACT-LB-D-He` exact one-sided 95% CL $\Delta N_{\rm eff}^{\rm GW} < 0.13738$, $\Delta N_{\rm IR}^{\rm 2f} = 1.35 \times 10^{-12}$ at $H_{\rm end} = 10^{13}\,\mathrm{GeV}$ ($k_{\rm end}/k_{\rm eq} = 1.86\times 10^{11}$), $1.35 \times 10^{-10}$ at $10^{14}\,\mathrm{GeV}$, and $1.35 \times 10^{-8}$ at $10^{15}\,\mathrm{GeV}$. As $\rho_{\rm reh} \to \rho_{\rm end}$ (instant reheating), $X \equiv (\rho_{\rm end}/\rho_{\rm reh})^{(3w-1)/(3(1+w))} \to 2^{\alpha_w/2}$, the stiff era vanishes, and the GW bound ceases to restrict $N_*$.

| Bound | $\Delta N_{\rm eff}^{\rm GW}$ | $N_*^{\rm univ}(w=1)$ | $T_{\rm reh}^{\min,\rm 2f}(10^{13}\,\mathrm{GeV})$ | $\Delta N_{\rm IR}^{\rm 2f}(10^{13}\,\mathrm{GeV})$ |
|---|---:|---:|---:|---:|
| `P-ACT-LB-D-He` (exact 1-sided 95% CL) | `0.13738` | `61.7487` | $7.27 \times 10^6\,\mathrm{GeV}$ | $1.35 \times 10^{-12}$ |
| `P-ACT-LB` (conservative 95% CL) | `0.17` | `61.8020` | $6.20 \times 10^6\,\mathrm{GeV}$ | $1.09 \times 10^{-12}$ |
| Planck + BBN | `0.29` | `61.9355` | $4.15 \times 10^6\,\mathrm{GeV}$ | — |

### 1.2 Model-Specific Hubble-Ratio Bounds for Quartic PV and Generalized $|\phi|^{2p}$

For monomial inflation $V \propto |\phi|^{2p}$, $\epsilon_V = 1$ gives $\phi_{\rm end}^2 = 2p^2$ and $\phi_*^2 = 4p(N_* + p/2)$, so $n_s = 1 - (p+1)/(N_* + p/2)$, $r = 8p/(N_* + p/2)$ (`SymPy` residuals `0`), and the model-specific Hubble ratio (using $\rho_{\rm end} = 3 H_{\rm end}^2 M_{\rm Pl}^2 = \frac{3}{2}V_{\rm end}$) is

$$\ln\!\left(\frac{H_*}{H_{\rm end}}\right) = \frac{1}{2}\ln\!\left(\frac{2}{3 - \epsilon_*}\right) + \frac{p}{2}\ln\!\left(\frac{2N_* + p}{p}\right).$$

Solving the fixed point $N_{\max} = N_*^{\rm univ} + \ln(H_*/H_{\rm end}) + \Delta N_{\rm IR}^{\rm 2f}$ self-consistently with $A_s = 2.1 \times 10^{-9}$:

- **Quartic PV ($p = 2$, printed Eq. 5):** At instantaneous reheating ($\rho_{\rm reh}=\rho_{\rm end}$, $T_{\max} = 1.37\times 10^{15}\,\mathrm{GeV}$, $\Delta N_{\rm eff}^{\rm GW} = 0$), $N_{\rm inst} = 58.39$ gives $r = 0.26938$ (`7.48x` above `BK18`) and $n_s = 0.94949$ (`-7.30σ`). At the GW-ceiling saturation point (`strict_0p1374`), $\ln(H_*/H_{\rm end}) = 4.0007$ gives $N_{\max} = 65.75$ ($\Delta N_{\rm IR}^{\rm 2f} = 6.64\times 10^{-14}$), $T_{\rm reh}^{\min} = 3.59 \times 10^5\,\mathrm{GeV}$, $r = 0.23970$ (`6.66x` above `BK18`), and $n_s = 0.95506$ (`-5.66σ` from `P-ACT-LB`; `cons_0p17`: $N_{\max} = 65.80$, $r = 0.23951$, $n_s = 0.95509$). Note that free-rolling kination + RD from $T_{\rm reh}^{\min} = 3.59\times 10^5\,\mathrm{GeV}$ gives $N_{\rm kin} = 14.65$ and $|\Delta\phi| = 38.05\,M_{\rm Pl}$, **not** the separate Eq. (22) gravitational-reheating benchmark $\phi_f = 63\,M_{\rm Pl}$; therefore the inflation and late-time shape-fit diagnostics are kept strictly separate below. (For comparison at fixed $N_* = 61.75$: $r = 0.25498$, `7.08x`; even at $N_* = 70$: $r = 0.22535$, `6.26x`.)
- **Generalized $|\phi|^{2p} \leftrightarrow \phi^{-\alpha}$ (minimized over allowed $w=1$ reheating histories):** Along the `BK18` boundary $r = 0.036$, $p_{\max}(N_*) = 0.036 N_*/(8 - 0.018)$ and $n_s^{\min}(N_*) = 1 - (p_{\max}(N_*)+1)/(N_* + p_{\max}(N_*)/2)$ is **strictly increasing** in $N_*$ (since $\partial n_s/\partial p < 0$ and $dn_s^{\min}/dN_* > 0$). Thus the GW-saturation value $n_s = 0.97951$ (`+1.53σ`) at $N_* = N_{\max} = 62.40$ ($p_{\max} = 0.28145$, $2p \le 0.5629$, $T_{\rm reh}^{\min} = 4.34\times 10^7\,\mathrm{GeV}$; `cons_0p17`: $N_{\max} = 62.46$, $p_{\max} = 0.28170$, $n_s = 0.97953$) holds **only at the saturation point**, not across all allowed reheating histories. Minimizing over $T_{\rm reh} \in [T_{\rm reh}^{\min}, T_{\max}^{\rm inst}]$ yields the global minimum at **instantaneous reheating** ($\Delta N_{\rm eff}^{\rm GW} = 0$, $T_{\max}^{\rm inst} = 4.35\times 10^{15}\,\mathrm{GeV}$): $N_{\rm inst} = 56.23$, $p_{\max} = 0.25363$ ($2p \le 0.5073$), and $n_s \ge 0.97776$ (`+1.02σ` from `P-ACT-LB`). For intermediate examples: $p = 0.24, N_* = 57$ gives $r = 0.03361, n_s = 0.97829$ (`+1.17σ`); $N_* = 57, r = 0.036$ gives $p_{\max} = 0.25708, n_s = 0.97800$; $N_* = 60, r = 0.036$ gives $p_{\max} = 0.27061, n_s = 0.97887$.

### 1.3 Printed-PDF Audit and Independently Normalized Late-Time Shape Fits

- Printed Eq. (3): $m_{\rm pl} = (8\pi G/3)^{-1/2} = 4.2 \times 10^{18}\,\mathrm{GeV}$ (exact: $4.218 \times 10^{18}\,\mathrm{GeV}$).
- Printed Eq. (6): $\lambda = 10^{-14}$; modern $A_s = 2.1 \times 10^{-9}$ requires $\lambda = 3\pi^2 A_s / [8(N_*+1)^3] = 3.424 \times 10^{-14}$ at $N_* = 60$ (`3.42x`, matching fn. 2's COBE factor $\sim 3$).
- Printed Eq. (23): $\phi = k \lambda^{1/6} M^{4/3} t^{1/3}$ passes `SymPy` residual `0` and 85-dps Arb residual $\le 3.73 \times 10^{-84}$ for $k_{\rm RD} = (72/5)^{1/6} = 1.55977$ and $k_{\rm MD} = 3^{1/3} = 1.44225$.
- Printed Eq. (30): $r_n = (3/N_s)(N_n/N_{\rm th})^{1/3}$ gives $0.3489$ (SM Higgs, $N_s = 4$) and $0.0134$ (MSSM, $N_s = 104$).

Late-time `DOP853` ODE integrations of $V = V_0/\phi^\alpha$ from $z = 10^5$ to $z = 0$ are **independently normalized shape fits**: $v_0 = V_0/(3 M_{\rm Pl}^2 H_0^2)$ is re-solved to match $\Omega_{\rm DE,0}$ at every trial cosmology $(\omega_b, \omega_{bc}, h)$, decoupling $V_0$ (equivalently $M$ in PV Eq. 5) from inflationary $\lambda$:

| $\alpha$ | $\phi_f/M_{\rm Pl}$ | $w_0$ | $w_a^{\rm eff}$ | Profiled $\chi^2$ | $\Delta\chi^2$ vs. $\Lambda$CDM |
|---:|---:|---:|---:|---:|---:|
| 4 | 63.0 | `-0.99939` | `-0.00087` | `43.1844` | `-0.0447` |
| 4 | 40.0 | `-0.99848` | `-0.00216` | `43.1188` | `-0.1103` |
| 4 | 20.0 | `-0.99395` | `-0.00854` | `42.7991` | `-0.4299` |
| 4 | 10.0 | `-0.97612` | `-0.03277` | `41.6865` | `-1.5426` |
| 2 | 20.0 | `-0.99848` | `-0.00215` | `43.1189` | `-0.1102` |
| 6 | 20.0 | `-0.98642` | `-0.01901` | `42.3013` | `-0.9277` |

At $\phi_f = 63\,M_{\rm Pl}$, the shape fit is statistically indistinguishable from $\Lambda$CDM ($\Delta\chi^2 = -0.0447$); even at $\phi_f = 10\,M_{\rm Pl}$, $\Delta\chi^2 = -1.5426$ (far short of CPL's $-13.7239$).

## Theorem 2 — Kaneta–Oda–Yoshimura (2025) eJBD Benchmark Exclusion and Preheating Audit

**Source audited:** K. Kaneta, K. Oda, and M. Yoshimura, *A common origin of two accelerating universes: inflation and dark energy*, `arXiv:2503.02409v2` (card source #3 / `INSPIRE 2896671`; `v1` vs. `v2` diffed directly). Verified in `scripts/prove_theorem_2.py` (`data/theorem_2_koy25_audit.json`).

### 2.1 Benchmark Both-Branch Tension for Printed Eq. (2) (Explicit Assumptions)

Printed Eq. (2) sets $V_\chi(\chi) = V_0 x^2 e^{-\gamma_\chi x}$ with $x \equiv \chi/M_{\rm P}$ and $\gamma_\chi > 0$ in the Einstein frame, giving exact slow-roll parameters (`SymPy` residual `0` for $dN/dx = x/(2 - \gamma_\chi x)$):

$$\epsilon_V(x) = \frac{1}{2}\left(\frac{2}{x} - \gamma_\chi\right)^2, \qquad \eta_V(x) = \gamma_\chi^2 - \frac{4\gamma_\chi}{x} + \frac{2}{x^2}, \qquad \lambda(x) \equiv -\frac{V'}{V} = \gamma_\chi - \frac{2}{x}.$$

**Assumed exit and reheating history (scope boundary):**
- **Right branch ($x > 2/\gamma_\chi$):** Under canonical single-field slow-roll graceful exit ($\epsilon_V = 1$, no auxiliary waterfall field or non-canonical kinetic term), $\sup \epsilon_V = \gamma_\chi^2/2$ requires $\gamma_\chi > \sqrt{2}$, whereas Copeland–Liddle–Wands asymptotic tail acceleration ($w_\infty < -1/3$) requires $\gamma_\chi < \sqrt{2}$ (disjoint).
- **Left branch ($0 < x < 2/\gamma_\chi$):** Assuming reheating occurs in the harmonic well $V_{\rm HO} = (V_0/M_{\rm P}^2)\chi^2$ ($w_{\rm reh} = 0$, $N_* \lesssim 57.5$), `BK18` ($r \le 0.036$) enforces $\gamma_\chi \ge \gamma_{\min}(N_*)$ and an upper bound on $n_s$. If instead a non-harmonic stiff reheating phase increased $N_*$ to $60\text{--}65$, the `P-ACT-LB` pull softens as shown below. Furthermore, left-branch inflation rolls toward the local minimum $x = 0$, not across the barrier peak $x = 2/\gamma_\chi$ onto the right-branch tail.

| $N_*$ | $\gamma_{\min}(r \le 0.036)$ | $n_s^{\max}$ (BK18) | `P-ACT-LB` pull | Unconstrained $n_s^{\max}$ (at $r$) |
|---:|---:|---:|---:|---:|
| 50.0 | `0.12739` | `0.95768` | `-4.89σ` | `0.96284` (`r = 0.0950`) |
| 55.0 | `0.11510` | `0.96231` | `-3.53σ` | `0.96620` (`r = 0.0842`) |
| 57.0 | `0.11068` | `0.96390` | `-3.06σ` | `0.96737` (`r = 0.0804`) |
| 60.0 | `0.10451` | `0.96606` | `-2.42σ` | `0.96899` (`r = 0.0753`) |
| 62.0 | `0.10066` | `0.96736` | `-2.04σ` | `0.96998` (`r = 0.0767`) |
| 65.0 | `0.09526` | `0.96914` | `-1.52σ` | `0.97136` (`r = 0.0723`) |

Thus, strictly under the tested potential (printed Eq. 2, not variants in `arXiv:2405.13402`), canonical $\epsilon_V = 1$ exit, and harmonic $w_{\rm reh} = 0$ reheating ($N_* \le 57$), joint `BK18` + `P-ACT-LB` disfavors the left branch at $\ge 3.06\sigma$ (softening to `-2.42σ` at $N_* = 60$ and marginal `-1.52σ` at $N_* = 65$).

### 2.2 Five Verified Audit Findings on `2503.02409v2` (`C1`–`C5`)

1. **Trace-anomaly coupling & $\Gamma_B$ mismatch (`C1`):** Diffing `v1` vs. `v2` shows that `v2` added Appendix Eqs. (109)–(111), deriving $\mathcal{L}_{\rm int} = +\frac{\gamma_J b_A \alpha_A}{16\pi M_{\rm P}}\chi F^2$ (linear in $\alpha_A$, denominator $16\pi$, consistent with Sec. III.C text $c_A M_{\rm P} = \gamma_J\alpha/(16\pi)$). Yet printed Eqs. (7) and (21) write $b_A\alpha_A^2/(8\pi)$. Moreover, exact tree-level decay $\Gamma(\chi \to AA) = g_{\rm eff}^2 m_\chi^3/(64\pi) = \gamma_J^2(b_A\alpha_A/(8\pi))^2 m_\chi^3/(16\pi M_{\rm P}^2)$ exceeds printed Eq. (9) by exactly $\pi$.
2. **Refutation of $\Re\langle\delta V_\chi\rangle < 0$ everywhere (`C2`):** Printed Eq. (67) reads $\langle\delta V_\chi\rangle = -i\frac{1}{6}M_{\rm P}^4(z/z_0)^6\ln(1+{\cal E}_2)$, hence $\Re\langle\delta V_\chi\rangle = +\frac{1}{6}M_{\rm P}^4(z/z_0)^6 \operatorname{Im}\ln(1+{\cal E}_2)$. For ${\cal E}_2 = \tilde\chi^2(e^{-2iu} - 1 + 2iu)$ with $u = \Delta\omega_k t$, $\operatorname{Im}{\cal E}_2 = \tilde\chi^2(2u - \sin 2u) > 0$ for all $u > 0$. At $u = 0.5, \tilde\chi^2 = 0.01$, 85-dps Arb gives $\operatorname{Im}\ln(1+{\cal E}_2) = 0.0015926100030679453485 > 0$, contradicting the text's "always negative" claim. Summing $N_s$ disconnected sites yields $\exp({\cal E}_2)$, not $1/(1+{\cal E}_2)$.
3. **Dicke spin index and Eq. (93) double-counting (`C3`):** The text writes $|\langle J, M+1|J^+|J,M\rangle|^2 = (N_s-M)(N_s+M+1)$ instead of $(J-M)(J+M+1)$ with $J = N_s/2$ (`4x` error at $M=0$; text lists $M = N_s,\dots,0$ while Eq. (92) sums $-J\dots J$). Printed Eq. (93) writes $t_d = (\ln N_s / N_s)/\Gamma_k^R$ with $\Gamma_k^R = \Gamma_B N_s$, double-counting $N_s$. Direct `DOP853` integration of the corrected Eq. (91) master equation across $J \in \{10, 25, 50, 100\}$ ($|\sum P_M - 1| < 10^{-15}$) yields $\tau_{\rm peak}/(\ln N_s / N_s) \in [1.010, 1.055]$, while $\tau_{\rm peak}/(\ln N_s / N_s^2)$ grows linearly to `210.88` at $J = 100$.
4. **Dimensional and algebraic mismatches (`C4`):** Printed Eq. (100) writes $\frac{\sqrt{3}}{2}M_{\rm P}(z/z_0)^6\operatorname{Im}\ln(1-{\cal E}_2^2-\overline{\cal E}_4)$, missing $M_{\rm P}^3$ dimensionally and replacing $1/6$ of Eq. (67) with $\sqrt{3}/2$ (ratio $3\sqrt{3} = 5.1962$). Printed Eq. (68) has `SymPy` residual `0`, whereas printed Eq. (104) evaluates to `3.9992` at $u=0.01$ (setting $t=1$) versus exact `4.000e-8`.
5. **Cassini PPN bound and illustrative MICROSCOPE EP estimate on $\gamma_J$ (`C5`):** Sec. II.B states there is "essentially no observational constraint" on $\gamma_J$, while Sec. VI notes $m_{\rm eff} \sim H_0$ today and printed Eq. (14) maps $\alpha_0 = \sqrt{8\pi}\gamma_J$ (for a single gauge field; KOY25 explicitly notes the mapping becomes more complicated with quark/Higgs terms). In canonical Damour–Esposito-Farèse field normalization $\varphi = \chi/(\sqrt{2}M_{\rm P})$, $A(\chi) = \exp(-\frac{\gamma_J}{\sqrt{2}}\varphi)$ gives $|\alpha_{\rm DEF}| = |\gamma_J|/\sqrt{2}$:
   - **Charge-assumption-free Cassini PPN bound (universal coupling to full $T$):** $|\gamma_{\rm PPN} - 1| = 2\alpha_{\rm DEF}^2/(1+\alpha_{\rm DEF}^2) < 2.3\times 10^{-5}$ (`Bertotti et al. 2003`) implies $|\alpha_{\rm DEF}| < 3.39\times 10^{-3}$ and $|\gamma_J| < 4.80 \times 10^{-3}$ without any nuclear-charge assumption.
   - **Illustrative MICROSCOPE EP estimate (pure gauge trace-anomaly assumption):** Contingent on unscreened $H_0$-mass propagation, pure QCD gauge-anomaly coupling without canceling quark/lepton mass couplings, and semi-empirical Damour–Donoghue (2010) Eq. (51) dilaton charges for ${}^{48}\mathrm{Ti}$ ($Q'_{\hat m} = 0.08258$) and ${}^{195}\mathrm{Pt}$ ($Q'_{\hat m} = 0.08525$, $|\Delta Q'_{\hat m}| = 2.66\times 10^{-3}$, $1 - Q'_{\hat m, E} \simeq 0.92$, $|d_g| = |\gamma_J|/\sqrt{2}$), conservative $|\eta(\mathrm{Ti,Pt})| < 5\times 10^{-15}$ yields an illustrative order-of-magnitude bound $|d_g| < 1.43\times 10^{-6}$, $|\gamma_J| < 2.02\times 10^{-6}$ (sensitivity check using the coarser illustrative pair $\bar Q_g = 0.8, |\Delta Q_g| = 2\times 10^{-3}, |d_g| = |\gamma_J|/2$ gives $3.54\times 10^{-6}$).

### 2.3 Right-Branch Late-Time Shape Fits (Separate Diagnostic, Separately Rescaled $V_0$)

These right-branch shape fits are **separate diagnostics** from left-branch inflation (with the inflationary $A_s = 2.13\times 10^{-9}$ normalization at $\gamma_\chi = 0.11510$, the potential at $x = 25$ is $V(25) = 1.17 \times 10^{-9}\,M_{\rm Pl}^4$, i.e. $\log_{10}(\rho_{\rm DE,0}/V(25)) = -111.07$). Independently normalized shape fits of $V \propto x^2 e^{-\gamma_\chi x}$ from $z = 10^5$ to $z = 0$ (re-solving $c_0 = V_0/(3 M_{\rm Pl}^2 H_0^2)$ to match $\Omega_{\rm DE,0}$ at every trial cosmology $(\omega_b, \omega_{bc}, h)$ on `DESI DR2 + CMBcomp + Union3`) give:

| $\gamma_\chi$ | $x_f/M_{\rm P}$ | $w_0$ | $w_\infty$ | Profiled $\chi^2$ | $\Delta\chi^2$ vs. $\Lambda$CDM |
|---:|---:|---:|---:|---:|---:|
| `0.11510` (matched $\gamma_{\min}(55)$) | 25.0 | `-0.99981` | `-0.9956` | `43.2154` | `-0.0137` |
| `0.115` | 25.0 | `-0.99981` | `-0.9956` | `43.2154` | `-0.0136` |
| `0.5` | 10.0 | `-0.98624` | `-0.9167` | `42.2916` | `-0.9374` |
| `1.0` | 6.0 | `-0.93154` | `-0.6667` | `39.9645` | `-3.2646` |
| `1.4` | 5.0 | `-0.84605` | `-0.3467` | `41.1735` | `-2.0556` |

Re-solving $c_0$ at each trial cosmology shifts $\gamma_\chi = 1.4$ from $-1.43$ (baseline-normalized) to $-2.06$. At $\gamma_\chi = 0.11510$ (separately rescaled $V_0$), the right-branch tail gives negligible improvement ($\Delta\chi^2 = -0.0137$).

## Theorem 3 — Two-Shoulder $\alpha$-Attractors (`Exp-I`/`Exp-II`), Coupled ODEs, GW Ceiling, and `2605.00735` Audit

**Sources audited:** `arXiv:1703.00305v3`, `arXiv:1712.09693v3`, `arXiv:2505.13646v3` (Sec. 12), and `arXiv:2605.00735v1`. Verified in `scripts/prove_theorem_3.py` (`data/theorem_3_alpha_attractor_ode.json`).

1. **Asymptotic EOS proof:** For $V_{\rm Exp-II}(\varphi) = M^2 e^{-2\gamma}(e^{\gamma(\tanh(\varphi/\sqrt{6\alpha})+1)} - 1)$, setting $u = e^{2\varphi/\sqrt{6\alpha}} \to 0^+$ yields `SymPy` limit $V_{\rm Exp-II}/(2\gamma M^2 e^{-2\gamma} u) \to 1$, slope $\lambda_\infty = \sqrt{2/(3\alpha)}$, and exact attractor $w_\infty = -1 + 2/(9\alpha)$ (residual `0`; eternal acceleration iff $\alpha > 1/3$). At $3\alpha \in \{1, 2, 3, 5, 6, 7\}$, 85-dps Arb gives $w_\infty = -1/3, -2/3, -7/9, -13/15, -8/9, -19/21$.
2. **`arXiv:2605.00735v1` printed-PDF audit (`C7`–`C8`):** Printed Eq. (10) states $M^2/M_{\rm Pl}^4 = \frac{144\pi^2\alpha N_*}{2N_* - 3\alpha}A_s$, whereas $A_s = V/(24\pi^2 M_{\rm Pl}^4\epsilon_*)$ gives $\frac{72\pi^2\alpha A_s}{(2N_*+\sqrt{3\alpha})^2}$ — overestimating $M^2$ by `15,973.8x` at $(N_*, \alpha) = (60, 7/3)$ (Sec. V states numerical code bypasses Eq. 10). Printed Eq. (18) defines $z = \kappa\sqrt{\rho_\psi}/(\sqrt{3}H)$ yet uses $z$ as $\Omega_\psi$ in $q$ and Eq. (22); $\epsilon$ is overloaded as both $\frac{1}{2}(V'/V)^2$ (Eq. 6) and $V'/V$ (Eqs. 19–20); Eq. (26) omits $k^2$ on $h_k^\lambda(\tau)$. Printed Eq. (44) matches Eq. (43) (`SymPy` residual `0`) strictly for $0 < \alpha < \sqrt{2/3}/\mathcal{C}$.
3. **Corrected model-specific GW $n_s$ and $T_{\rm reh}^{\min}$ ceiling (exact `tanh` + non-inverted end-density factor + finite lower endpoint):** Because $\rho_{\rm end} = 3 H_{\rm end}^2 M_{\rm Pl}^2 = \frac{3}{2} V_{\rm end}$ at $\epsilon_H = 1$, the Hubble ratio is

   $$\ln\!\left(\frac{H_*}{H_{\rm end}}\right) = \frac{1}{2}\ln\!\left(\frac{2}{3 - \epsilon_*}\right) + \frac{1}{2}\ln\!\left(\frac{V_*}{V_{\rm end}}\right),$$

   correcting the earlier inverted `3/2` factor (which had inflated $N_{\max}$ by $\ln(3/2) \approx 0.405$ e-folds and underestimated $T_{\rm reh}^{\min}$ by $\sim 2.3\times$) and retaining the full exact `tanh` potential ratio $V_*/V_{\rm end} = \exp[2\gamma(y_{\rm end}/(1+y_{\rm end}) - y_*/(1+y_*))]$ plus the finite lower endpoint $k_{\rm eq} = \sqrt{2}\,k_{r,\rm eq}$:

   | $3\alpha$ | $N_{\max}$ (`strict`) | $\ln(H_*/H_{\rm end})$ | $\Delta N_{\rm IR}^{\rm 2f}$ | $n_s^{\max}$ (`strict`) | `P-ACT-LB` pull | $r$ | $T_{\rm reh}^{\min}$ (GeV) |
   |---:|---:|---:|---:|---:|---:|---:|---:|
   | 1 | `62.04` | `0.2954` | `4.76e-13` | `0.96789` | `-1.89σ` | `0.00102` | `2.57e+06` |
   | 2 | `62.25` | `0.5007` | `6.23e-13` | `0.96796` | `-1.86σ` | `0.00202` | `3.37e+06` |
   | 3 | `62.41` | `0.6578` | `6.76e-13` | `0.96799` | `-1.85σ` | `0.00300` | `3.65e+06` |
   | 5 | `62.66` | `0.9063` | `6.76e-13` | `0.96799` | `-1.86σ` | `0.00493` | `3.65e+06` |
   | 6 | `62.76` | `1.0114` | `6.53e-13` | `0.96797` | `-1.86σ` | `0.00588` | `3.53e+06` |
   | 7 | `62.86` | `1.1078` | `6.25e-13` | `0.96794` | `-1.87σ` | `0.00682` | `3.37e+06` |

   Across all $3\alpha \in \{1,2,3,5,6,7\}$, $n_s^{\max} \in [0.96789, 0.96799]$ (`-1.85σ` to `-1.89σ` — a **marginal** pull, inside `2σ` of `P-ACT-LB`, not a `2σ` exclusion; `cons_0p17` shifts $n_s^{\max}$ up by $+0.00003$ and $T_{\rm reh}^{\min}$ to $[2.19, 3.11]\times 10^6\,\mathrm{GeV}$). Cross-checking against an exact inflationary background ODE stopping at $\epsilon_H = 1$ (instead of $\epsilon_V = 1$) at $3\alpha = 1, 3, 7$ gives $\ln(H_*/H_{\rm end})$ larger by `0.32–0.38` e-folds and $n_s^{\rm bg}$ lower by `0.00048–0.00054` at fixed $N_{\rm target}$ ($n_s^{\rm bg} \in [0.96734, 0.96749]$). Notably, `arXiv:2505.13646v3` Sec. 12 Eq. (`quint`) takes $N_e = 70$, exceeding $N_*^{\rm univ}(1, 0.17) = 61.80$ by `8.20` e-folds (`C10`).

4. **Fully coupled late-time ODE evaluation (`3 M_Pl^2 H_0^2`, re-solving `gamma` at every trial cosmology):** Using the exact critical density $3 M_{\rm Pl}^2 H_0^2$ (fixing the earlier missing $M_{\rm Pl}^2$ factor that had inflated $\gamma$ from $\sim 120\text{--}129$ to $\sim 170$) and re-solving $\gamma$, the inflation-normalized $M^2(\alpha, \gamma, N_*, A_s = 2.13\times 10^{-9})$, $H_{\rm end}$, and no-backreaction freeze-out $\phi_f(\alpha, \gamma, T_{\rm reh}, H_{\rm end})$ at every trial cosmology $(\omega_b, \omega_{bc}, h)$ on `DESI DR2 + CMBcomp + Union3` yields:

| Model | $3\alpha$ | $T_{\rm reh}$ (GeV) | $\gamma_{\rm solved}$ | $\phi_f/M_{\rm Pl}$ | $N_*$ | $n_s$ | $\Delta N_{\rm eff}^{\rm GW}$ | $w_0$ | $w_a^{\rm eff}$ | $\Delta\chi^2$ vs. $\Lambda$CDM |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `Exp-I` | 5 | $10^{7}$ | `127.033` | `-26.11` | `62.32` | `0.96782` | `0.03639` | `-1.00000` | `-0.00000` | `-0.0000` |
| `Exp-I` | 5 | $10^{10}$ | `127.081` | `-14.86` | `60.04` | `0.96660` | `0.00000` | `-0.99997` | `-0.00004` | `-0.0020` |
| `Exp-I` | 5 | $10^{12}$ | `128.168` | `-7.35` | `58.53` | `0.96573` | `0.00000` | `-0.76015` | `-0.14066` | `+13.9940` |
| `Exp-I` | 3 | $10^{7}$ | `126.777` | `-27.48` | `62.07` | `0.96782` | `0.03642` | `-1.00000` | `-0.00000` | `+0.0000` |
| `Exp-I` | 3 | $10^{10}$ | `126.815` | `-16.23` | `59.80` | `0.96660` | `0.00000` | `-1.00000` | `-0.00000` | `-0.0000` |
| `Exp-I` | 3 | $10^{12}$ | `126.941` | `-8.73` | `58.28` | `0.96573` | `0.00000` | `-0.99599` | `-0.00529` | `-0.2903` |
| `Exp-II` | 7 | `3.38e+06` (ceil) | `122.750` | `-26.87` | `62.86` | `0.96794` | `0.13737` | `-0.95678` | `-0.05981` | `-2.4743` |
| `Exp-II` | 7 | $10^{7}$ | `123.232` | `-25.09` | `62.50` | `0.96776` | `0.03281` | `-0.95677` | `-0.05982` | `-2.4747` |
| `Exp-II` | 7 | $10^{8}$ | `124.256` | `-21.33` | `61.74` | `0.96736` | `0.00157` | `-0.95667` | `-0.05994` | `-2.4787` |
| `Exp-II` | 7 | $10^{10}$ | `126.338` | `-13.79` | `60.22` | `0.96653` | `0.00000` | `-0.95001` | `-0.06802` | `-2.7327` |
| `Exp-II` | 7 | $10^{12}$ | `129.100` | `-6.25` | `58.70` | `0.96566` | `0.00000` | `-0.44412` | `+0.17960` | `+1367.0247` |
| `Exp-II` | 3 | `3.65e+06` (ceil) | `117.533` | `-29.21` | `62.41` | `0.96799` | `0.13733` | `-0.89979` | `-0.13328` | `-3.4980` |
| `Exp-II` | 3 | $10^{7}$ | `118.213` | `-27.56` | `62.07` | `0.96782` | `0.03638` | `-0.89979` | `-0.13328` | `-3.4980` |
| `Exp-II` | 3 | $10^{10}$ | `122.882` | `-16.26` | `59.80` | `0.96660` | `0.00000` | `-0.89976` | `-0.13331` | `-3.4977` |
| `Exp-II` | 3 | $10^{12}$ | `126.036` | `-8.73` | `58.28` | `0.96573` | `0.00000` | `-0.88137` | `-0.15032` | `-3.1723` |
| `Exp-II` | 2 | $10^{7}$ | `115.000` | `-28.45` | `61.89` | `0.96778` | `0.03265` | `-0.85055` | `-0.19176` | `-2.1308` |
| `Exp-II` | 2 | $10^{10}$ | `120.711` | `-17.15` | `59.61` | `0.96655` | `0.00000` | `-0.85055` | `-0.19176` | `-2.1307` |

Fixing $3 M_{\rm Pl}^2 H_0^2$ lowers $\gamma_{\rm solved}$ into the physical range `115.0–129.1`, shifting `Exp-I` (`3\alpha=5, T_{\rm reh}=10^{12}\,\mathrm{GeV}$) from $\Delta\chi^2 = +35.22$ to $+13.99$, `Exp-II` (`3\alpha=7`) conditional fixed-$N_{\rm eff}$ ceiling fit to $\Delta\chi^2 = -2.4743$, and `Exp-II` (`3\alpha=3`) conditional fixed-$N_{\rm eff}$ ceiling fit to $\Delta\chi^2 = -3.4980$.

**Important $N_{\rm eff}$ consistency note & radiation-inclusion sensitivity diagnostic:** The bundled compressed `CamSpec` CMB prior (`arXiv:2503.14738`) is evaluated at fixed $N_{\rm eff} = 3.044$ and lacks the correlated $N_{\rm eff}$ covariance/damping-tail likelihood. Consequently, rows with $\Delta N_{\rm eff}^{\rm GW} \ge 10^{-3}$ are labeled **conditional fits at fixed $N_{\rm eff} = 3.044$**, and their $\Delta\chi^2$-based flags are **withdrawn** (`None`) in Section 4.4. Including $\Delta N_{\rm eff}^{\rm GW}$ in $E(z)$, $r_d$, $r_s(z_*)$, and $\Omega_r$ via `cosmo_lik.py` (`dneff_extra`) yields the following sensitivity diagnostics (reported alongside the uncovariantized marginalized `P-ACT-LB-D-He` $N_{\rm eff} = 2.89\pm 0.11$ shift relative to $3.044$ strictly as a reference, **not** added to $\chi^2$):

| Model | $3\alpha$ | $T_{\rm reh}$ (GeV) | $\Delta N_{\rm eff}^{\rm GW}$ | $\chi^2$ (with $\Delta N_{\rm eff}$) | $\Delta\chi^2$ vs. $\Lambda$CDM($3.044$) | $\Delta\chi^2$ vs. $\Lambda$CDM($+\Delta N_{\rm eff}$) | Marg. $N_{\rm eff}$ shift ref |
|---|---:|---:|---:|---:|---:|---:|---:|
| `Exp-II` | 7 | `3.38e+06` (ceil) | `0.13737` | `35.9129` | `-7.3162` | `-3.3843` | `+5.06` |
| `Exp-II` | 7 | $10^{7}$ | `0.03281` | `39.0694` | `-4.1597` | `-2.6908` | `+0.92` |
| `Exp-II` | 7 | $10^{8}$ | `0.00157` | `40.6625` | `-2.5666` | `-2.4889` | `+0.04` |
| `Exp-II` | 3 | `3.65e+06` (ceil) | `0.13733` | `33.6405` | `-9.5886` | `-5.6570` | `+5.05` |
| `Exp-II` | 3 | $10^{7}$ | `0.03638` | `37.5532` | `-5.6758` | `-4.0674` | `+1.04` |
| `Exp-II` | 2 | $10^{7}$ | `0.03265` | `38.8549` | `-4.3741` | `-2.9116` | `+0.92` |

By contrast, the $T_{\rm reh} = 10^{10}\,\mathrm{GeV}$ coupled `Exp-II` rows have $\Delta N_{\rm eff}^{\rm GW} \simeq 3.6\text{--}4.0\times 10^{-6}$ (consistent with fixed $N_{\rm eff} = 3.044$), giving $\Delta\chi^2 = -2.7327$ ($3\alpha=7, n_s = 0.96653, -2.28\sigma$) and $\Delta\chi^2 = -3.4977$ ($3\alpha=3, n_s = 0.96660, -2.26\sigma$).

## Theorem 4 — Universal Pole/KKLTI Attractor, Logarithmic-QI & Chaotic-QI, Phase Sensitivity, and Separate Diagnostics Table

**Sources audited:** `arXiv:2505.13646v3` (Sec. 13.2) and `arXiv:2402.04316v1` / *EPJC* 85, 48 (2025) (card source #4, Eqs. 4.8, 4.12, Table 1, Eq. 6.2). Verified in `scripts/prove_theorem_4.py` (`data/theorem_4_trilemma_nonflat_logqi.json`).

### 4.1 Universal Pole / KKLTI Attractor Theorem

Any canonical potential with large-field polynomial approach $V(\phi) = V_0(1 - c\phi^{-k} + \dots)$ ($k > 0$) yields leading-order slow-roll attractor (`SymPy` residual `0` against `2505.13646` Eqs. `ns`, `quart`, `D5`, `pol2`, and the $k = 2n$ parameterization):

$$n_s = 1 - \frac{2(k+1)}{(k+2)N_*} = 1 - \frac{q}{(q-1)N_*}\quad\left(k = \frac{2}{q-2}\right), \qquad r = \frac{8c^2 k^2}{[k(k+2)c N_*]^{2(k+1)/(k+2)}}.$$

### 4.2 Mishra–Sahni Logarithmic-QI (Eq. 4.12) and Chaotic-QI (Eq. 4.8)

For $V(\phi) = V_0 \ln[(m^2 + \phi^2)/m_p^2]$ (untouched by `#10353`), reheating occurs in the quadratic minimum $V \simeq (V_0/m^2)\phi^2$ ($w_{\rm re} = 0$, Eq. 6.2 exact), giving no stiff-era GW enhancement. At $N_e = 55$, $T_{\rm reh} = 9.68 \times 10^{13}\,\mathrm{GeV} < T_{\max}^{\rm inst} = 3.84 \times 10^{15}\,\mathrm{GeV}$ (physically admissible; by contrast $N_e = 57$ requires $T_{\rm reh} = 3.96 \times 10^{16} > T_{\max}^{\rm inst} = 3.80 \times 10^{15}\,\mathrm{GeV}$), with $n_s = 0.97570$ (`+0.41σ`) and $r = 0.02729$ (`< 0.036`). However:

- **Table 1 column-swap catch (`C6`):** Printed Table 1 of `arXiv:2402.04316v1` lists $(N_e=60: r=0.0311)$ and $(N_e=50: r=0.0252)$, violating $dr/dN_e < 0$. Exact background ODE integration gives $r(60) = 0.02511$ (`diff = 8.6e-5` from `0.0252`), $n_s(60) = 0.97751$, and $r(50) = 0.03105$ (`diff = 5.3e-5` from `0.0311`), $n_s(50) = 0.97281$.
- **Extreme mass tuning:** Setting $V_{\rm DE} = V_0 \ln(m^2/m_p^2) = 10^{-120}m_p^4$ with $V_0 = 2.055 \times 10^{-10} m_p^4$ requires $m/m_p - 1 = 2.43 \times 10^{-111}$ ($\log_{10} = -110.61$; $m < m_p$ gives AdS), and late-time $w_0 = -1$ ($\Delta\chi^2 = +13.72$ worse than CPL).
- **Chaotic-QI Eq. (4.8):** $V = V_0(\phi/\mu)^{2p}/\tanh^{2p}(\phi/M)$ matches monomial $|\phi|^{2p}$ during inflation with $w_{\rm re} = 0$ near the origin; at $N_* = 55$, `BK18` forces $p \le 0.2481$ ($2p \le 0.4961$) and $n_s \ge 0.97736$ (`+0.90σ`), with late-time $w_0 = -1$ and floor ratio $\log_{10}(V_{\rm DE}/V_*) = -111.06$.

### 4.3 Freeze-Out Phase Sensitivity Demonstration

Evolving a steep-wall oscillating plateau $V(\phi)/\rho_{\rm DE} = \exp[c N^{2n}/(N^{2n}+\phi^{2n})]$ ($n=3, N=4\,M_{\rm Pl}, c=254$) from $z = 10^4$ to $z = 0$ confirms quantitatively that deep-floor freeze-out ($\Delta\ln V = 10^{-4}$, $\phi_f = 46.72$) yields $w_0 = -1.000000$, whereas partial-wall freeze-out yields $w_0 = -0.9879$ ($\Delta\ln V = 0.5$), $-0.8738$ ($1.5$), and $-0.7489$ ($3.0$).

### 4.4 Separate Diagnostics and Matched Benchmark Table (Strict Three-Valued Logic)

PV and KOY25 inflation and late-time shape-fit diagnostics are presented as **separate rows** (never described as single matched points). Floor tuning uses strict **three-valued logic** (`True` / `False` / `n/a`=`None`): untested or not-assessed entries are **never** coerced to `True`. For the `Exp-II` GW-ceiling points ($\Delta N_{\rm eff}^{\rm GW} \approx 0.137$), the fixed-$N_{\rm eff} = 3.044$ likelihoods are labeled **conditional** and their $\Delta\chi^2$-based flags are **withdrawn** (`n/a`=`None`); radiation-inclusion sensitivity values appear in Section 3 above.

| Row type | Diagnostic / benchmark | $N_*$ | $n_s$ (pull) | $r$ | $\Delta N_{\rm eff}^{\rm GW}$ | `BK18` | `1σ` | GW ok | $w_0$ | $\Delta\chi^2_{\Lambda\rm CDM}$ | `<-2` | `≤0.5 CPL` | No $10^{-10}$ floor tune |
|---|---|---:|---:|---:|---:|:---:|:---:|:---:|---:|---:|:---:|:---:|:---:|
| Separate infl. | PV quartic Eq. (5) ($p=2$, GW sat.; $N_{\rm inst}=58.39$ gives $r=0.269, n_s=0.949$) | `65.75` | `0.95506` (`-5.66σ`) | `0.23970` | `0.13738` | No | No | Yes | — | — | n/a | n/a | n/a |
| Separate shape | PV tail ($\alpha=4, \phi_f=63\,M_{\rm Pl}$, rescaled $V_0/M$; not from $T_{\rm reh}^{\min}$) | — | — | — | — | n/a | n/a | n/a | `-0.99939` | `-0.0447` | No | No | n/a |
| Separate infl. | KOY25 Eq. (2) left branch ($\gamma_\chi=0.11510, w_{\rm reh}=0$) | `55.00` | `0.96231` (`-3.53σ`) | `0.03600` | `0.00000` | Yes | No | Yes | — | — | n/a | n/a | n/a |
| Separate shape | KOY25 Eq. (2) right branch ($\gamma_\chi=0.11510, x_f=25$, rescaled $V_0$)* | — | — | — | — | n/a | n/a | n/a | `-0.99981` | `-0.0137` | No | No | n/a |
| Coupled (cond.) | `Exp-II` $3\alpha=7$ ($\gamma=122.750, T_{\rm reh}=3.38\times 10^6$, fixed $N_{\rm eff}=3.044$)† | `62.86` | `0.96794` (`-1.87σ`) | `0.00682` | `0.13737` | Yes | No | Yes | `-0.95678` | `-2.4743`† | w/d | w/d | n/a |
| Matched | Log-QI Eq. (4.12) ($N_e=55, w_{\rm re}=0, \delta m/m_p=2.4\times 10^{-111}$) | `55.00` | `0.97570` (`+0.41σ`) | `0.02729` | `0.00000` | Yes | Yes | Yes | `-1.00000` | `0.0000` | No | No | No |
| Matched | Chaotic-QI Eq. (4.8) ($N_*=55, w_{\rm re}=0, p=0.2481$) | `55.00` | `0.97736` (`+0.90σ`) | `0.03600` | `0.00000` | Yes | Yes | Yes | `-1.00000` | `0.0000` | No | No | No |

*\*With inflationary $A_s = 2.13\times 10^{-9}$ normalization, $V(x=25) = 1.17\times 10^{-9}\,M_{\rm Pl}^4$ ($\log_{10}(\rho_{\rm DE,0}/V(25)) = -111.07$). †Conditional fit at fixed $N_{\rm eff}=3.044$; `w/d` = $\Delta\chi^2$ flags withdrawn (`None`) pending full $N_{\rm eff}$-varying CMB likelihood. Including $\Delta N_{\rm eff}^{\rm GW} = 0.13737$ in `cosmo_lik.py` gives sensitivity $\Delta\chi^2 = -7.3162$ vs. $\Lambda$CDM($3.044$) and $-3.3843$ vs. $\Lambda$CDM($+0.13737$). Supplemental `Exp-II` rows: ceiling $3\alpha=3$ ($\gamma=117.533, T_{\rm reh}=3.65\times 10^6, n_s=0.96799, \Delta N_{\rm eff}^{\rm GW}=0.13733$, cond. $\Delta\chi^2=-3.4980$, flags `w/d`; sensitivity $-9.5886$ / $-5.6570$); $N_{\rm eff}=3.044$-consistent $T_{\rm reh}=10^{10}\,\mathrm{GeV}$ rows give $3\alpha=7$ ($n_s=0.96653, -2.28\sigma, \Delta N_{\rm eff}^{\rm GW}=3.6\times 10^{-6}, \Delta\chi^2=-2.7327$, `<-2`: Yes, `≤0.5 CPL`: No) and $3\alpha=3$ ($n_s=0.96660, -2.26\sigma, \Delta N_{\rm eff}^{\rm GW}=4.0\times 10^{-6}, \Delta\chi^2=-3.4977$, `<-2`: Yes, `≤0.5 CPL`: No).*

**Scoped conclusion:** Across the tested benchmarks under the stated assumptions, **no** model with an assessed complete single-point match achieves `1σ` `P-ACT-LB` + `BK18`, $\Delta N_{\rm eff}^{\rm GW} < 0.13738$, CPL-level $\Delta\chi^2$, and absence of extreme floor tuning (`Log-QI` and `Chaotic-QI` fail floor tuning and $\Delta\chi^2$; `Exp-II` fails `1σ` `P-ACT-LB`, with marginal `-1.85σ` to `-1.89σ` ceiling pulls inside `2σ`, while its ceiling $\Delta\chi^2$ flags remain withdrawn pending a full $N_{\rm eff}$-varying CMB likelihood; `PV` and `KOY25` inflation diagnostics fail `BK18` / `P-ACT-LB` respectively, while their separately rescaled late-time shape fits and tuning are not joined to inflation).

## Theorem 5 — Primary-Source Printed-PDF Audit Summary

`scripts/audit_literature.py` (`data/theorem_5_literature_audit.json`) audits all 4 `PC-111` card sources plus 8 additional primary sources (13 arXiv PDFs including `2503.02409` `v1` and `v2`, plus Crossref metadata for *EPJC* 85, 48, 2025). Entries are strictly partitioned into `10` `checked_by_calculation` items (`9` discrepancy/check flags dynamically set from JSON residuals: `C1`–`C8`, `C10`; `C9` verifies PV Eq. (23) residual `0` while noting modern $\lambda$ scaling) and `8` `manual_reading_only` entries (including `arXiv:2211.09978v1` pp. 51–52 and live Issue `#10353`).

## Independent C++17 Cross-Check

Zero-dependency C++17 (`g++ -std=c++17 -O2 -Wall -Wextra -Werror scripts/crosscheck.cpp`) independently reproduces four ODE trajectories (`PV_A4`, `KOY25_G05`, `EXP1_A53`, `EXP2_A73`), `Log-QI` slow-roll quadrature at $N_e = 50, 60$, and all four Dicke master-equation integrations ($J = 10, 25, 50, 100$) to maximum absolute discrepancy `1.929e-07` against Python/SciPy `DOP853` (`data/theorem_6_cpp_crosscheck.json`).

## Honest Limits

- Late-time likelihoods use the compressed early-Universe CMB prior (`arXiv:2503.14738` CamSpec compression, fixed at $N_{\rm eff} = 3.044$) rather than full Planck/ACT/SPT power spectra, and `Union3` rather than unbinned `Pantheon+`/`DES-SN5YR`/`DES-Dovekie`. Consequently, `Exp-II` GW-ceiling points ($\Delta N_{\rm eff}^{\rm GW} \approx 0.137$) are conditional fixed-$N_{\rm eff}=3.044$ fits with withdrawn $\Delta\chi^2$ flags; full joint $N_{\rm eff}$-varying CMB likelihood analysis remains open.
- Theorem 1's GW ceiling uses sharp-cutoff sudden de Sitter–to–stiff matching; smooth-cutoff tensor transfer yields slightly tighter bounds. Its exact scale cancellation holds asymptotically ($k_{\rm end}/k_{\rm eq} \gg 1$), with the finite lower endpoint adding $+\frac{1}{4}\ln(1 + 2^{\alpha_w/2}\varepsilon_{\rm IR})$.
- Theorem 2's left-branch exclusion holds strictly for printed Eq. (2) of `arXiv:2503.02409v2` under canonical $\epsilon_V = 1$ exit and harmonic reheating ($w_{\rm reh} = 0$); stiff reheating softens the pull. In `C5`, only the Cassini PPN bound ($|\gamma_J| < 4.80\times 10^{-3}$) is nuclear-charge-free; the MICROSCOPE QCD-anomaly estimate ($|\gamma_J| < 2.02\times 10^{-6}$) is explicitly illustrative and contingent on unscreened pure-anomaly coupling and semi-empirical DD10 charges.
- Theorem 3's coupled `Exp-I`/`Exp-II` trajectories assume negligible instant-preheating backreaction ($g < 10^{-3}$). Exact $\epsilon_H = 1$ background ODE checks shift $\ln(H_*/H_{\rm end})$ by `+0.32–0.38` and $n_s$ by `-0.00048–0.00054` relative to analytic $\epsilon_V = 1$ slow-roll.
- Conclusions are limited strictly to the tested benchmark points; non-canonical/k-essence, multi-field, screened modified-gravity, and phantom-crossing dark-energy models remain open.
