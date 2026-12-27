# PC-111: Common-Origin Tests, Exclusion Theorems, and Primary-Source Audits for Single-Field Quintessential Inflation

**Problem:** [PC-111 — Do primordial inflation and late-time acceleration have a common origin?](https://openrsi.foundation/openrsi-physics/#commons/p/PC-000111) (`PC-000111`)

**Claim type:** `partial result`

## Executive Summary and Honest Scope

This work does **not** settle whether primordial inflation and late-time cosmic acceleration share a common physical origin in all possible extensions of General Relativity or multi-field/non-canonical theories. It delivers **five rigorously certified analytical, numerical, and primary-source results** plus an **independent C++17 cross-check** across canonical single-field quintessential-inflation (QI) models and the extended Jordan–Brans–Dicke (eJBD) model cited on the `PC-111` problem card:

- **Relation to open prior work:** Open submission `#10353` (labeled `needs-changes`) analyzed the four Mishra–Sahni (`arXiv:2402.04316`) plateau and hilltop families (`KKLT` and `Exp` plateau/hilltop). To avoid duplication and contribute genuinely novel results, we address: (i) the foundational **Peebles–Vilenkin (1999)** family (`astro-ph/9810509`, card source #2); (ii) the **Kaneta–Oda–Yoshimura (2025)** eJBD model (`arXiv:2503.02409v2`, card source #3 / `INSPIRE 2896671`), untouched by `#10353`; (iii) full-ODE late-time evolution and `2605.00735` equation audit of **two-shoulder $\alpha$-attractors** (`Exp-I` and `Exp-II`); (iv) **Mishra–Sahni Logarithmic-QI (Eq. 4.12) and Chaotic-QI (Eq. 4.8)** (`arXiv:2402.04316`, card source #4), untouched by `#10353`, plus the **universal pole/KKLTI attractor theorem** and a **freeze-out phase sensitivity demonstration** motivated by reviewer comment `8120349833` on `#10353`; and (v) an independent **C++17 RK4 cross-check** across all ODE and Dicke systems.

All late-time cosmological likelihoods use the official bundled `DESI DR2` BAO (`13x13`), `arXiv:2503.14738` compressed CMB (`CamSpec` $(\theta_*, \omega_b, \omega_{bc})$), and `Union3` (`22x22`) covariances (`data/raw/`, 36 KB). Re-minimizing $(\omega_b, \omega_{bc}, h)$ yields baseline $\Lambda$CDM $\chi^2 = 43.2291$ and CPL $w_0w_a$CDM $\chi^2 = 29.5052$ ($\Delta\chi^2 = -13.7239$, $w_0 = -0.6871$, $w_a = -0.9947$). Inflationary benchmarks use ACT DR6 `P-ACT-LB` $n_s = 0.9743 \pm 0.0034$ (`arXiv:2503.14452v2` Table 5), `P-ACT-LB-D-He` $N_{\rm eff} = 2.89 \pm 0.11$ (`arXiv:2503.14454v2` Eq. 44), conservative `P-ACT-LB` $\Delta N_{\rm eff} < 0.17$ (95% CL), and `BICEP/Keck BK18` $r < 0.036$ (95% CL).

## Theorem 1 — Peebles–Vilenkin (1999) and Universal Stiff-EOS GW Ceiling

**Source audited:** P. J. E. Peebles and A. Vilenkin, *Phys. Rev. D* 59, 063505 (1999), `arXiv:astro-ph/9810509v1` (card source #2). Verified in `scripts/prove_theorem_1.py` (`data/theorem_1_pv_analysis.json`).

### 1.1 Universal Stiff-EOS $N_*$ Ceiling (First-Principles Derivation)

For any canonical single-field model with post-inflationary constant EOS $w \in (1/3, 1]$, horizon matching gives

$$N_* = \ln\!\left(\frac{H_*}{k_*}\right) + \ln\!\left(\frac{T_0}{T_{\rm reh}}\right) + \frac{1}{3}\ln\!\left(\frac{g_{*s,0}}{g_{*,\rm reh}}\right) - \frac{1}{3(1+w)}\ln\!\left(\frac{\rho_{\rm end}}{\rho_{\rm reh}}\right),$$

with $\rho_{\rm reh} = \frac{\pi^2}{30}g_{*,\rm reh} T_{\rm reh}^4$ and $\rho_{\rm end} = 3 H_{\rm end}^2 M_{\rm Pl}^2$. The stiff-era tensor transfer amplitude (with $p_\tau = 2/(1+3w)$, $\nu_w = (3-3w)/(2(1+3w))$, $\alpha_w = 2(3w-1)/(1+3w)$) yields

$$A(w) = \frac{2}{\pi}\,2^{2\nu_w}\,\Gamma(1+\nu_w)^2\,p_\tau^{-(1+2\nu_w)}, \qquad A(1) = \frac{4}{\pi} = 1.27324,$$

and two-fluid equality factor $C(w) = A(w)2^{\alpha_w/2}$ ($C(1) = 4\sqrt{2}/\pi = 1.80063$). Integrating the sharp-cutoff gravitational-wave spectrum $\int_{k_{\rm reh}}^{k_{\rm end}} d\ln k\, h^2\Omega_{\rm GW}(k) = K_{\Delta N_{\rm eff}}\Delta N_{\rm eff}^{\rm GW}$ with $K_{\Delta N_{\rm eff}} = \frac{7}{8}(4/11)^{4/3}\Omega_{\gamma,0}h^2$ shows that both $\rho_{\rm end}$ and $\rho_{\rm reh}$ (hence $H_{\rm end}$ and $T_{\rm reh}$) cancel identically, leaving

$$N_* \le N_*^{\rm univ}(w, \Delta N_{\rm eff}^{\rm GW}) + \ln\!\left(\frac{H_*}{H_{\rm end}}\right).$$

For the exact one-sided truncated-Gaussian 95% CL limit from `P-ACT-LB-D-He` $N_{\rm eff} = 2.89 \pm 0.11$ relative to $N_{\rm eff}^{\rm SM} = 3.044$, we obtain $\Delta N_{\rm eff}^{\rm GW} < 0.13738$. For $w = 1$ and $g_* = 106.75$ (80-dps `mpmath`, scale-invariance check across $H_{\rm end} \in [10^8, 10^{13}]\,\mathrm{GeV}$ has max error $7.11 \times 10^{-15}$):

| Bound | $\Delta N_{\rm eff}^{\rm GW}$ | $N_*^{\rm univ}(w=1)$ | $T_{\rm reh}(H_{\rm end}=10^{13}\,\mathrm{GeV})$ |
|---|---:|---:|---:|
| `P-ACT-LB-D-He` (exact 1-sided 95% CL) | `0.13738` | `61.7487` | $7.27 \times 10^6\,\mathrm{GeV}$ |
| `P-ACT-LB` (conservative 95% CL) | `0.17` | `61.8020` | $6.20 \times 10^6\,\mathrm{GeV}$ |
| Planck + BBN | `0.29` | `61.9355` | $4.15 \times 10^6\,\mathrm{GeV}$ |

### 1.2 Exact Inflationary Exclusion of Quartic PV and Generalized $|\phi|^{2p}$ Corridor

For the Peebles–Vilenkin potential printed Eq. (5), $V(\phi) = \lambda(\phi^4 + M^4)$ ($\phi < 0$), $V(\phi) = \lambda M^8/(\phi^4 + M^4)$ ($\phi \ge 0$), exact slow-roll for monomial $|\phi|^{2p}$ gives $n_s = 1 - (p+1)/(N_* + p/2)$ and $r = 8p/(N_* + p/2)$ (`SymPy` residuals `0`). At $p = 2$ (quartic PV): $n_s = 1 - 3/(N_* + 1)$ and $r = 16/(N_* + 1)$.

- At $N_* = 61.75$ (the strict `ACT DR6` kination ceiling): $r = 0.25498$ (`7.08x` above `BK18` $r < 0.036$) and $n_s = 0.95219$ (`-6.50σ` from `P-ACT-LB`). Even at an unattainable $N_* = 70$, $r = 0.22535$ (`6.26x` `BK18`).
- For generalized monotonic $|\phi|^{2p} \leftrightarrow \phi^{-\alpha}$, enforcing `BK18` ($r \le 0.036$) forces $p \le p_{\max}(N_*) = 0.036 N_* / (8 - 0.018)$ and therefore a **lower bound** on $n_s$: at $N_* = 61.75$, $p \le 0.27850$ ($2p \le 0.5570$) and $n_s \ge 0.97934$ (`+1.48σ` above `P-ACT-LB`, outside `1σ` and inside `2σ`).

### 1.3 Printed-PDF Audit and Exact Late-Time ODE Evolution

- Printed Eq. (3): $m_{\rm pl} = (8\pi G/3)^{-1/2} = 4.2 \times 10^{18}\,\mathrm{GeV}$ (exact: $4.218 \times 10^{18}\,\mathrm{GeV}$).
- Printed Eq. (6): $\lambda = 10^{-14}$; modern $A_s = 2.1 \times 10^{-9}$ requires $\lambda = 3\pi^2 A_s / [8(N_*+1)^3] = 3.424 \times 10^{-14}$ at $N_* = 60$ (`3.42x`, matching fn. 2's COBE factor $\sim 3$).
- Printed Eq. (23): $\phi = k \lambda^{1/6} M^{4/3} t^{1/3}$ gives `SymPy` residual `0` and 85-dps Arb residual $\le 3.73 \times 10^{-84}$ for both $k_{\rm RD} = (72/5)^{1/6} = 1.55977$ and $k_{\rm MD} = 3^{1/3} = 1.44225$.
- Printed Eq. (30): $r_n = (3/N_s)(N_n/N_{\rm th})^{1/3}$ with $N_n = 10.75, N_{\rm th} = 106.75$ gives $r_n = 0.3489$ for SM Higgs ($N_s = 4$, excluded) and $r_n = 0.0134$ for MSSM ($N_s = 104$).

Exact `DOP853` Klein–Gordon + Friedmann integration of $V = V_0/\phi^\alpha$ from $z = 10^5$ to $z = 0$ with profiled $(\omega_b, \omega_{bc}, h)$ on `DESI DR2 + CMBcomp + Union3` gives:

| $\alpha$ | $\phi_f/M_{\rm Pl}$ | $w_0$ | $w_a^{\rm eff}$ | Profiled $\chi^2$ | $\Delta\chi^2$ vs. $\Lambda$CDM |
|---:|---:|---:|---:|---:|---:|
| 4 | 63.0 | `-0.99939` | `-0.00087` | `43.1844` | `-0.0447` |
| 4 | 40.0 | `-0.99848` | `-0.00216` | `43.1187` | `-0.1103` |
| 4 | 20.0 | `-0.99394` | `-0.00854` | `42.7984` | `-0.4306` |
| 4 | 10.0 | `-0.97597` | `-0.03276` | `41.6779` | `-1.5512` |
| 2 | 20.0 | `-0.99848` | `-0.00215` | `43.1188` | `-0.1102` |
| 6 | 20.0 | `-0.98638` | `-0.01901` | `42.2981` | `-0.9310` |

For canonical gravitational-reheating freeze-out ($\phi_f \approx 63\,M_{\rm Pl}$), the late-time PV field is effectively indistinguishable from $\Lambda$CDM ($\Delta\chi^2 = -0.0447$), and even at $\phi_f = 10\,M_{\rm Pl}$ it yields $\Delta\chi^2 = -1.5512$ (far short of CPL's $-13.7239$).

## Theorem 2 — Kaneta–Oda–Yoshimura (2025) eJBD Exclusion and Preheating Audit

**Source audited:** K. Kaneta, K. Oda, and M. Yoshimura, *A common origin of two accelerating universes: inflation and dark energy*, `arXiv:2503.02409v2` (card source #3 / `INSPIRE 2896671`; `v1` vs. `v2` diffed directly). Verified in `scripts/prove_theorem_2.py` (`data/theorem_2_koy25_audit.json`).

### 2.1 Complete Both-Branch Exclusion of Printed Eq. (2)

Printed Eq. (2) sets $V_\chi(\chi) = V_0 x^2 e^{-\gamma_\chi x}$ with $x \equiv \chi/M_{\rm P}$ and $\gamma_\chi > 0$, giving exact slow-roll parameters (`SymPy` residual `0` for $dN/dx = x/(2 - \gamma_\chi x)$):

$$\epsilon_V(x) = \frac{1}{2}\left(\frac{2}{x} - \gamma_\chi\right)^2, \qquad \eta_V(x) = \gamma_\chi^2 - \frac{4\gamma_\chi}{x} + \frac{2}{x^2}, \qquad \lambda(x) \equiv -\frac{V'}{V} = \gamma_\chi - \frac{2}{x}.$$

- **Right branch ($x > 2/\gamma_\chi$) exact no-go:** On $(2/\gamma_\chi, \infty)$, $0 < \gamma_\chi - 2/x < \gamma_\chi$, so $\sup \epsilon_V = \gamma_\chi^2/2$. Reaching graceful exit ($\epsilon_V = 1$) requires $\gamma_\chi > \sqrt{2}$, whereas late-time acceleration ($w_\infty < -1/3$) on the asymptotic exponential tail $\lambda_\infty = \gamma_\chi$ requires $\gamma_\chi < \sqrt{2}$ (Copeland–Liddle–Wands 1998). The two regions are disjoint.
- **Left branch ($0 < x < 2/\gamma_\chi$) BK18 + P-ACT-LB exclusion:** Because reheating occurs in the harmonic well $V_{\rm HO} = (V_0/M_{\rm P}^2)\chi^2$ ($w_{\rm reh} = 0$), standard horizon matching enforces $N_* \lesssim 57.5$. Enforcing `BK18` ($r \le 0.036$) sets a lower bound $\gamma_\chi \ge \gamma_{\min}(N_*)$ and an upper bound on $n_s$ (since $n_s$ decreases monotonically for $\gamma_\chi \ge \gamma_{\min}$):

| $N_*$ | $\gamma_{\min}(r \le 0.036)$ | $n_s^{\max}$ (BK18) | `P-ACT-LB` pull | Unconstrained $n_s^{\max}$ (at $r$) |
|---:|---:|---:|---:|---:|
| 50.0 | `0.12739` | `0.95768` | `-4.89σ` | `0.96284` (`r = 0.0950`) |
| 55.0 | `0.11510` | `0.96231` | `-3.53σ` | `0.96620` (`r = 0.0842`) |
| 57.0 | `0.11068` | `0.96390` | `-3.06σ` | `0.96737` (`r = 0.0804`) |
| 60.0 | `0.10451` | `0.96606` | `-2.42σ` | `0.96899` (`r = 0.0753`) |

Thus the single-field potential of printed Eq. (2) (distinct from variants in `arXiv:2405.13402`) is disfavored at $\ge 3.06\sigma$ for $N_* \le 57$ when imposing `BK18` and `P-ACT-LB` jointly.

### 2.2 Five Verified Mathematical and Observational Audit Findings on `2503.02409v2`

1. **Trace-anomaly coupling & $\Gamma_B$ mismatch (`C1`):** Diffing `v1` vs. `v2` shows that `v2` added Appendix Eqs. (109)–(111), which derive $\mathcal{L}_{\rm int} = +\frac{\gamma_J b_A \alpha_A}{16\pi M_{\rm P}}\chi F^2$ (linear in $\alpha_A$, denominator $16\pi$, consistent with Sec. III.C text $c_A M_{\rm P} = \gamma_J\alpha/(16\pi)$). Yet printed Eqs. (7) and (21) write $b_A\alpha_A^2/(8\pi)$. Moreover, exact tree-level decay $\Gamma(\chi \to AA) = g_{\rm eff}^2 m_\chi^3/(64\pi) = \gamma_J^2(b_A\alpha_A/(8\pi))^2 m_\chi^3/(16\pi M_{\rm P}^2)$ exceeds printed Eq. (9) by exactly $\pi$.
2. **Refutation of $\Re\langle\delta V_\chi\rangle < 0$ everywhere (`C2`):** Printed Eq. (67) reads $\langle\delta V_\chi\rangle = -i\frac{1}{6}M_{\rm P}^4(z/z_0)^6\ln(1+{\cal E}_2)$, hence $\Re\langle\delta V_\chi\rangle = +\frac{1}{6}M_{\rm P}^4(z/z_0)^6 \operatorname{Im}\ln(1+{\cal E}_2)$. For ${\cal E}_2 = \tilde\chi^2(e^{-2iu} - 1 + 2iu)$ with $u = \Delta\omega_k t$, $\operatorname{Im}{\cal E}_2 = \tilde\chi^2(2u - \sin 2u) > 0$ for all $u > 0$. At $u = 0.5, \tilde\chi^2 = 0.01$, 85-dps Arb gives $\operatorname{Im}\ln(1+{\cal E}_2) = 0.0015926100030679453485 > 0$, directly contradicting the text claim that $\Re\langle\delta V_\chi\rangle$ is always negative. Additionally, summing $N_s$ disconnected sites yields the cluster exponential $\exp({\cal E}_2)$, not the geometric series $1/(1+{\cal E}_2)$.
3. **Dicke spin index and Eq. (93) double-counting (`C3`):** The text writes $|\langle J, M+1|J^+|J,M\rangle|^2 = (N_s-M)(N_s+M+1)$ instead of $(J-M)(J+M+1)$ with $J = N_s/2$ (a `4x` error at $M=0$; text lists $M = N_s,\dots,0$ while Eq. (92) sums $-J\dots J$). Printed Eq. (93) writes $t_d = (\ln N_s / N_s)/\Gamma_k^R$ with $\Gamma_k^R = \Gamma_B N_s$, double-counting $N_s$. Direct `DOP853` integration of the corrected Eq. (91) master equation across $J \in \{10, 25, 50, 100\}$ ($|\sum P_M - 1| < 10^{-15}$) yields $\tau_{\rm peak}/(\ln N_s / N_s) \in [1.010, 1.055]$, while $\tau_{\rm peak}/(\ln N_s / N_s^2)$ grows linearly to `210.88` at $J = 100$.
4. **Dimensional and algebraic mismatches (`C4`):** Printed Eq. (100) writes $\frac{\sqrt{3}}{2}M_{\rm P}(z/z_0)^6\operatorname{Im}\ln(1-{\cal E}_2^2-\overline{\cal E}_4)$, missing $M_{\rm P}^3$ dimensionally and replacing $1/6$ of Eq. (67) with $\sqrt{3}/2$ (ratio $3\sqrt{3} = 5.1962$). Printed Eq. (68) has `SymPy` residual `0`, whereas printed Eq. (104) evaluates to `3.9992` at $u=0.01$ (setting $t=1$) versus exact `4.000e-8`.
5. **Equivalence-principle bound on $\gamma_J$ (`C5`):** Sec. II.B claims "essentially no observational constraint" on $\gamma_J$, yet Sec. VI states the late-time scalar is effectively massless ($m_{\rm eff} \sim H_0$) and printed Eq. (14) maps $\alpha_0 = \sqrt{8\pi}\gamma_J$. Under unscreened QCD trace-anomaly coupling (Damour & Donoghue 2010; MICROSCOPE Touboul et al. 2022, conservative $|\eta(\mathrm{Ti,Pt})| < 5\times 10^{-15}$, $\bar Q_g = 0.8$, $|\Delta Q_g| = 2\times 10^{-3}$), we obtain $|d_g| < 1.77\times 10^{-6}$ and $|\gamma_J| < 3.54\times 10^{-6}$ (order-of-magnitude bound absent screening or cancellation).

### 2.3 Right-Branch Late-Time ODE Evaluation

Integrating $V \propto x^2 e^{-\gamma_\chi x}$ from $z = 10^5$ to $z = 0$ (profiled $(\omega_b, \omega_{bc}, h)$ on `DESI DR2 + CMBcomp + Union3`) yields $\Delta\chi^2 = -0.0136$ ($w_0 = -0.99981$, $\chi^2 = 43.2154$) at $\gamma_\chi = 0.115$ ($x_f = 25$), $\Delta\chi^2 = -0.9408$ ($w_0 = -0.98619$) at $\gamma_\chi = 0.5$ ($x_f = 10$), $\Delta\chi^2 = -3.2812$ ($w_0 = -0.93024$) at $\gamma_\chi = 1.0$ ($x_f = 6$), and $\Delta\chi^2 = -1.4338$ ($w_0 = -0.83888$, asymptotic $w_\infty = -0.347$) at $\gamma_\chi = 1.4$ ($x_f = 5$). Thus the dynamically preferred $\gamma_\chi \sim 1$ is incompatible with left-branch inflation, while the BK18-compatible $\gamma_\chi = 0.115$ yields negligible improvement over $\Lambda$CDM.

## Theorem 3 — Two-Shoulder $\alpha$-Attractors (`Exp-I`/`Exp-II`), GW Ceiling, and `2605.00735` Audit

**Sources audited:** `arXiv:1703.00305v3`, `arXiv:1712.09693v3`, `arXiv:2505.13646v3` (Sec. 12), and `arXiv:2605.00735v1`. Verified in `scripts/prove_theorem_3.py` (`data/theorem_3_alpha_attractor_ode.json`).

1. **Asymptotic EOS proof:** For $V_{\rm Exp-II}(\varphi) = M^2 e^{-2\gamma}(e^{\gamma(\tanh(\varphi/\sqrt{6\alpha})+1)} - 1)$, setting $u = e^{2\varphi/\sqrt{6\alpha}} \to 0^+$ yields `SymPy` limit $V_{\rm Exp-II}/(2\gamma M^2 e^{-2\gamma} u) \to 1$, slope $\lambda_\infty = \sqrt{2/(3\alpha)}$, and exact attractor $w_\infty = -1 + 2/(9\alpha)$ (residual `0`; eternal acceleration iff $\alpha > 1/3$). At $3\alpha \in \{1, 2, 3, 5, 6, 7\}$, 85-dps Arb gives $w_\infty = -1/3, -2/3, -7/9, -13/15, -8/9, -19/21$.
2. **`arXiv:2605.00735v1` printed-PDF audit (`C7`–`C8`):** Printed Eq. (10) states $M^2/M_{\rm Pl}^4 = \frac{144\pi^2\alpha N_*}{2N_* - 3\alpha}A_s$, whereas $A_s = V/(24\pi^2 M_{\rm Pl}^4\epsilon_*)$ with $\epsilon_* = 3\alpha/[4(N_* + \sqrt{3\alpha}/2)^2]$ gives $\frac{72\pi^2\alpha A_s}{(2N_*+\sqrt{3\alpha})^2}$ — printed Eq. (10) overestimates $M^2$ by `15,973.8x` at $(N_*, \alpha) = (60, 7/3)$ (the paper's Sec. V text notes its numerical code bypasses Eq. 10). Printed Eq. (18) defines $z = \kappa\sqrt{\rho_\psi}/(\sqrt{3}H)$ yet uses $z$ as $\Omega_\psi$ in $q$ and Eq. (22); $\epsilon$ is overloaded as both $\frac{1}{2}(V'/V)^2$ (Eq. 6) and $V'/V$ (Eqs. 19–20); Eq. (26) omits $k^2$ on $h_k^\lambda(\tau)$. Printed Eq. (44) matches Eq. (43) (`SymPy` residual `0`) strictly for $0 < \alpha < \sqrt{2/3}/\mathcal{C}$.
3. **Sharp-cutoff GW $n_s$ ceiling:** Adding $\ln(H_*/H_{\rm end}) = \frac{1}{2}\ln(3/2) + \frac{1}{2}\sqrt{3\alpha}$ to Theorem 1's universal ceiling (`0.13738` / `0.17`) gives an **upper bound** on $N_*$ and $n_s$ (before smooth-cutoff tensor suppression and `P-ACT-LB2` shift to `0.9752`): across all $3\alpha \in \{1,2,3,5,6,7\}$, $n_s^{\max} \in [0.96810, 0.96826]$ (`-1.78σ` to `-1.82σ` below `P-ACT-LB`, $T_{\rm reh}^{\min} \in [0.96, 1.58]\times 10^6\,\mathrm{GeV}$). Notably, Kallosh & Linde (`arXiv:2505.13646v3`) Sec. 12 Eq. (`quint`) illustrates $n_s \approx 0.973$ with $N_e = 70$, exceeding $N_*^{\rm univ}(1, 0.17) = 61.80$ by `8.20` e-folds (`C10`).
4. **Full late-time ODE evaluation (`DESI DR2 + CMBcomp + Union3`, profiled $(\omega_b, \omega_{bc}, h)$):**

| Model | $3\alpha$ | $T_{\rm reh}$ (GeV) | $\phi_f/M_{\rm Pl}$ | $w_0$ | $w_a^{\rm eff}$ | $\Delta\chi^2$ vs. $\Lambda$CDM |
|---|---:|---:|---:|---:|---:|---:|
| `Exp-I` | 5 | $10^{7}$ | `-26.45` | `-1.00000` | `0.00000` | `0.0000` |
| `Exp-I` | 5 | $10^{10}$ | `-15.17` | `-0.99997` | `-0.00005` | `-0.0024` |
| `Exp-I` | 5 | $10^{12}$ | `-7.65` | `-0.70913` | `-0.09444` | `+35.2161` |
| `Exp-I` | 3 | $10^{12}$ | `-9.00` | `-0.99543` | `-0.00598` | `-0.3301` |
| `Exp-II` | 7 | $10^{7}$ | `-25.41` | `-0.95627` | `-0.05984` | `-2.4940` |
| `Exp-II` | 7 | $10^{10}$ | `-14.13` | `-0.94841` | `-0.06909` | `-2.7855` |
| `Exp-II` | 7 | $10^{12}$ | `-6.61` | `-0.49953` | `+0.15514` | `+1010.6020` |
| `Exp-II` | 3 | $10^{7}$ | `-27.80` | `-0.89701` | `-0.13317` | `-3.4278` |
| `Exp-II` | 3 | $10^{10}$ | `-16.52` | `-0.89696` | `-0.13321` | `-3.4273` |
| `Exp-II` | 2 | $10^{7}$ | `-28.71` | `-0.84407` | `-0.19014` | `-1.5669` |

`Exp-II` genuinely improves over $\Lambda$CDM by up to $\Delta\chi^2 = -3.43$ (`3\alpha = 3`) — while remaining `10.30` units worse than free CPL (`-13.72`) and pushed to `-1.78σ` to `-1.82σ` below `P-ACT-LB` $n_s$ by the GW $\Delta N_{\rm eff}$ ceiling.

## Theorem 4 — Universal Pole/KKLTI Attractor, Logarithmic-QI & Chaotic-QI, Phase Sensitivity, and 5-Paradigm Trilemma

**Sources audited:** `arXiv:2505.13646v3` (Sec. 13.2) and `arXiv:2402.04316v1` / *EPJC* 85, 48 (2025) (card source #4, Eqs. 4.8, 4.12, Table 1, Eq. 6.2). Verified in `scripts/prove_theorem_4.py` (`data/theorem_4_trilemma_nonflat_logqi.json`).

### 4.1 Universal Pole / KKLTI Attractor Theorem

Any canonical potential with large-field polynomial approach $V(\phi) = V_0(1 - c\phi^{-k} + \dots)$ ($k > 0$) yields leading-order slow-roll attractor (`SymPy` residual `0` against `2505.13646` Eqs. `ns`, `quart`, `D5`, `pol2`, and the $k = 2n$ parameterization):

$$n_s = 1 - \frac{2(k+1)}{(k+2)N_*} = 1 - \frac{q}{(q-1)N_*}\quad\left(k = \frac{2}{q-2}\right), \qquad r = \frac{8c^2 k^2}{[k(k+2)c N_*]^{2(k+1)/(k+2)}}.$$

### 4.2 Mishra–Sahni Logarithmic-QI (Eq. 4.12) and Chaotic-QI (Eq. 4.8)

For $V(\phi) = V_0 \ln[(m^2 + \phi^2)/m_p^2]$ (untouched by `#10353`), reheating occurs in the quadratic minimum $V \simeq (V_0/m^2)\phi^2$ ($w_{\rm re} = 0$, Eq. 6.2 exact), giving no kination GW enhancement and placing self-consistent $N_* \in [48, 57]$ squarely inside `P-ACT-LB` $1\sigma$ and `BK18`: at $N_e = 55$, $n_s = 0.97570$ (`+0.41σ`), $r = 0.02729$ (`< 0.036`). However:

- **Table 1 column-swap catch (`C6`):** Printed Table 1 of `arXiv:2402.04316v1` lists $(N_e=60: r=0.0311)$ and $(N_e=50: r=0.0252)$ — violating monotonicity $dr/dN_e < 0$. Exact background ODE integration gives $r(60) = 0.02511$ (`diff = 8.6e-5` from printed `0.0252`), $n_s(60) = 0.97751$ (exact match), and $r(50) = 0.03105$ (`diff = 5.3e-5` from printed `0.0311`), $n_s(50) = 0.97281$ (exact match), proving the two $r$ entries are swapped.
- **Extreme mass tuning:** Setting $V_{\rm DE} = V_0 \ln(m^2/m_p^2) = 10^{-120}m_p^4$ with $V_0 = 2.055 \times 10^{-10} m_p^4$ requires $m/m_p - 1 = 2.43 \times 10^{-111}$ ($\log_{10} = -110.61$; $m < m_p$ gives an AdS vacuum $V(0) < 0$), and late-time $w_0 = -1$ ($\Delta\chi^2 = +13.72$ worse than CPL).
- **Chaotic-QI Eq. (4.8):** $V = V_0(\phi/\mu)^{2p}/\tanh^{2p}(\phi/M)$ matches monomial $|\phi|^{2p}$ during inflation with $w_{\rm re} = 0$ near the origin; at $N_* = 55$, `BK18` forces $p \le 0.2481$ ($2p \le 0.4961$) and $n_s \ge 0.97736$ (`+0.90σ`), with late-time $w_0 = -1$.

### 4.3 Freeze-Out Phase Sensitivity Demonstration

Motivated by reviewer comment `8120349833` on `#10353`, evolving a steep-wall oscillating plateau $V(\phi)/\rho_{\rm DE} = \exp[c N^{2n}/(N^{2n}+\phi^{2n})]$ ($n=3, N=4\,M_{\rm Pl}, c=254$) from freeze-out at $z = 10^4$ to $z = 0$ confirms quantitatively that deep-floor freeze-out ($\Delta\ln V = 10^{-4}$, $\phi_f = 46.72$) gives $w_0 = -1.000000$, whereas partial-wall freeze-out yields $w_0 = -0.9879$ ($\Delta\ln V = 0.5$), $-0.8738$ ($\Delta\ln V = 1.5$), and $-0.7489$ ($\Delta\ln V = 3.0$). Hence single-field plateau QI models do **not** universally end at $w_0 = -1$ without imposing a deep-floor freeze-out condition.

### 4.4 Unified 5-Paradigm Common-Origin Trilemma

| Paradigm | $n_s$ at benchmark | $r$ | `BK18` + `P-ACT-LB` $2\sigma$ | $\Delta N_{\rm eff}^{\rm GW}$ ok | Late-time $w_0$ | Beats $\Lambda$CDM (`DR2+CMB+U3`) |
|---|---:|---:|:---:|:---:|---|:---:|
| Peebles–Vilenkin quartic (`9810509`) | `0.95219` | `0.25498` | No | Yes | $\approx -1$ (frozen) | No |
| KOY25 eJBD Eq. (2) (`2503.02409v2`) | `0.96231` | `0.03600` | No | Yes | $[-1, -0.33]$ | No |
| $\alpha$-attractor `Exp-II` $3\alpha=7$ (`2605.00735`) | `0.96820` | `0.00671` | Yes (`-1.79σ`) | Yes | `-0.8970` (`3a=3`) | Yes (`-3.43`) |
| Mishra–Sahni Log-QI Eq. (4.12) (`2402.04316`) | `0.97570` | `0.02729` | Yes (`+0.41σ`) | Yes | `-1.000` (tuned $10^{-111}$) | No |
| Mishra–Sahni Chaotic-QI Eq. (4.8) (`2402.04316`) | `0.97736` | `0.03600` | Yes (`+0.90σ`) | Yes | `-1.000` (origin) | No |

Across all five tested canonical/eJBD single-field paradigms, **none** simultaneously achieves (A) `1σ` `P-ACT-LB` $n_s$ + `BK18` $r < 0.036$, (B) `ACT DR6` $\Delta N_{\rm eff}^{\rm GW} < 0.1374$, and (C) `DESI DR2 + CMBcomp + Union3` dynamical dark energy matching CPL's $\Delta\chi^2 = -13.72$ without extreme floor tuning.

## Theorem 5 — Primary-Source Printed-PDF Audit Summary

`scripts/audit_literature.py` (`data/theorem_5_literature_audit.json`) audits all 4 `PC-111` card sources plus 8 additional primary sources (13 arXiv PDFs including `2503.02409` `v1` and `v2`, plus Crossref metadata for *EPJC* 85, 48, 2025 because Springer's PDF endpoint served a cookie redirect HTML page). Entries are strictly partitioned into `10` `checked_by_calculation` items (`9` discrepancy/check flags dynamically set from JSON residuals: `C1`–`C8`, `C10`; `C9` verifies PV Eq. (23) residual `0` while noting modern $\lambda$ scaling) and `8` `manual_reading_only` entries (including `arXiv:2211.09978v1` pp. 51–52 and live Issue `#10353`).

## Independent C++17 Cross-Check

Zero-dependency C++17 (`g++ -std=c++17 -O2 -Wall -Wextra -Werror scripts/crosscheck.cpp`) independently reproduces four ODE trajectories (`PV_A4` and `KOY25_G05` quiescent thawing plus `EXP1_A53` and `EXP2_A73` steep-cliff rolling tests), `Log-QI` slow-roll quadrature at $N_e = 50, 60$, and all four Dicke master-equation integrations ($J = 10, 25, 50, 100$) to maximum absolute discrepancy `1.929e-07` against Python/SciPy `DOP853` (`data/theorem_6_cpp_crosscheck.json`).

## Honest Limits

- All late-time likelihoods use the compressed early-Universe CMB prior (`arXiv:2503.14738` CamSpec compression) rather than full Planck/ACT/SPT power spectra, and `Union3` rather than unbinned `Pantheon+`/`DES-SN5YR`/`DES-Dovekie`.
- Theorem 1's GW ceiling uses the sharp-cutoff sudden de Sitter–to–stiff matching; smooth-cutoff tensor transfer (as in `2605.00735`) yields slightly tighter $N_*$ and $n_s$ upper bounds.
- Theorem 2's exclusion applies strictly to printed Eq. (2) of `arXiv:2503.02409v2` (not multi-field or modified-potential variants in `arXiv:2405.13402`); the `gamma_J` EP bound assumes unscreened QCD trace-anomaly coupling with no cancellations.
- Theorem 3's `phi_f(T_reh)` assumes negligible instant-preheating backreaction ($g < 10^{-3}$).
- The 5-paradigm trilemma does **not** rule out non-canonical/k-essence, multi-field, screened modified-gravity, or phantom-crossing dark-energy models.
