# Linear Two-Fluid Perturbation Analysis, $\Lambda$CDM Benchmark, and Forensic Audit for `PC-000048`

**Problem:** [PC-48 · Universality of free fall for dark matter and ordinary matter](https://openrsi.foundation/openrsi-physics/#commons/p/PC-000048) (`PC-000048`, *research_frontier*)  
**Status of claim:** **Partial result** (Revision 2) — `PC-000048` remains **open**.

> **Scope and honesty notice.** This document analyzes the coupled linear baryon–cold dark matter (CDM) perturbation equations for a dark-matter-only Yukawa fifth force — the physical sector modeled by the bundled `solve.cpp` `force()` branch — separating **rederivations of prior results** (Theorem 1, item 1 from [Archidiacono et al. 2022](#ref-archidiacono2022), Eq. 4.17; Theorem 2, item 1 from [Creminelli et al. 2014](#ref-creminelli2014), Eqs. 13–15, and [Archidiacono et al. 2022](#ref-archidiacono2022), Eq. 4.25) from the **new results of this submission** (Section 1.1: the exact repulsive oscillation threshold $\alpha_{\rm osc}(f_d)$, the exact elementary finite-range Yukawa closed form and short-range scaling laws, the exact forward-Euler error law for `solve.cpp`, the converged fixed-background flat $\Lambda$CDM + radiation benchmark with late-onset [Grimm et al. 2025](#ref-grimm2025) mapping, and the 8-defect audit of all 4 production shards totaling `4,096` replicas and `102,400` mode integrations). All analytical claims are verified with exact rational arithmetic and 60-digit outward-rounded integer interval arithmetic (plus `sympy`, 80-digit `python-flint`, and 80-digit `mpmath` cross-checks). All Section 5.2 perturbation evolutions omit scalar-field background modifications (dark-matter mass evolution, Hubble shift, mediator energy density, and CMB recalibration; cf. [Clini et al. 2026](#ref-clini2026), Eqs. 3–5, and [Costa et al. 2026](#ref-costa2026)) and are explicitly labeled as **fixed-background illustrations** rather than predictions of the published models or bounds. This work does **not** perform an empirical likelihood fit to galaxy, lensing, or CMB survey data, does **not** simulate nonlinear screening, and does **not** claim any detection or tighter empirical bound on $|\eta(\lambda)|$ or $|\Delta G/G_N|$.

---

## 1. Physical Equations and Relation to `PC-000048`

In the sub-horizon Newtonian limit of a flat FLRW universe with Hubble rate $H(a)$, total matter density fraction $\Omega_m(a) = \Omega_{m,0} a^{-3} / E^2(a)$ where $E(a) = H(a)/H_0$, baryon fraction $f_b = \Omega_{b,0}/\Omega_{m,0}$, and CDM fraction $f_d = \Omega_{c,0}/\Omega_{m,0} = 1 - f_b$, a light mediator of physical Compton wavelength $\lambda = m_\phi^{-1}$ coupled exclusively to CDM with strength $\alpha \equiv \Delta G_{\rm dd}/G_N$ relative to Newtonian gravity modifies the Poisson equation as
$$-k^2 \Phi_N = 4\pi G_N a^2 \bar\rho_m \bigl(f_b \delta_b + f_d \delta_d\bigr), \qquad -\bigl(k^2 + a^2/\lambda^2\bigr)\Phi_Y = 4\pi G_N \alpha a^2 \bar\rho_m f_d \delta_d.$$
For an attractive spin-0 scalar mediator with conformal coupling $\beta_d$ to CDM and $\beta_b = 0$ to baryons, $\alpha = 2\beta_d^2 \ge 0$ (e.g., [Amendola 2000](#ref-amendola2000); [Bottaro et al. 2024](#ref-bottaro2024)). Across the cited papers, the equivalent coupling conventions are: $\alpha = 2\alpha_{\rm C}^2$ in [Creminelli et al. (2014)](#ref-creminelli2014) (whose Eq. 4 denotes the scalar coupling by $\alpha_{\rm C}$), and $\alpha = \beta$ in the pure fifth-force (5F) limit $\partial\log m_\chi/\partial s \simeq 1$ of [Archidiacono et al. (2022)](#ref-archidiacono2022) (where $m_\chi(s) = m_\chi e^{-\sqrt{2\beta}\,s}$ defines $\beta = 2\beta_d^2$). A repulsive spin-1 vector mediator yields $\alpha < 0$. Neglecting baryon pressure/Jeans suppression, conformal mass-evolution friction, and relativistic metric terms (limitations detailed in Section 6), the linear density contrasts $b \equiv \delta_b$ and $d \equiv \delta_d$ satisfy, in e-fold time $N = \ln a$ (primes denoting $d/dN = a\,d/da$, $v \equiv b'$, $u \equiv d'$):
$$\begin{aligned}
b'' + \gamma(a)\,b' &= \frac{3}{2}\Omega_m(a)\bigl(f_b b + f_d d\bigr), \\
d'' + \gamma(a)\,d' &= \frac{3}{2}\Omega_m(a)\bigl(f_b b + f_d[1 + y(k, a)]\,d\bigr),
\end{aligned} \tag{1}$$
where
$$\gamma(a) \equiv 2 + \frac{H'(a)}{H(a)}, \qquad y(k, a) \equiv \alpha\,\frac{k^2}{k^2 + (a/\lambda)^2} = \alpha\,\frac{(k\lambda)^2}{(k\lambda)^2 + a^2}. \tag{2}$$
In first-order form for $X = (b, d, v, u)^T$, Eq. (1) reads $X' = A(N) X$ with
$$A(N) = \begin{pmatrix} 0 & 0 & 1 & 0 \\ 0 & 0 & 0 & 1 \\ \tfrac{3}{2}\Omega_m f_b & \tfrac{3}{2}\Omega_m f_d & -\gamma & 0 \\ \tfrac{3}{2}\Omega_m f_b & \tfrac{3}{2}\Omega_m f_d(1+y) & 0 & -\gamma \end{pmatrix}. \tag{3}$$

Notice the exact sign and frame check on `solve.cpp` lines 119–121: `range` is a **physical** Compton wavelength $\lambda$, so for comoving wavenumber $k$ the physical wavenumber is $k_{\rm phys} = k/a$, giving $k_{\rm phys}^2/(k_{\rm phys}^2 + \lambda^{-2}) = k^2/(k^2 + (a/\lambda)^2)$. Because baryons fall purely on metric geodesics while CDM feels both $G_N$ (from baryons) and $G_N(1+y)$ (from CDM), the asymmetric coupling in Eq. (1) correctly represents a DM-only fifth force.

In the notation of `PC-000048`, the instantaneous mode-by-mode acceleration difference between CDM and baryons is $\epsilon_Y(k, a) \equiv (a_{\rm DM} - a_b)/a_b = f_d y(k, a) d / (f_b b + f_d d)$, yielding the dimensionless Eötvös parameter
$$\eta(k, a) \equiv \frac{2(a_{\rm DM} - a_b)}{a_{\rm DM} + a_b} = \frac{2\epsilon_Y(k, a)}{2 + \epsilon_Y(k, a)} = \frac{2 f_d y(k, a)\,d}{f_d\bigl(2 + y(k, a)\bigr)\,d + 2 f_b b}. \tag{4}$$
For $|\alpha| \ll 1$ and $b \simeq d$, $\eta(k, a) \simeq f_d y(k, a) \to f_d \alpha$ for $k \gg a/\lambda$.

### 1.1 Prior-work attribution and novelty boundary

| Component | Status | Prior source / specific new contribution |
|---|---|---|
| Theorem 1, item 1: $(\delta_m, \Delta)$ basis & Eq. (5) | **Rederivation** | Total and relative density variables introduced in [Archidiacono et al. (2022)](#ref-archidiacono2022), Eq. (4.17); restated here in matrix form for general $y(k, a)$ without scalar-field background modifications. |
| Theorem 1, item 2: Liouville–Wronskian law, Eq. (6) | **Standard identity** | Jacobi–Liouville determinant formula applied to Eq. (3), used as an integrator conservation check. |
| Theorem 1, item 3: Eqs. (7)–(8) & discriminant | **Elementary corollary / diagnostic** | Integrating-factor form of Eq. (5) and $\alpha = 0$ EdS post-drag lag (physical context: [Tseliakhovich & Hirata 2010](#ref-tseliakhovich2010)); the quantitative $z = 0$ velocity-to-density bias ratio $(u/v-1)/(d/b-1)$ (`0.01187` vs `1.0015`) is computed as a benchmark diagnostic. |
| Theorem 2, item 1: Eqs. (9)–(11) constant-$y$ spectrum | **Rederivation** | [Creminelli et al. (2014)](#ref-creminelli2014), Eqs. (13)–(15) give the constant bias $b_{\rm C} = d/b$ and growth equation for general flat $\Lambda$CDM $\Omega_m(a)$ (algebraically equivalent to Eq. (9) via $\alpha = 2\alpha_{\rm C}^2$); [Archidiacono et al. (2022)](#ref-archidiacono2022), Eq. (4.25) gives the leading $\frac{3}{5} f_d^2 \alpha$ slope without background corrections (Eq. 4.24 shows background corrections raise this by $5/3$). The explicit $\mathcal{O}(\alpha^2)$ term, global $\alpha \in \mathbb{R}$ bound $\mathcal{D}(\alpha) \ge 4 f_b f_d > 0$, and single-fluid $\lambda_{\rm naive}$ comparison are explicit consequences. |
| Theorem 2, item 2: Eq. (12) repulsive threshold $\alpha_{\rm osc}(f_d)$ | **Claimed as new** | Exact rational threshold $\alpha_{\rm osc}(f_d) = -25/[24 f_d(25 - 24 f_d)]$ for repulsive $\alpha < 0$ isocurvature damped oscillations in EdS, with 60-digit outward-rounded interval enclosures. |
| Theorem 2, item 3: Eqs. (14)–(16) finite-range Yukawa closed form | **Claimed as new** | Elementary $\mathcal{O}(\alpha)$ EdS closed form in $\arctan$ and $F(t) = \int \frac{t^2}{1+t^4}\,dt$, short-range scaling laws $\Delta_1/a \propto \xi^2/(a_0 a)$ and $\Delta_1'/a \propto \xi^2/(a^{3/2}a_0^{1/2})$, and exact `43/100` $k\lambda$ degeneracy verification. (Eq. 13's leading log term $\frac{3}{5} f_d^2 \alpha \ln(a/a_0)$ reproduces [Archidiacono et al. 2022](#ref-archidiacono2022), Eq. 4.25.) |
| Theorem 3: exact forward-Euler error law | **Claimed as new (audit)** | Exact spectral multipliers and amplitude deficits of `solve.cpp`'s discrete scheme, plus worst-case shard-1 ODE error. |
| Theorem 4 & Section 6: Planck 2018 benchmark & 4-shard audit | **Claimed as new (benchmark/audit)** | Converged fixed-background $\Lambda$CDM + radiation RK4 benchmark (equal-$f_d$ `+23.12%` short-range $d/b - 1$ shift from $\delta_m$ dropping `21.29%` while $\Delta$ drops `3.09%`, vs `-0.74%` long-range; `15.50×` equal-$f_d$ / `15.56×` vs `solve.cpp` early-start boost; `8,038×` fixed-background growth-memory illustration; late-onset [Grimm et al. 2025](#ref-grimm2025) mapping; constant-coupling $a_{\rm rec}$ rows explicitly labeled as fixed-background illustrations), 8-defect audit of `solve.cpp` and `102,400` modes, and pure-stdlib verifier with 13 tamper tests. |

---

## 2. Theorem 1 — $(\delta_m, \Delta)$ Decomposition (Rederivation), Liouville–Wronskian Law, and Compton-Drag Relaxation

**Statement.** For **any** flat FLRW expansion history $H(a)$, any $f_b, f_d$ with $f_b + f_d = 1$, and any scale- and time-dependent mediator kernel $y(k, a)$:

1. **Exact change of basis (rederivation / matrix form of [Archidiacono et al. 2022](#ref-archidiacono2022), Eq. 4.17).** Let $\delta_m \equiv f_b b + f_d d$ (total matter contrast) and $\Delta \equiv d - b$ (CDM–baryon relative/isocurvature contrast, denoted $\delta_r$ in [Archidiacono et al. 2022](#ref-archidiacono2022)), so $b = \delta_m - f_d \Delta$ and $d = \delta_m + f_b \Delta$. Neglecting background scalar-field mass evolution (i.e., dropping the conformal friction term $\frac{\partial\log m_\chi}{\partial s}\bar s'$ and background $\Omega_m$ shift of [Archidiacono et al. 2022](#ref-archidiacono2022), Eq. 4.16), $Y = (\delta_m, \Delta, \delta_m', \Delta')^T = P X$ satisfies $Y' = B(N) Y$ with $B = P A P^{-1}$ given by
   $$\begin{aligned}
   \delta_m'' + \gamma(a)\,\delta_m' &= \frac{3}{2}\Omega_m(a)\bigl(\delta_m + f_d^2 y(k, a)\,d\bigr) = \frac{3}{2}\Omega_m(a)\bigl[(1 + f_d^2 y)\delta_m + f_b f_d^2 y\,\Delta\bigr], \\
   \Delta'' + \gamma(a)\,\Delta' &= \frac{3}{2}\Omega_m(a)\,f_d y(k, a)\,d = \frac{3}{2}\Omega_m(a)\bigl[f_d y\,\delta_m + f_b f_d y\,\Delta\bigr].
   \end{aligned} \tag{5}$$
   Note the factor $f_d^2$ in $\delta_m''$ versus $f_d$ in $\Delta''$: because baryons do not feel the fifth force, the total-matter growth source receives an enhancement proportional to $f_d^2 y$, not $f_d y$.

2. **Exact Liouville–Wronskian conservation law.** Any $4\times 4$ fundamental matrix $\Phi(N)$ of Eq. (3) obeys
   $$\det \Phi(N) = \det \Phi(N_0)\,\exp\!\left(-2\int_{N_0}^N \gamma(\tilde N)\,d\tilde N\right) = \det \Phi(N_0)\left(\frac{a_0^2 H(a_0)}{a^2 H(a)}\right)^2. \tag{6}$$

3. **Exact integrating-factor integral for $\Delta$ and $\alpha = 0$ decoupling.** Using $\Omega_m(a)\,a^2 H(a) = H_0^2 \Omega_{m,0} / [a H(a)]$, the relative equation integrates identically to
   $$\Delta'(a) = \frac{a_0^2 H(a_0)}{a^2 H(a)}\,\Delta'(a_0) + \frac{3 H_0^2 \Omega_{m,0} f_d}{2 a^2 H(a)}\int_{a_0}^a \frac{y(k, \tilde a)\,d(\tilde a)}{\tilde a^2 H(\tilde a)}\,d\tilde a. \tag{7}$$
   When $\alpha = 0$ ($y \equiv 0$), equal initial conditions $\Delta(a_0) = \Delta'(a_0) = 0$ imply $\Delta(a) \equiv 0$ identically. For pure tight-coupling/post-drag initial conditions at recombination $a_r$ ($b(a_r) = b'(a_r) = 0$, $d(a_r) = d'(a_r) = d_r$) in Einstein–de Sitter (EdS, $\Omega_m \equiv 1$, $H \propto a^{-3/2}$), Eq. (7) yields the exact solution
   $$\Delta(a) = d_r\!\left(3 - 2\sqrt{\frac{a_r}{a}}\right), \qquad \delta_m(a) = f_d d_r\,\frac{a}{a_r}, \tag{8}$$
   giving residual biases $d/b - 1 = 0.335097$, $u/v - 1 = 0.034027$ at $a = 0.01$ ($z = 99$, for $a_r = 1/1090$, $f_d = 0.84$), and $d/b - 1 = 0.003219$, $u/v - 1 = 3.308\times 10^{-5}$ at $a = 1$ ($z = 0$).

**Proof.** Direct block multiplication checks $P A P^{-1} = B$ identically (verified in exact `fractions.Fraction` arithmetic with residual $0$). Since $\operatorname{tr} A(N) = -2\gamma(a) = -2(2 + d\ln H/d\ln a) = -2\,d\ln(a^2 H)/dN$, Jacobi's formula gives Eq. (6). Multiplying the $\Delta$ row of Eq. (5) by the integrating factor $a^2 H(a)$ yields $\frac{d}{dN}(a^2 H \Delta') = \frac{3}{2} H_0^2 \Omega_{m,0} f_d y(k, a) d(a)/[a H(a)]$; rewriting $dN = da/a$ gives Eq. (7). Setting $y = 0$, $\Omega_m = 1$, $H(a) = H_0 a^{-3/2}$, $\Delta(a_r) = \Delta'(a_r) = d_r$, and $\delta_m(a_r) = \delta_m'(a_r) = f_d d_r$ gives $\Delta' = d_r (a_r/a)^{1/2}$, integrating to Eq. (8). $\square$

**Verification (`verify.py`).** Exact rational residual $0$ for Eq. (4) (and its $b = d$ limit $2 f_d y / (2 + f_d y)$) and for $P A P^{-1} = B$. Relative error of Eq. (6) using RK4 (`n = 1600`) with nonzero $\alpha = 0.05$, $\lambda = 1.0\,\mathrm{Mpc}$, $k = 0.2\,\mathrm{Mpc}^{-1}$: `4.70e-11` (EdS), `3.87e-11` ($\Lambda$CDM), `1.35e-10` ($\Lambda$CDM+radiation). Eq. (8) matches RK4 to `< 1e-9` on $\Delta$ and `< 1e-10` relative on $\delta_m$.

**Physical discriminant.** For a decaying post-recombination baryon lag ($\alpha = 0$), $\Delta$ saturates to a constant while $\Delta' \propto (a^2 H)^{-1}$ decays, giving a tiny velocity-to-density bias ratio $(u/v - 1)/(d/b - 1)$ at $z = 0$: `0.01028` in EdS and `0.01187` in Planck 2018 $\Lambda$CDM + radiation (Section 5.3). In contrast, a persistent long-range dark-sector fifth force drives $\Delta \propto D(a)$ and gives $(u/v - 1)/(d/b - 1) = 1.0015$ at $z = 0$ — separating genuine fifth-force driving from finite-recombination relaxation by nearly two orders of magnitude.

---

## 3. Theorem 2 — Constant-$y$ EdS Spectrum (Rederivation), Repulsive Oscillation Threshold, and Finite-Range Yukawa Closed Form

**Statement.** Consider the EdS limit ($\Omega_m \equiv 1$, $\gamma \equiv 1/2$) of Eq. (1) with $0 < f_d < 1$, $f_b = 1 - f_d$:

1. **Constant-$y$ ($k \gg a/\lambda$) spectrum (rederivation of [Creminelli et al. 2014](#ref-creminelli2014), Eqs. 13–15, and [Archidiacono et al. 2022](#ref-archidiacono2022), Eq. 4.25).** When $y(k, a) \equiv \alpha$ is constant, the characteristic polynomial of $A$ factors identically as a quadratic in $s \equiv \lambda(\lambda + 1/2)$:
   $$\det(\lambda I - A) = s^2 - \frac{3}{2}(1 + f_d\alpha)s + \frac{9}{4} f_b f_d \alpha = 0, \qquad s_\pm(\alpha) = \frac{3}{4}\!\left[1 + f_d\alpha \pm \sqrt{\mathcal{D}(\alpha)}\right], \tag{9}$$
   where the discriminant satisfies the global strict positivity bound
   $$\mathcal{D}(\alpha) \equiv (1 + f_d\alpha)^2 - 4 f_b f_d \alpha = \bigl(f_d\alpha + 2 f_d - 1\bigr)^2 + 4 f_b f_d \ge 4 f_b f_d > 0 \qquad \forall\,\alpha \in \mathbb{R}, \tag{10}$$
   so $s_+(\alpha) > s_-(\alpha)$ never cross. The four eigenvalues are $\lambda = \bigl(-1 \pm \sqrt{1 + 16 s_\pm(\alpha)}\bigr)/4$. For small $|\alpha|$, the fastest growing mode and its eigenvector ratio satisfy
   $$\lambda_+(\alpha) = 1 + \frac{3}{5} f_d^2 \alpha + \frac{3}{5} f_d^3\!\left(f_b - \frac{6}{25} f_d\right)\alpha^2 + \mathcal{O}(\alpha^3), \qquad \frac{d_+}{b_+} = \frac{\frac{2}{3} s_+(\alpha) - f_b}{f_d} = 1 + f_d\alpha + \mathcal{O}(\alpha^2). \tag{11}$$
   **Equivalence to prior results.** Identifying $w_A = f_b$, $w_B = f_d$, constant relative bias $b_{\rm C} \equiv d/b$, and $\alpha = 2\alpha_{\rm C}^2$ (where $\alpha_{\rm C}$ is the scalar coupling in [Creminelli et al. 2014](#ref-creminelli2014), Eq. 4), Eq. (11) gives $s = \frac{3}{2}(w_A + w_B b_{\rm C})$, matching their growth equation Eq. (15) (which holds more generally for any flat $\Lambda$CDM $\Omega_m(a)$ with $db_{\rm C}/d\ln a = 0$, their Eq. 13). Substituting $s = \frac{3}{2}(f_b + f_d b_{\rm C})$ into Eq. (9) yields identically
   $$q_s(s) = \frac{9}{4} f_d b_{\rm C}\!\left[f_d b_{\rm C} + f_b\!\left(1 - \frac{1}{b_{\rm C}}\right) - f_d(1 + 2\alpha_{\rm C}^2)\right] = 0,$$
   and $b_{\rm C} = 0$ is excluded since $q_s(\frac{3}{2}f_b) = -\frac{9}{4}f_b f_d < 0$ (verified in exact `fractions.Fraction` arithmetic in `verify.py` with residual `0`). Thus Eq. (9) is algebraically equivalent to [Creminelli et al. (2014)](#ref-creminelli2014), Eq. (14) (extending analytically from $\alpha = 2\alpha_{\rm C}^2 \ge 0$ to repulsive $\alpha < 0$). The leading $\frac{3}{5} f_d^2 \alpha$ growth slope (without background modifications) likewise reproduces [Archidiacono et al. (2022)](#ref-archidiacono2022), Eq. (4.25) (where their 5F parameter $\beta$ corresponds to $\alpha$); note that in a self-consistent massless/light scalar-field 5F cosmology, background modifications (dark-matter mass evolution and Hubble shift) raise the total-matter density-contrast growth slope by a factor $5/3$ to $f_d^2 \alpha$ ([Archidiacono et al. 2022](#ref-archidiacono2022), Eq. 4.24; [Clini et al. 2026](#ref-clini2026), Eqs. 3–5), while for a massless linearly coupled scalar this enhanced contrast growth cancels against the faster background dark-matter density dilution so that the growth of the total density perturbation $\delta\rho_{\chi b}$ (and Bardeen potential $\Phi_{\rm B}$) is unchanged at leading order in $\beta f_d^2$ ([Costa et al. 2026](#ref-costa2026), `arXiv:2510.00098`). As a direct corollary, for all $\alpha > 0$, $\lambda_+(\alpha) < \lambda_{\rm naive}(\alpha) \equiv \bigl(-1 + \sqrt{1 + 24(1 + f_d\alpha)}\bigr)/4 = 1 + \frac{3}{5} f_d\alpha + \mathcal{O}(\alpha^2)$: treating CDM+baryons as a single fluid with effective $G(1 + f_d\alpha)$ overestimates the leading fixed-background growth-exponent shift by a factor $1/f_d$ (`+19.05%` at $f_d = 0.84$, `+18.64%` at Planck 2018 $f_d = 12000/14237$).

2. **Exact repulsive complex-oscillation threshold (new).** Since $s_-(\alpha) < 0$ for $\alpha < 0$, the pair of relative isocurvature eigenvalues $\bigl(-1 \pm \sqrt{1 + 16 s_-(\alpha)}\bigr)/4$ becomes complex-conjugate (damped oscillations $\Delta \propto a^{-1/4}\cos(\omega \ln a + \phi)$) precisely when $\alpha < \alpha_{\rm osc}$, where $1 + 16 s_-(\alpha_{\rm osc}) = 0$ solves to the exact rational threshold
   $$\alpha_{\rm osc}(f_d) = -\frac{25}{24 f_d(25 - 24 f_d)} \quad \bigl(\text{for } 0 < f_d < 1\bigr). \tag{12}$$
   Numerically, $\alpha_{\rm osc}(0.84) = -15625/60984 \in [-0.256214744851109, -0.256214744851108]$ and $\alpha_{\rm osc}(12000/14237) = -202692169/782496000 \in [-0.259032850008179, -0.259032850008178]$. Comparing with [Grimm, Bonvin & Tutusaus (2025)](#ref-grimm2025) requires mapping their Euler-equation parameter $\Gamma$ (which multiplies the **full** gravitational potential $\Psi$ in their Eq. 1; estimator Eq. 2) to our DM-only coupling via $\Gamma \simeq f_d \alpha$ (for $b \simeq d$, $k \gg a/\lambda$, and $V_g = V_{\rm dm}$). At Planck 2018 $f_d = 12000/14237$, their negative bound $\Gamma = -0.21$ corresponds to $\alpha \simeq \Gamma/f_d = -0.2491475$, lying only **`0.009885`** (`3.82%` of $|\alpha_{\rm osc}|$) above the exact EdS oscillation threshold $\alpha_{\rm osc}(f_{d,\rm P18}) = -0.259033$. (If baryon dilution of galaxy velocities $V_g = x V_{\rm dm} + (1-x) V_b$ with $x \simeq f_d$ is also included per their Supplementary Discussion 3, the bound relaxes to $\alpha \simeq \Gamma/f_d^2 = -0.295593$, past the EdS threshold; however, $\alpha_{\rm osc}$ serves only as an EdS structural reference because [Grimm et al. 2025](#ref-grimm2025) constrain late redshifts $z \in [0.3, 0.8]$ where $\Omega_\Lambda$ raises Hubble friction.)

3. **Exact first-order $\mathcal{O}(\alpha)$ solutions for constant $y$ and finite-range Yukawa $y(k, a)$ (Eqs. 14–16 new).** Writing $b = a + \alpha b_1 + \cdots$, $d = a + \alpha d_1 + \cdots$ with equal initial conditions at $a_0$ ($b(a_0) = d(a_0) = b'(a_0) = d'(a_0) = a_0$):
   - For constant $y = \alpha$ (where the leading log term $\frac{3}{5} f_d^2 \alpha \ln(a/a_0)$ in $\delta_{m,1}/a$ matches [Archidiacono et al. 2022](#ref-archidiacono2022), Eq. 4.25, without background corrections):
     $$\frac{\Delta_1(a)}{a} = f_d\!\left[1 - 3\frac{a_0}{a} + 2\!\left(\frac{a_0}{a}\right)^{3/2}\right] \!\to f_d, \qquad \frac{\Delta_1'(a)}{a} = f_d\!\left[1 - \left(\frac{a_0}{a}\right)^{3/2}\right] \!\to f_d, \qquad \frac{\delta_{m,1}(a)}{a} = \frac{3}{5} f_d^2 \ln\frac{a}{a_0} - \frac{6}{25} f_d^2\!\left[1 - \left(\frac{a_0}{a}\right)^{5/2}\right]. \tag{13}$$
   - For finite range $y(k, a) = \alpha/[1 + (a/\xi)^2]$ with $\xi \equiv k\lambda$, substituting $d \to a$ into Eq. (7) and integrating once more gives the exact elementary closed form:
     $$\frac{\Delta_1'(a)}{a} = \frac{3 f_d}{2 a^{3/2}}\int_{a_0}^a \frac{s^{1/2}\,ds}{1 + (s/\xi)^2} = 3 f_d\!\left(\frac{\xi}{a}\right)^{3/2}\!\left[F\!\left(\sqrt{\frac{a}{\xi}}\right) - F\!\left(\sqrt{\frac{a_0}{\xi}}\right)\right], \tag{14}$$
     $$\frac{\Delta_1(a)}{a} = \frac{3 f_d}{a}\int_{a_0}^a \frac{1 - \sqrt{s/a}}{1 + (s/\xi)^2}\,ds = 3 f_d\frac{\xi}{a}\!\left[\arctan\!\frac{a}{\xi} - \arctan\!\frac{a_0}{\xi} - 2\sqrt{\frac{\xi}{a}}\!\left(F\!\left(\sqrt{\frac{a}{\xi}}\right) - F\!\left(\sqrt{\frac{a_0}{\xi}}\right)\right)\right], \tag{15}$$
     where $F(t) = \int \frac{t^2}{1+t^4}\,dt = \frac{\sqrt{2}}{8}\!\left[\ln\frac{t^2 - \sqrt{2}\,t + 1}{t^2 + \sqrt{2}\,t + 1} + 2\arctan(\sqrt{2}\,t - 1) + 2\arctan(\sqrt{2}\,t + 1)\right]$.
   - **Short-range scaling law ($\xi \ll a_0$).** Expanding $[1 + (s/\xi)^2]^{-1} \simeq \xi^2/s^2$ yields
     $$\frac{\Delta_1(a)}{a} \simeq 3 f_d \xi^2\!\left(\frac{1}{a_0 a} - \frac{2}{a^{3/2} a_0^{1/2}} + \frac{1}{a^2}\right), \qquad \frac{\Delta_1'(a)}{a} \simeq 3 f_d \xi^2\,\frac{\sqrt{a} - \sqrt{a_0}}{a^2 \sqrt{a_0}}, \tag{16}$$
     proving that short-range density bias scales as $a_0^{-1}$ and velocity bias as $a_0^{-1/2}$ — so starting at $a_0 = 0.01$ rather than $a_{\rm rec} = 1/1090$ misses an order-of-magnitude early-time imprint (`10.9×` in EdS; `15.56×` with $\Lambda$CDM+radiation, Section 5).
   - **Exact scaling degeneracy.** Because $y(k, a)$ depends on $(k, \lambda)$ solely through $\xi = k\lambda$, the entire two-parameter sweep in Eq. (1) is strictly invariant along curves of constant $k\lambda$.

**Proof.** Block determinant identity $\det(\lambda I - A) = \det\!\bigl(s I - \tfrac{3}{2}\begin{pmatrix}f_b & f_d \\ f_b & f_d(1+\alpha)\end{pmatrix}\bigr)$ gives Eq. (9); completing the square gives Eq. (10). Setting $s = -1/16$ in Eq. (9) yields the linear equation $\frac{1}{256} + \frac{3}{32}(1 + f_d\alpha) + \frac{9}{4} f_b f_d \alpha = 0$, solving directly to Eq. (12) (since $s_- < 0 < s_+$ for $\alpha < 0$, $s = -1/16$ uniquely hits $s_-$). Eqs. (13)–(16) follow by substituting $d = a$ into Eq. (7), swapping integration order for $\Delta_1(a) = \int_{a_0}^a \Delta_1'(\tilde a)\,d\tilde a/\tilde a$, and setting $t = \sqrt{s/\xi}$. $\square$

### Certified 60-digit interval enclosures (pure-stdlib `IV`, `verify.py`)

| Quantity | `solve.cpp` ($f_d = 84/100$) | Planck 2018 ($f_d = 12000/14237$) |
|---|---:|---:|
| $\min_\alpha \mathcal{D}(\alpha) = 4 f_b f_d$ | `0.537600000000000` | `0.529749129084508` |
| $\alpha_{\rm osc}(f_d)$ | `-0.256214744851108` | `-0.259032850008178` |
| Leading exact slope $\frac{3}{5} f_d^2$ | `0.423360000000000` | `0.426262151252621` |
| Naive single-fluid slope $\frac{3}{5} f_d$ | `0.504000000000000` | `0.505724520615298` |
| $\lambda_+(+0.005)$ vs $\lambda_{\rm naive}(+0.005)$ | `1.002116426730353` vs `1.002517464948094` | `1.002130901714173` vs `1.002526070190832` |
| $\lambda_+(+0.010)$ vs $\lambda_{\rm naive}(+0.010)$ | `1.004232093343278` vs `1.005029880122381` | `1.004260971965273` vs `1.005047056096058` |
| $\lambda_+(+0.070)$ vs $\lambda_{\rm naive}(+0.070)$ | `1.029553802719160` vs `1.034795703604273` | `1.029750073606159` vs `1.034913145355621` |
| $d_+/b_+(+0.005)$ | `1.004202814355547` | `1.004217153655957` |
| $d_+/b_+(+0.070)$ | `1.059331693692908` | `1.059526677332872` |
| $\lambda_+(-0.010)$ vs $\lambda_{\rm gm}(-0.010)$ | `0.995764948326189` vs `-0.004094136869722` | `0.995735783134833` vs `-0.004034056011689` |

*(Each displayed value is the midpoint of an outward-rounded interval of width $< 10^{-40}$ verified in `verify.py`.)*

### Exact finite-range Yukawa closed form vs composite 64-panel GL8 quadrature ($f_d = 0.84, a_0 = 0.01, a = 1$)

| $\xi = k\lambda$ | $\Delta_1(1)/\alpha$ (Eq. 15) | $\Delta_1'(1)/\alpha$ (Eq. 14) | Max \|CF − GL8\| |
|---:|---:|---:|---:|
| `0.0001` | `0.000002041126084` | `0.000000226794960` | `1.69e-21` |
| `0.001` | `0.000203385247957` | `0.000022629878580` | `3.05e-20` |
| `0.01` | `0.015674488181478` | `0.001932776967816` | `3.47e-18` |
| `0.1` | `0.220554943911840` | `0.062526364792463` | `1.94e-16` |
| `1.0` | `0.727195493829364` | `0.613404358940904` | `3.33e-16` |
| `10.0` | `0.815284565644556` | `0.835582742766360` | `1.11e-16` |
| `1000.0` | `0.816479880000813` | `0.839159640000265` | `2.22e-16` |

*(Cross-checked independently against 80-digit `mpmath.quad` to $\le 5.12\times 10^{-77}$ across all 7 rows; approaches the Eq. (13) plateau `0.816480` and `0.839160` as $\xi \to \infty$.)*

---

## 4. Theorem 3 — Exact Explicit Forward-Euler Error Law for `solve.cpp`

`solve.cpp` lines 117–122 advance $X = (b, d, v, u)^T$ by $n = 2000$ explicit forward-Euler steps $X_{j+1} = (I + h A(N_j)) X_j$ with $h = \ln(100)/2000 = 0.002302585092994\ldots$ from $a_0 = 0.01$ to $a = 1$.

**Statement.**
1. For constant $y = \alpha$, the discrete propagator $I + h A$ has exact eigenvalues $\mu_j = 1 + h\lambda_j(\alpha)$, where $\lambda_j(\alpha)$ are the four roots of Theorem 2.
2. In particular, at $\alpha = 0$, the growing eigenvector $(1, 1, 1, 1)^T$ has exact discrete multiplier $1 + h$, giving final amplitude $b_{2000} = 0.01(1+h)^{2000} = 0.994720213900413$ (exact **$-0.527979\%$ deficit** relative to $b(1) = 1.0$, scaling as $-h\ln(100)/2$), while the decaying mode has multiplier $1 - \frac{3}{2}h$, giving final factor $(1 - \frac{3}{2}h)^{2000} = 0.000988114388343$ (exact **$-1.189\%$ deficit** relative to $100^{-3/2} = 0.001$).
3. Although the common $+h$ growing-mode error largely cancels in the ratios $d/b - 1$ and $u/v - 1$, it leaves an $\mathcal{O}(h)$ residual discrepancy. On the most extreme replica in the 4-shard production archive (`shard 1`, $\lambda = 1.0\,\mathrm{Mpc}$, $\alpha = -0.0343976$, $k = 0.215443\,\mathrm{Mpc}^{-1}$), explicit Euler deviates from converged RK4 by $|\Delta(d/b - 1)| = 2.566\times 10^{-5}$ and $|\Delta(u/v - 1)| = 1.080\times 10^{-5}$.

**Proof.** Immediate from spectral mapping: if $A w = \lambda_j w$, then $(I + hA)w = (1 + h\lambda_j)w$, and $X_{2000} = (I+hA)^{2000} X_0$. Numerical agreement with `solve.cpp`'s $\alpha = 0$ mode matches to `< 1e-12`. $\square$

---

## 5. Theorem 4 — Fixed-Background Flat $\Lambda$CDM + Radiation Benchmark and Literature-Scale Illustrations

We replace the EdS forward-Euler kernel with a converged pure-stdlib RK4 integrator (fixed-background Eq. 1; step-halving relative error `7.502e-11` for constant coupling $a_{\rm rec} \to 1$, `3.987e-11` for split-segment late onset $z_{\rm on} = 1.0 \to 0.55$, and `5.304e-11` for the dark-energy-proportional profile, each across `n = 1200` vs `2400`) using the baseline **Planck 2018** `TT,TE,EE+lowE+lensing` flat $\Lambda$CDM parameters ([Aghanim et al. 2020](#ref-planck2018)): $h = 0.6736$, $\Omega_b h^2 = 0.02237$, $\Omega_c h^2 = 0.1200$, $T_{\rm CMB} = 2.7255\,\mathrm{K}$, $N_{\rm eff} = 3.046$, giving $\Omega_{r,0} = 9.219967\times 10^{-5}$, $\Omega_{m,0} = 0.313772$, $\Omega_{\Lambda,0} = 0.686136$, $f_b = 0.157126$, and $f_d = 0.842874$. (Note: $h = 0.6736$ and $\Omega_b h^2, \Omega_c h^2$ reproduce $\Omega_m = 0.3138$, within $0.2\sigma$ of the Table 2 marginalized mean $0.3153 \pm 0.0073$ which includes massive neutrinos $\sum m_\nu = 0.06\,\mathrm{eV}$.)

### 5.1 EdS vs $\Lambda$CDM and early-start ($a_{\rm rec} = 1/1090$) comparison ($\alpha = 0.005$, $z = 0$, fixed background)

In the table below, the flat zero-radiation $\Lambda$CDM column uses strictly flat parameters ($\Omega_{\Lambda,\mathrm{nr}} = 1 - \Omega_{m,0} = 0.686228$) and Planck 2018 $f_{d,\rm P18} = 12000/14237$. To separate the background ($\Omega_\Lambda$) effect from the $+0.342\%$ shift in $f_d$ between `solve.cpp` ($f_d = 0.84$) and Planck 2018 ($f_{d,\rm P18}/0.84 = 1.00342$), we tabulate EdS at **both** $f_d = f_{d,\rm P18}$ (equal-$f_d$ comparison) and $f_d = 0.84$ (`solve.cpp` baseline), along with the equal-$f_d$ ratios of $\Delta = d - b$ and $\delta_m = f_b b + f_d d$.

| $\lambda$ [Mpc] | $k$ [$\mathrm{Mpc}^{-1}$] | EdS ($f_d=0.84$) | EdS ($f_{d,\rm P18}$) | $\Lambda$CDM ($a_0=0.01$) | Eq.-$f_d$ $\Lambda$CDM÷EdS | $\Delta_{\Lambda\mathrm{CDM}}/\Delta_{\rm EdS}$ | $\delta_{m,\Lambda\mathrm{CDM}}/\delta_{m,\rm EdS}$ | Mixed-$f_d$ $\Lambda$CDM÷EdS$_{0.84}$ | $\Lambda$CDM+rad ($a_{\rm rec}$) | $a_{\rm rec}$÷EdS$_{\rm P18}$ (÷EdS$_{0.84}$) |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `0.1` | `0.001` | `1.021e-08` | `1.024e-08` | `1.261e-08` | **`1.2312×`** | **`0.9691×`** | **`0.7871×`** | `1.2355×` | `1.588e-07` | **`15.5048×`** (`15.5579×`) |
| `0.1` | `0.1` | `7.835e-05` | `7.862e-05` | `9.646e-05` | `1.2269×` | `0.9657×` | `0.7871×` | `1.2311×` | `1.983e-04` | `2.5218×` (`2.5304×`) |
| `1.0` | `0.1` | `1.102e-03` | `1.106e-03` | `1.295e-03` | `1.1711×` | `0.9216×` | `0.7871×` | `1.1751×` | `1.426e-03` | `1.2900×` (`1.2944×`) |
| `10.0` | `0.1` | `3.638e-03` | `3.650e-03` | `3.733e-03` | `1.0226×` | `0.8045×` | `0.7868×` | `1.0261×` | `3.864e-03` | `1.0586×` (`1.0622×`) |
| `100.0` | `0.1` | `4.079e-03` | `4.093e-03` | `4.065e-03` | `0.9930×` | `0.7812×` | `0.7867×` | `0.9964×` | `4.196e-03` | `1.0250×` (`1.0285×`) |
| `100.0` | `10.0` | `4.085e-03` | `4.099e-03` | `4.069e-03` | **`0.9926×`** | `0.7809×` | `0.7867×` | `0.9960×` | `4.200e-03` | `1.0246×` (`1.0281×`) |

**Key physical finding (corrected at equal $f_d$).** At equal $f_d = f_{d,\rm P18}$, replacing EdS with flat $\Lambda$CDM increases the late-time density bias ratio $d/b - 1 = \Delta/b$ by **`+23.12%`** (`1.2312×`; `+23.55%` when also changing $f_d$ from `0.84` to `12000/14237`, a `+0.342%` factor) for short-range ($k\lambda = 10^{-4}$) modes, while shifting the long-range ($k\lambda = 10^3$) plateau by **`-0.74%`** (`0.9926×`; `-0.40%` at mixed $f_d$). **Importantly, the relative perturbation $\Delta$ itself is *lower* in $\Lambda$CDM in both limits:** in the short-range case ($\lambda = 0.1\,\mathrm{Mpc}, k = 10^{-3}\,\mathrm{Mpc}^{-1}$), $\Delta$ is **`3.09%` lower** (`0.9691×`, with the decay factor $(a_0^2 H_0)/(a^2 H)$ falling faster to `0.5602×` its EdS value at $z = 0$ as $H \to \text{const}$), and the ratio $d/b - 1 = \Delta/b \simeq \Delta/\delta_m$ rises **only because** the total matter contrast $\delta_m$ (and $b$) is **`21.29%` lower** (`0.7871×`) in $\Lambda$CDM (`0.9691 / 0.7871 = 1.2312`). In the long-range limit, $\Delta$ (`-21.91%`) and $\delta_m$ (`-21.33%`) are both suppressed together, leaving $d/b - 1$ only `-0.74%` lower. Combined with starting at $a_{\rm rec} = 1/1090$ (Theorem 2, Eq. 16), the short-range mode shifts by **`15.50×`** relative to equal-$f_d$ EdS (`15.56×` relative to `solve.cpp`'s $f_d = 0.84$ baseline).

### 5.2 Fixed-background Eq. (1) illustrations mapped onto literature scales ($\Lambda$CDM + radiation)

> **Important scope limitation (background terms omitted).** Every row in this table integrates the **fixed-background** two-fluid perturbation system Eq. (1) without scalar-field background modifications (dark-matter mass evolution $\rho_\chi(a)$, Hubble shift $\mathcal{H}(a)$, mediator kinetic/potential energy density, or CMB recalibration). Because those background terms enter at the **same order** as the perturbation terms, **the constant-coupling rows starting from $a_{\rm rec}$ (including [Desmond & Ferreira 2026](#ref-desmond2026), [Clini et al. 2026](#ref-clini2026), [Kesden & Kamionkowski 2006](#ref-kesden2006), and the two short-range rows) are fixed-background illustrations only — they are *not* predictions of the published models or bounds.** Specifically:
> - **[Clini et al. (2026)](#ref-clini2026), `arXiv:2609.17423`, Eqs. (3)–(5)** include dark-matter mass evolution ($\rho_\chi/\rho_\chi|_{\Lambda\mathrm{CDM}} \simeq 1 - \beta f_\chi \widetilde{m}_s^2 \log(a/a_{\rm eq})$) and Hubble modification ($\mathcal{H}/\mathcal{H}|_{\Lambda\mathrm{CDM}} \simeq 1 - \frac{1}{2}\beta f_\chi^2 \widetilde{m}_s^2 \log(a/a_{\rm eq})$), obtaining a total-matter density-contrast growth coefficient **$\beta f_\chi^2$** (at $\widetilde{m}_s \simeq 1$) rather than $\frac{3}{5}\beta f_\chi^2$ (their text notes a $\sim 5\%$ power shift at $\beta = 0.005$ with other parameters fixed). Thus the **`+2.67%`** power shift in the fixed-background row below does **not** follow from their model.
> - **[Costa et al. (2026)](#ref-costa2026), `arXiv:2510.00098` (*JCAP* 06 (2026) 055)** show that for a **massless linearly coupled scalar**, the enhanced growth of the total density contrast ($d\ln\delta_{\chi b}/d\ln a \approx 1 + \beta f_\chi^2$, combining $+\frac{3}{5}\beta f_\chi^2$ enhanced clustering and $+\frac{2}{5}\beta f_\chi^2$ modified friction; $w_\varphi f_\varphi - f_{\rm ncl} = 0$) cancels at leading order in $\beta f_\chi^2$ against the faster dilution of the background dark-matter density ($\bar\rho_{\chi b} \propto a^{-3 - \beta f_\chi^2}$), leaving the growth of the **total density perturbation** $\delta\rho_{\chi b}$ (and Bardeen potential $\Phi_{\rm B}$, relevant to lensing and ISW) **unchanged at leading order** — and suppressing late-time structure once calibrated to the primary CMB.

For each illustrative parameter choice (citing values verified from the primary sources), the table reports the fixed-background Eq. (1) density bias $d/b - 1$, velocity bias $u/v - 1$, growth-rate product shift $\Delta(f\sigma_8)/(f\sigma_8) = [(f_m \delta_m)/(f_{m,0}\delta_{m,0})] - 1$, linear matter power shift $\Delta P_m / P_m = (\delta_m/\delta_{m,0})^2 - 1$, and instantaneous Eötvös parameter $\eta(k, z)$ (Eq. 4).

**Correction for the three [Grimm et al. (2025)](#ref-grimm2025) rows.** In `arXiv:2502.12843` (Euler equation Eq. 1, $V' + (1+\theta)V - (k/\mathcal{H})(1+\Gamma)\Psi = 0$; observable estimator Eq. 2), $\Gamma$ multiplies the **full** gravitational potential $\Psi$, so in our DM-only notation $\Gamma \simeq f_d \alpha$ (for $b \simeq d$, $k \gg a/\lambda$, and $V_g = V_{\rm dm}$). At Planck 2018 $f_d = 12000/14237$, the published values $\Gamma = +0.07$, $-0.21$, and forecast $+0.02$ correspond to $\alpha = \Gamma/f_d = +0.083049$, $-0.2491475$, and $+0.023728$ (rather than $+0.07, -0.21, +0.02$). Moreover, `arXiv:2502.12843` explicitly assumes the fifth force is negligible at early time (at $z_*$ in the matter era, recovering the CMB-calibrated matter power spectrum). Accordingly, the three Grimm et al. rows below are computed with split-segment RK4 using a **late step onset at $z_{\rm on} = 1.0$** ($\alpha = 0$ for $z > 1.0$, constant $\alpha = \Gamma/f_d$ for $z \le 1.0$, still in the fixed-background Eq. 1 system); sensitivity across other onset redshifts, the published dark-energy-proportional model, and the illustrative $a_{\rm rec}$ constant-coupling baseline are tabulated in Section 5.2a.†

| Benchmark case (model status) | Onset | $\alpha$ | $\lambda$ [Mpc] | $k$ [$\mathrm{Mpc}^{-1}$] | $z$ | $d/b - 1$ | $u/v - 1$ | $\Delta(f\sigma_8)/(f\sigma_8)$ | $\Delta P_m / P_m$ | $\eta(k, z)$ |
|---|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| [Desmond & Ferreira 2026](#ref-desmond2026) stat *(fixed-bg. illus.)*§ | $a_{\rm rec}$ | `+7.7e-4` | `8.0` | `0.1` | `0.0` | `+5.74e-4` | `+4.50e-4` | `+2.17e-3` | `+3.93e-3` | `+2.53e-4` |
| [Desmond & Ferreira 2026](#ref-desmond2026) sys *(fixed-bg. illus.)*§ | $a_{\rm rec}$ | `+1.7e-3` | `8.0` | `0.1` | `0.0` | `+1.27e-3` | `+9.94e-4` | `+4.79e-3` | `+8.69e-3` | `+5.59e-4` |
| [Desmond & Ferreira 2026](#ref-desmond2026) sys *(fixed-bg. illus.)*§ | $a_{\rm rec}$ | `+1.7e-3` | `100.0` | `0.1` | `0.0` | `+1.43e-3` | `+1.43e-3` | `+5.24e-3` | `+9.01e-3` | `+1.42e-3` |
| [Clini et al. 2026](#ref-clini2026) hint, $\alpha=\beta$ *(fixed-bg. illus.)*\*§ | $a_{\rm rec}$ | `+5.0e-3` | `100.0` | `0.1` | `0.0` | `+4.20e-3` | `+4.20e-3` | `+1.55e-2` | `+2.67e-2` | `+4.17e-3` |
| [Grimm et al. 2025](#ref-grimm2025) $\Gamma = +0.07$ *(fixed-bg.)*† | $z_{\rm on}=1.0$ | `+0.08305` | `100.0` | `0.1` | `0.55` | `+2.02e-3` | `+1.95e-2` | `+1.66e-2` | `+3.42e-3` | `+6.74e-2` |
| [Grimm et al. 2025](#ref-grimm2025) $\Gamma = -0.21$ *(fixed-bg.)*† | $z_{\rm on}=1.0$ | `-0.24915` | `100.0` | `0.1` | `0.55` | `-6.05e-3` | `-5.84e-2` | `-4.97e-2` | `-1.02e-2` | `-2.33e-1` |
| [Grimm et al. 2025](#ref-grimm2025) fcst $\Gamma = +0.02$ *(fixed-bg.)*† | $z_{\rm on}=1.0$ | `+0.02373` | `100.0` | `0.1` | `0.55` | `+5.77e-4` | `+5.57e-3` | `+4.75e-3` | `+9.78e-4` | `+1.97e-2` |
| [Kesden & Kamionkowski 2006](#ref-kesden2006) $10\%$ *(fixed-bg. illus.)*§ | $a_{\rm rec}$ | `+0.10` | `100.0` | `0.1` | `0.0` | `+8.49e-2` | `+8.50e-2` | `+3.56e-1` | `+6.90e-1` | `+8.11e-2` |
| Short-range $\lambda = 0.1$ *(fixed-bg. illus.)*‡§ | $a_{\rm rec}$ | `+0.07` | `0.1` | `0.2` | `0.0` | `+5.26e-3` | `+6.33e-4` | **`+9.09e-2`** | **`+1.90e-1`** | **`+2.36e-5`** |
| Short-range $\lambda = 1.0$ *(fixed-bg. illus.)*‡§ | $a_{\rm rec}$ | `+0.07` | `1.0` | `0.2` | `0.0` | `+3.09e-2` | `+1.27e-2` | `+1.69e-1` | `+3.56e-1` | `+2.28e-3` |

*\*Mapping the abstract phrasing "strength of $\beta \sim 0.5\%$ relative to gravity" to $\alpha = 0.005$ in the fixed-background Eq. (1) toy model only. Does **not** reproduce [Clini et al. (2026)](#ref-clini2026), Eqs. (3)–(5), whose background DM mass evolution and Hubble shift give a growth coefficient $\beta f_\chi^2$ rather than $\frac{3}{5}\beta f_\chi^2$ (and cf. [Costa et al. 2026](#ref-costa2026) for the leading-order cancellation in $\delta\rho_{\chi b}$).*  
*†In [Grimm et al. (2025)](#ref-grimm2025), $\eta \simeq 2\Gamma/(2+\Gamma)$ gives `+0.0676`, `-0.2346`, and `+0.0198` in the $k \gg a/\lambda$ limit; the `0.9959` Yukawa factor at $\lambda = 100\,\mathrm{Mpc}, k = 0.1\,\mathrm{Mpc}^{-1}, z = 0.55$ yields `+0.0674`, `-0.2333`, and `+0.0197`. If baryon dilution of galaxy velocities $V_g = x V_{\rm dm} + (1-x) V_b$ ($x \simeq f_d$) is also included (their Supplementary Discussion 3), $\Gamma \simeq f_d^2 \alpha$ so $\alpha = \Gamma/f_d^2 = +0.09853, -0.29559, +0.02815$.*  
*‡Fixed-background constant-coupling test from $a_{\rm rec}$; **not** implied by the [Grimm et al. (2025)](#ref-grimm2025) bound or by a self-consistent massive-mediator scalar cosmology (cf. [Costa et al. 2026](#ref-costa2026)).*  
*§**Fixed-background illustration:** omits scalar-field background DM mass evolution, Hubble shift, mediator energy density, and CMB recalibration (all of the same order as the perturbation effect).*

#### 5.2a Onset-profile sensitivity for [Grimm et al. (2025)](#ref-grimm2025) (fixed-background Eq. 1, $\lambda = 100\,\mathrm{Mpc}$, $k = 0.1\,\mathrm{Mpc}^{-1}$, $z = 0.55$, $\alpha = \Gamma/f_d$)

| Profile / onset | $\Gamma$ | $\alpha = \Gamma/f_d$ | $d/b - 1$ | $u/v - 1$ | $\Delta(f\sigma_8)/(f\sigma_8)$ | $\Delta P_m / P_m$ | $\eta(k, 0.55)$ |
|---|---:|---:|---:|---:|---:|---:|---:|
| Step $z_{\rm on} = 0.8$ (above DES `MagLim` $z_{\max} = 0.771$) | `+0.07` | `+0.08305` | `+7.16e-4` | `+1.20e-2` | `+1.01e-2` | `+1.21e-3` | `+6.74e-2` |
| Step $z_{\rm on} = 1.0$ (baseline in Sec. 5.2) | `+0.07` | `+0.08305` | `+2.02e-3` | `+1.95e-2` | `+1.66e-2` | `+3.42e-3` | `+6.74e-2` |
| Step $z_{\rm on} = 1.7$ (top LSST forecast bin) | `+0.07` | `+0.08305` | `+8.47e-3` | `+3.68e-2` | `+3.27e-2` | `+1.47e-2` | `+6.74e-2` |
| Step $z_{\rm on} = 2.0$ | `+0.07` | `+0.08305` | `+1.14e-2` | `+4.15e-2` | `+3.77e-2` | `+2.00e-2` | `+6.75e-2` |
| *Illustrative $a_{\rm rec}$ (not implied by bound)* | `+0.07` | `+0.08305` | `+7.03e-2` | `+7.06e-2` | `+2.75e-1` | `+5.16e-1` | `+6.80e-2` |
| Step $z_{\rm on} = 0.8$ | `-0.21` | `-0.24915` | `-2.15e-3` | `-3.59e-2` | `-3.04e-2` | `-3.62e-3` | `-2.33e-1` |
| Step $z_{\rm on} = 1.0$ (baseline in Sec. 5.2) | `-0.21` | `-0.24915` | `-6.05e-3` | `-5.84e-2` | `-4.97e-2` | `-1.02e-2` | `-2.33e-1` |
| Step $z_{\rm on} = 1.7$ | `-0.21` | `-0.24915` | `-2.52e-2` | `-1.09e-1` | `-9.67e-2` | `-4.32e-2` | `-2.32e-1` |
| Step $z_{\rm on} = 2.0$ | `-0.21` | `-0.24915` | `-3.38e-2` | `-1.23e-1` | `-1.11e-1` | `-5.83e-2` | `-2.32e-1` |
| *Illustrative $a_{\rm rec}$ (not implied by bound)* | `-0.21` | `-0.24915` | `-2.01e-1` | `-2.02e-1` | `-5.27e-1` | `-7.19e-1` | `-2.24e-1` |
| Step $z_{\rm on} = 0.8$ | `+0.02` | `+0.02373` | `+2.05e-4` | `+3.42e-3` | `+2.89e-3` | `+3.45e-4` | `+1.97e-2` |
| Step $z_{\rm on} = 1.0$ (baseline in Sec. 5.2) | `+0.02` | `+0.02373` | `+5.77e-4` | `+5.57e-3` | `+4.75e-3` | `+9.78e-4` | `+1.97e-2` |
| Step $z_{\rm on} = 1.7$ | `+0.02` | `+0.02373` | `+2.42e-3` | `+1.05e-2` | `+9.32e-3` | `+4.19e-3` | `+1.97e-2` |
| Step $z_{\rm on} = 2.0$ | `+0.02` | `+0.02373` | `+3.24e-3` | `+1.18e-2` | `+1.07e-2` | `+5.69e-3` | `+1.97e-2` |
| *Illustrative $a_{\rm rec}$ (not implied by bound)* | `+0.02` | `+0.02373` | `+1.99e-2` | `+2.00e-2` | `+7.22e-2` | `+1.27e-1` | `+1.98e-2` |
| DE-prop $\Gamma_0 = +0.10$ ($\Gamma(0.55) = +0.0539$) | $\propto \Omega_\Lambda$ | $\alpha_0 = +0.11864$ | `+5.15e-3` | `+1.97e-2` | `+1.83e-2` | `+9.54e-3` | `+5.23e-2` |
| DE-prop $\Gamma_0 = -0.34$ ($\Gamma(0.55) = -0.1833$) | $\propto \Omega_\Lambda$ | $\alpha_0 = -0.40338$ | `-1.74e-2` | `-6.66e-2` | `-6.14e-2` | `-3.18e-2` | `-2.00e-1` |

*(For the dark-energy-proportional rows, $\Gamma(z) = \Gamma_0\,\Omega_\Lambda(z)/\Omega_{\Lambda,0}$ uses the published $68\%$ endpoints of $\Gamma_0 = -0.12 \pm 0.22$ in `arXiv:2502.12843`, Section 2.1.)*

The contrast is stark: activating $\alpha = +0.08305$ at $z_{\rm on} = 1.0$ instead of $a_{\rm rec}$ reduces $\Delta P_m/P_m$ at $z = 0.55$ from `+51.6%` to `+0.34%` (a **`151×`** reduction), confirming that early-time activation drove nearly all of the large growth/power shifts shown in the initial version of Section 5.2.

**Growth-memory fixed-background illustration.** In the fixed-background Eq. (1) system with a mediator of constant physical range $\lambda = 0.1\,\mathrm{Mpc}$ ($m_\phi \simeq 10\,\mathrm{Mpc}^{-1}$), the **comoving** range at recombination is $\lambda/a_{\rm rec} = 109\,\mathrm{Mpc}$, so a linear mode $k = 0.2\,\mathrm{Mpc}^{-1}$ satisfies $k_{\rm phys} = k/a_{\rm rec} = 218\,\mathrm{Mpc}^{-1} \gg m_\phi$ and $k_{\rm phys} \gg H(a_{\rm rec})/c \simeq 5.2\,\mathrm{Mpc}^{-1}$. Consequently, in this toy calculation without background terms or screening, even though the present-day instantaneous Eötvös parameter is suppressed to $\eta(z=0) = 2.36\times 10^{-5}$, the integrated linear matter power contrast retains **`+18.98%`** — an **`8,038×`** ratio over $\eta(z=0)$. **This is a fixed-background illustration only:** it assumes constant physical mass $m_\phi$ active from $a_{\rm rec}$ with no screening, no dark-matter mass evolution, and no mediator energy density (for massive scalar mediators oscillating in the matter era, [Costa et al. 2026](#ref-costa2026) show that their nonclustering energy density suppresses structure growth instead).

### 5.3 Compton-dragged ($\alpha = 0$) relaxation in Planck 2018 $\Lambda$CDM + radiation

Starting from $b(a_{\rm rec}) = b'(a_{\rm rec}) = 0$, $d(a_{\rm rec}) = d'(a_{\rm rec}) = a_{\rm rec}$ (an upper bound on residual post-recombination baryon lag before accounting for $k$-dependent pre-recombination acoustic oscillations; cf. [Eisenstein & Hu 1998](#ref-eisenstein1998)):

| Redshift $z$ | $d/b - 1$ | $u/v - 1$ | $(u/v - 1)/(d/b - 1)$ |
|---:|---:|---:|---:|
| `99.0` | `+0.400173` | `+0.043408` | `0.10847` |
| `0.55` | `+0.006443` | `+0.0000916` | `0.01422` |
| `0.0` | `+0.004845` | `+0.0000575` | **`0.01187`** |

Note that at $z = 0$ this pure tight-coupling lag mimics the *magnitude* of $d/b - 1$ in the fixed-background Eq. (1) illustration at $\alpha = 0.005$ (`+0.00420`), yet differs by **`84×`** in $(u/v - 1)/(d/b - 1)$ (`0.01187` vs `1.0015`).

---

## 6. Complete Forensic Audit of `solve.cpp` (`force()`) and All 4 Production Shards

### 6.1 Archive summary (`data/results_0.json.gz`–`data/results_3.json.gz`)

All 4 shards pass lossless checksum verification (`manifest.json`), contain `1,024` replicas × `25` $k$-modes (`k = 0.001 * 10^(i/6)` for `i = 0..24`), have strictly monotonic seeds `48*10^9 + shard*10^6 + i`, zero `NaN`/`Inf` values, exact `0, 0` output on all `32` zero-amplitude controls per shard (`128` total), and exact sign agreement `sign(d/b - 1) == sign(u/v - 1) == sign(amp)` across all `99,200` nonzero mode rows. Compiled C++17 replay matches all `102,400 / 102,400` rows with `zero_bad = 0`, `max_abs = 9.130e-08`, and `max_rel = 4.510e-05` (dominated by 6-significant-digit serialization and cancellation in `d/b - 1`).

| Shard | $\lambda$ [Mpc] | Replicas | Zero ctrl | Neg. $\alpha$ | Mean $\alpha$ | Std $\alpha$ | Range of $\alpha$ | Extreme $d/b - 1$ | Extreme $u/v - 1$ | Raw / `.gz` bytes |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `0` | `0.1` | `1024` | `32` | `469` | `+4.25e-4` | `9.86e-3` | `[-0.0333159, +0.0295583]` | `-0.0241577` | `-0.0203975` | `938,547` / `267,472` |
| `1` | `1.0` | `1024` | `32` | `485` | `+1.04e-4` | `9.66e-3` | `[-0.0343976, +0.0289602]` | `-0.0279015` | `-0.0286155` | `924,781` / `262,529` |
| `2` | `10.0` | `1024` | `32` | `493` | `+4.37e-4` | `9.57e-3` | `[-0.0310148, +0.0337801]` | `+0.0277066` | `+0.0284649` | `912,054` / `251,309` |
| `3` | `100.0` | `1024` | `32` | `495` | `+2.38e-4` | `9.86e-3` | `[-0.0287617, +0.0337528]` | `+0.0276846` | `+0.0284431` | `901,152` / `222,268` |
| **Total** | — | **`4096`** | **`128`** | **`1942/3968` (`48.94%`)** | — | — | — | — | — | **`3,676,534` / `1,003,578`** |

### 6.2 Eight concrete defects and modeling limitations in `solve.cpp` (`force()`, lines 113–127)

1. **First-order explicit forward-Euler integrator** (line 122: `b+=v*h; d+=u*h; u+=du*h; v+=dv*h;` evaluated at left endpoint $a_j = 0.01 e^{jh}$, $j = 0\ldots 1999$): exact $-0.527979\%$ growing-mode amplitude deficit and $-1.189\%$ decaying-mode deficit at $\alpha = 0$ (Theorem 3), plus up to `2.57e-5` absolute error in $d/b - 1$ on shard 1.
2. **Unstated Gaussian mediator sign** (line 114: `amp = idx%32 ? .01*gauss() : 0`): `48.94%` of nonzero replicas have $\alpha < 0$, which cannot arise from a standard attractive spin-0 scalar ($\alpha = 2\beta_d^2 \ge 0$) and instead corresponds to a repulsive spin-1 vector mediator; the code neither documents nor separates the two physical mediator classes.
3. **Einstein–de Sitter background ($\Omega_m \equiv 1, \Omega_\Lambda = \Omega_r = 0$)** (line 121): omits dark energy and radiation. At equal $f_d = 12000/14237$, flat $\Lambda$CDM yields a short-range ($k\lambda = 10^{-4}$) $d/b - 1$ that is **`+23.12%` higher** (`-0.74%` in the long-range limit; `+23.55%` and `-0.40%` when also shifting $f_d$ from `0.84` to `12000/14237`), solely because $\delta_m$ is `21.29%` lower in $\Lambda$CDM while $\Delta$ itself is `3.09%` lower (Section 5.1).
4. **Equal adiabatic initial conditions at $a = 0.01$** (line 116: `b=d=v=u=0.01`): skips the post-recombination era $a_{\rm rec} \simeq 1/1090 \to 0.01$ (missing a `10.9×` EdS / `15.50×` equal-$f_d$ $\Lambda$CDM+radiation / `15.56×` vs `solve.cpp` boost in the small-$k\lambda$ tail, Eq. 16) and omits finite post-recombination baryon lag (Theorem 1, Eq. 8) and the supersonic relative velocity $v_{\rm bc}$ ([Tseliakhovich & Hirata 2010](#ref-tseliakhovich2010)).
5. **Exact $k\lambda$ scaling degeneracy (`43/100` distinct modes)** (line 120): omitting baryon pressure / Jeans scale $k_J(a)$ and the baryon sound horizon collapses all `100` `(range_Mpc, k)` pairs across the 4 shards onto only `43` equivalence classes $k\lambda = 10^{-4 + m/6}$ ($m = 0,\ldots,42$), matching to `0.0e+00` machine precision.
6. **Linear extrapolation beyond $k_{\rm NL}(z=0) \sim 0.2\,\mathrm{Mpc}^{-1}$** (line 116): sweeps up to $k = 10\,\mathrm{Mpc}^{-1}$, deeply inside the nonlinear halo regime where linear perturbation theory fails — and where the $\lambda = 0.1, 1.0\,\mathrm{Mpc}$ Yukawa kernels turn on at $z = 0$.
7. **Missing screening, conformal mass-evolution friction, and relativistic gauge terms**: omits chameleon/symmetron/Vainshtein environmental screening (critical for reconciling [Desmond & Ferreira 2026](#ref-desmond2026) with [Clini et al. 2026](#ref-clini2026)), the scalar-tensor background modification $\bar\rho_d \propto a^{-3} e^{\beta_d\phi/M_{\rm Pl}}$ and friction shift $-\beta_d \phi' u$ ([Amendola 2000](#ref-amendola2000); [Archidiacono et al. 2022](#ref-archidiacono2022), whose Eq. 4.24 shows background modifications boost the constant-coupling linear density-contrast growth slope by $5/3$ over Eq. 4.25; [Clini et al. 2026](#ref-clini2026), Eqs. 3–5; [Costa et al. 2026](#ref-costa2026), `arXiv:2510.00098`, showing leading-order cancellation in the total density perturbation $\delta\rho_{\chi b}$ and CMB-calibrated growth suppression), and metric/gravitational-redshift projections needed for cosmological Euler tests ([Creminelli et al. 2014](#ref-creminelli2014); [Grimm et al. 2025](#ref-grimm2025)).
8. **Output precision and metadata omissions** (lines 114, 125): unlike `arr()`, `force()` does not set `setprecision(10)`, truncating all shard outputs to 6 significant digits; $H_0$ ($h$), $f_b$, $f_d$, $\Omega_m$, and observable projections ($f\sigma_8$, $\Delta P_m/P_m$, $\eta(k, z)$) are omitted from the JSON schema.

---

## 7. Open-Problem Boundary and Caveats

`PC-000048` remains **open**. Resolving it requires empirical constraints from real data (galaxy warps, tidal streams, weak lensing / Weyl-potential vs peculiar-velocity Euler tests, CMB + BAO + full-shape EFTofLSS likelihoods, Ly-$\alpha$, and 21-cm probes) accounting for: (i) nonlinear structure and environmental screening (e.g., [Kesden 2009](#ref-kesden2009); [Desmond et al. 2018](#ref-desmond2018); [Bottaro et al. 2024](#ref-bottaro2024)); (ii) full Boltzmann + baryon acoustic / Silk-damping initial transfer functions ([Eisenstein & Hu 1998](#ref-eisenstein1998)) rather than the pure `b(a_rec) = 0` upper bound; (iii) DM-induced visible-sector WEP loops ([Carroll et al. 2009](#ref-carroll2009)) and conformal two-coupling scalar-tensor backgrounds ([Mohapi, Hees & Larena 2016](#ref-mohapi2016)); and (iv) baryonic confounding systematics in galactic dynamics.

---

## 8. Verified References

Every reference below was verified directly via the arXiv API, Crossref API, or primary journal records.

1. <a id="ref-mohapi2016"></a>N. Mohapi, A. Hees, and J. Larena, *Test of the Equivalence Principle in the Dark sector on galactic scales*, *JCAP* **03** (2016) 032, [`doi:10.1088/1475-7516/2016/03/032`](https://doi.org/10.1088/1475-7516/2016/03/032), [`arXiv:1510.06198`](https://arxiv.org/abs/1510.06198).
2. <a id="ref-kesden2006"></a>M. Kesden and M. Kamionkowski, *Galilean Equivalence for Galactic Dark Matter*, *Phys. Rev. Lett.* **97**, 131303 (2006), [`doi:10.1103/PhysRevLett.97.131303`](https://doi.org/10.1103/PhysRevLett.97.131303), [`arXiv:astro-ph/0606566`](https://arxiv.org/abs/astro-ph/0606566).
3. <a id="ref-kesden2009"></a>M. Kesden, *Are symmetric tidal streams possible with long-range dark-matter forces?*, *Phys. Rev. D* **80**, 083530 (2009), [`doi:10.1103/PhysRevD.80.083530`](https://doi.org/10.1103/PhysRevD.80.083530), [`arXiv:0903.4458`](https://arxiv.org/abs/0903.4458).
4. <a id="ref-carroll2009"></a>S. M. Carroll, S. Mantry, M. J. Ramsey-Musolf, and C. W. Stubbs, *Dark-Matter-Induced Violation of the Weak Equivalence Principle*, *Phys. Rev. Lett.* **103**, 011301 (2009), [`doi:10.1103/PhysRevLett.103.011301`](https://doi.org/10.1103/PhysRevLett.103.011301), [`arXiv:0807.4363`](https://arxiv.org/abs/0807.4363).
5. <a id="ref-grimm2025"></a>N. Grimm, C. Bonvin, and I. Tutusaus, *Comparing the motion of dark matter and standard model particles on cosmological scales*, *Nature Commun.* **16**, 9399 (2025), [`doi:10.1038/s41467-025-65100-8`](https://doi.org/10.1038/s41467-025-65100-8), [`arXiv:2502.12843`](https://arxiv.org/abs/2502.12843).
6. <a id="ref-clini2026"></a>A. Clini, P. Zhang, E. Castorina, and M. Archidiacono, *The Equivalence Principle in the Dark Sector in light of DESI*, [`arXiv:2609.17423`](https://arxiv.org/abs/2609.17423) (2026).
7. <a id="ref-desmond2026"></a>H. Desmond and P. G. Ferreira, *Galactic warps constrain equivalence-principle violation in the dark sector*, [`arXiv:2610.24618`](https://arxiv.org/abs/2610.24618) (2026).
8. <a id="ref-desmond2018"></a>H. Desmond, P. G. Ferreira, G. Lavaux, and J. Jasche, *Fifth force constraints from galaxy warps*, *Phys. Rev. D* **98**, 083010 (2018), [`doi:10.1103/PhysRevD.98.083010`](https://doi.org/10.1103/PhysRevD.98.083010), [`arXiv:1807.11742`](https://arxiv.org/abs/1807.11742).
9. <a id="ref-archidiacono2022"></a>M. Archidiacono, E. Castorina, D. Redigolo, and E. Salvioni, *Unveiling dark fifth forces with linear cosmology*, *JCAP* **10** (2022) 074, [`doi:10.1088/1475-7516/2022/10/074`](https://doi.org/10.1088/1475-7516/2022/10/074), [`arXiv:2204.08484`](https://arxiv.org/abs/2204.08484).
10. <a id="ref-bottaro2024"></a>S. Bottaro, E. Castorina, M. Costa, D. Redigolo, and E. Salvioni, *Unveiling Dark Forces with Measurements of the Large Scale Structure of the Universe*, *Phys. Rev. Lett.* **132**, 201002 (2024), [`doi:10.1103/PhysRevLett.132.201002`](https://doi.org/10.1103/PhysRevLett.132.201002), [`arXiv:2309.11496`](https://arxiv.org/abs/2309.11496).
11. <a id="ref-amendola2000"></a>L. Amendola, *Coupled quintessence*, *Phys. Rev. D* **62**, 043511 (2000), [`doi:10.1103/PhysRevD.62.043511`](https://doi.org/10.1103/PhysRevD.62.043511), [`arXiv:astro-ph/9908023`](https://arxiv.org/abs/astro-ph/9908023).
12. <a id="ref-tseliakhovich2010"></a>D. Tseliakhovich and C. Hirata, *Relative velocity of dark matter and baryonic fluids and the formation of the first structures*, *Phys. Rev. D* **82**, 083520 (2010), [`doi:10.1103/PhysRevD.82.083520`](https://doi.org/10.1103/PhysRevD.82.083520), [`arXiv:1005.2416`](https://arxiv.org/abs/1005.2416).
13. <a id="ref-eisenstein1998"></a>D. J. Eisenstein and W. Hu, *Baryonic Features in the Matter Transfer Function*, *ApJ* **496**, 605–614 (1998), [`doi:10.1086/305424`](https://doi.org/10.1086/305424), [`arXiv:astro-ph/9709112`](https://arxiv.org/abs/astro-ph/9709112).
14. <a id="ref-planck2018"></a>Planck Collaboration (N. Aghanim et al.), *Planck 2018 results. VI. Cosmological parameters*, *A&A* **641**, A6 (2020), [`doi:10.1051/0004-6361/201833910`](https://doi.org/10.1051/0004-6361/201833910), [`arXiv:1807.06209`](https://arxiv.org/abs/1807.06209).
15. <a id="ref-creminelli2014"></a>P. Creminelli, J. Gleyzes, L. Hui, M. Simonović, and F. Vernizzi, *Single-Field Consistency Relations of Large Scale Structure. Part III: Test of the Equivalence Principle*, *JCAP* **06** (2014) 009, [`doi:10.1088/1475-7516/2014/06/009`](https://doi.org/10.1088/1475-7516/2014/06/009), [`arXiv:1312.6074`](https://arxiv.org/abs/1312.6074).
16. <a id="ref-costa2026"></a>M. Costa, C. Creque-Sarbinowski, O. Simon, and Z. J. Weiner, *Dark forces suppress structure growth*, *JCAP* **06** (2026) 055, [`doi:10.1088/1475-7516/2026/06/055`](https://doi.org/10.1088/1475-7516/2026/06/055), [`arXiv:2510.00098`](https://arxiv.org/abs/2510.00098).
