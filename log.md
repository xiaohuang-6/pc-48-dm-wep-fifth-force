# Work Log — PC-000048 (`PC-48`)

1. **Duplicate check on `OpenRSI-Foundation/physics-commons`.**
   Queried GitHub Issues API across all states (`open` and `closed`) for `"[PC-48]" in:title`, `"PC-000048"`, and `"dark matter and ordinary matter" in:title`.
   - `"PC-000048"`: `0` matches.
   - `"dark matter and ordinary matter" in:title`: `0` matches.
   - `"[PC-48]" in:title`: `5` unrelated matches (`#4916`, `#6118`, `#5325`, `#2068`, `#3486`) that contain the substring `48` (e.g., `weight-48`, `48 runs`) in other problem IDs. Zero duplicate submissions exist for `PC-48`.

2. **Archive inspection and forensic audit of `solve.cpp` (`force()`).**
   - Inspected `problem.json` (`PC-000048`, `type: numerical_bound`, `status: open`, `tier: research_frontier`), `README.md`, `solve.cpp` (`7,183` B, `force()` lines 113–127), and all 4 production shards (`results_0.json`–`results_3.json`, `4,096` replicas total, `102,400` mode rows).
   - Losslessly compressed all 4 shards with deterministic GNU `gzip -9 -n` (`3,676,534` B raw -> `1,003,578` B compressed) and recorded exact byte sizes and SHA-256 hashes in `data/manifest.json`.
   - Verified `solve.cpp` against all `102,400` shard mode rows via compiled C++17 replay (`zero_bad = 0`, `max_abs = 9.130e-08`, `max_rel = 4.510e-05`, consistent with `ostringstream` default 6-significant-digit truncation in `force()` and cancellation near `d/b - 1`).
   - Cataloged 8 concrete bugs and modeling limitations (explicit forward-Euler amplitude deficit, unstated Gaussian sign mixing attractive scalar and repulsive vector forces, Einstein–de Sitter background omitting $\Omega_\Lambda$ and $\Omega_r$, equal adiabatic initial conditions at $a=0.01$ omitting recombination-era Compton drag and early Yukawa integration, missing baryon Jeans/BAO scales leaving an exact `43/100` $k\lambda$ degeneracy, linear extrapolation to $k=10\,\mathrm{Mpc}^{-1}$ past $k_{\rm NL}(z=0)\sim 0.2\,\mathrm{Mpc}^{-1}$, omission of screening and conformal mass-evolution friction, and 6-significant-digit output truncation / missing $H_0$ metadata / missing observable projections).

3. **Primary-source citation verification.**
   - Retrieved full arXiv API metadata and abstracts for all arXiv sources listed in `problem.json` (`1510.06198v3`, `astro-ph/0606566v2`, `2609.17423v1`, `2610.24618v1`) plus `2502.12843v2`, `2204.08484v4`, `1807.11742v2`, and `0903.4458v2`.
   - Verified DOIs, titles, authors, years, and journal venues via Crossref API for all 10 published journal references (`10.1103/PhysRevLett.103.011301`, `10.1103/PhysRevLett.132.201002`, `10.1103/PhysRevD.82.083520`, `10.1086/305424`, `10.1051/0004-6361/201833910`, `10.1103/PhysRevD.62.043511`, `10.1088/1475-7516/2022/10/074`, `10.1088/1475-7516/2016/03/032`, `10.1103/PhysRevLett.97.131303`, `10.1038/s41467-025-65100-8`).
   - Verified Planck 2018 `TT,TE,EE+lowE+lensing` Table 2 baseline parameters ($\Omega_b h^2 = 0.02237$, $\Omega_c h^2 = 0.1200$, $H_0 = 67.36\,\mathrm{km\,s^{-1}\,Mpc^{-1}}$, $\Omega_m = 0.3153$, $\sigma_8 = 0.8111$) and `arXiv:2309.11496` (`Phys. Rev. Lett. 132, 201002 (2024)`) abstract scope via web search after arXiv API rate-limiting (HTTP 429). Rejected unrelated IDs returned during exploratory checks.

4. **Analytical derivations and multi-engine cross-checks.**
   - Derived Theorems 1–4 symbolically using `sympy` (catching an intermediate factor-of-$f_d$ error in the $\delta_m''$ source equation and an intermediate factor-of-2 error in the small-$k\lambda$ velocity-bias asymptotic coefficient via automated symbolic verification).
   - Cross-checked the exact constant-$y$ EdS eigenmodes, repulsive oscillation threshold $\alpha_{\rm osc} = -25/[24 f_d(25 - 24 f_d)]$, and finite-range Yukawa EdS elementary closed form using 80-digit `python-flint` `arb` intervals and 80-digit `mpmath.quad` (closed-form vs quadrature residual $\le 5.12\times 10^{-77}$ across $k\lambda \in [10^{-4}, 10^3]$).
   - Discovered and fixed a Python `decimal.Decimal.sqrt()` rounding quirk during verifier design (it ignores `ROUND_FLOOR`/`ROUND_CEILING`); replaced with exact arbitrary-precision integer `math.isqrt` outward-rounded 60-digit interval arithmetic (`IV` in `verify.py`).
   - Discovered three substantive physical insights directly from the corrected equations:
     - Adding $\Lambda$CDM **enhances** (not suppresses) late-time $d/b - 1$ by $+23.54\%$ for short-range ($k\lambda = 10^{-4}$) modes while reducing the long-range ($k\lambda = 10^3$) limit by only $-0.40\%$.
     - Starting integration at $a_{\rm rec} = 1/1090$ instead of $a_0 = 0.01$ amplifies the small-$k\lambda$ density bias by $15.56\times$ (at $\lambda = 0.1\,\mathrm{Mpc}, k = 10^{-3}\,\mathrm{Mpc}^{-1}$) and produces a $\sim 8,038\times$ growth-memory ratio $|\Delta P_m/P_m|/|\eta(z=0)|$ for constant physical mediator mass at $\lambda = 0.1\,\mathrm{Mpc}, k = 0.2\,\mathrm{Mpc}^{-1}$.
     - The velocity-to-density bias ratio $(u/v - 1)/(d/b - 1)$ at $z=0$ cleanly separates decaying post-recombination baryon-lag transients ($0.01187$ in the pure tight-coupling limit) from persistent long-range dark-sector fifth forces ($1.001$).

5. **Standalone verification and hygiene.**
   - Built pure-stdlib `verify.py` + `verify.sh` (`PYTHONDONTWRITEBYTECODE=1`), verified byte-identical output across two consecutive runs (`check_output.txt`), `8/8` tamper tests rejected, zero `.pyc`/`__pycache__` files, and zero private paths or credentials in plain or decompressed `.gz` files.
   - Generated `candidate.json` directly from the verified computations.
