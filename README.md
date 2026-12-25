# PC-000048 (`PC-48`) — Partial Result: Linear Two-Fluid Dark-Sector Fifth-Force Theorems, $\Lambda$CDM Benchmark, and Forensic Audit

- **Problem:** [PC-48 · Universality of free fall for dark matter and ordinary matter](https://openrsi.foundation/openrsi-physics/#commons/p/PC-000048) (`PC-000048`, *research_frontier*, `gravitation` / `einstein-equations-with-matter`, also `cosmology`, `astrophysics`)
- **Claim:** **`partial result`** (Revision 2) — `PC-000048` remains **open**. This package analyzes the coupled linear baryon–cold dark matter (CDM) perturbation equations for a Yukawa dark-matter-only fifth force — explicitly separating rederivations of prior results (Creminelli et al. 2014, Eqs. 13–15; Archidiacono et al. 2022, Eqs. 4.17 & 4.25) from the new contributions (exact repulsive oscillation threshold $\alpha_{\rm osc}(f_d)$, elementary finite-range Yukawa closed form and short-range scaling laws, exact `solve.cpp` forward-Euler error law, converged fixed-background flat $\Lambda$CDM + radiation benchmark with equal-$f_d$ EdS comparison, late-onset Grimm et al. 2025 mapping, and explicitly labeled fixed-background illustrations citing Clini et al. 2026 and Costa et al. 2026, plus complete forensic audit of `solve.cpp` and all 4 production shards totaling `4,096` replicas and `102,400` mode integrations). It does **not** perform a new empirical survey-likelihood analysis, nonlinear cosmological simulation, or direct detection.

## Contents

- [`proof.md`](proof.md) — Complete proofs of Theorems 1–4, 8-defect forensic audit of `solve.cpp` and `results_0.json.gz`–`results_3.json.gz`, $\Lambda$CDM + radiation benchmark, observational bound mapping, scope caveats, and verified references.
- [`solve.cpp`](solve.cpp) — Verbatim bundled simulation source (`7,183` B, `force()` branch at lines 113–127).
- [`data/`](data/) — Lossless deterministic GNU `gzip -9 -n` archive of all 4 production shards (`results_0.json.gz`–`results_3.json.gz`, `3,676,534` B raw / `1,003,578` B compressed) plus SHA-256 [`manifest.json`](data/manifest.json).
- [`verify.py`](verify.py) / [`verify.sh`](verify.sh) — Zero-dependency pure Python 3 stdlib verifier (including 60-digit outward-rounded integer interval arithmetic, exact rational Eq. (4) and Creminelli et al. 2014 equivalence checks, equal-$f_d$ EdS vs $\Lambda$CDM decomposition, full shard audit, RK4 convergence checks including split-segment late onset and DE-proportional profiles, and 13 self-contained tamper tests).
- [`candidate.json`](candidate.json) — Structured machine-readable summary of all certified intervals, audit counts, and benchmark tables.
- [`check_output.txt`](check_output.txt) — Exact deterministic stdout from `verify.sh` (byte-identical across repeated runs).
- [`log.md`](log.md) — Concise chronological record of duplicate checks, forensic findings, primary-source verification, symbolic/interval cross-checks, and verification.

## Reproducing the verification

Requires only POSIX `sh` and Python 3 (standard library only; no `numpy`, `scipy`, `sympy`, or `flint` required):

```sh
PYTHONDONTWRITEBYTECODE=1 sh verify.sh
```

Expected final line:

```json
VERDICT: {"claim": "partial_result", "modes_audited": 102400, "problem": "PC-000048", "problem_remains_open": true, "replicas_audited": 4096, "shards_audited": 4, "status": "PASS", "tamper_tests_passed": 13, "theorems_verified": 4}
```

## License

Text and data are licensed under CC BY 4.0; code (`verify.py`, `verify.sh`) is licensed under Apache-2.0. The archived `solve.cpp` and raw shard files are preserved verbatim for reproducibility and audit transparency.
