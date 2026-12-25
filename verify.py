#!/usr/bin/env python3
"""Standalone pure-stdlib verifier for PC-000048 (PC-48) partial result.

Verifies:
  1. SHA-256 manifest of solve.cpp and all 4 deterministic gzip -9 -n shards.
  2. Full forensic audit of 4,096 replicas (102,400 modes), Euler reproduction,
     sign/control checks, and exact k*range_Mpc 43/100 degeneracy.
  3. Theorem 1: exact Eq. (4) Eotvos algebraic identity, exact (delta_m, Delta)
     matrix similarity, Liouville-Wronskian conservation law, alpha=0
     Compton-drag relaxation, and velocity/density bias discriminant.
  4. Theorem 2: exact EdS constant-y quartic factorization (and exact
     equivalence to Creminelli et al. 2014 Eq. 14), strict discriminant lower
     bound, coupled vs naive growing exponent, repulsive oscillation threshold
     alpha_osc (with corrected Grimm+25 alpha = Gamma/f_d comparison), exact
     O(alpha) closed-form constant-y and finite-range Yukawa integrals (via
     60-digit pure-stdlib outward-rounded integer interval arithmetic
     cross-checked against composite Gauss-Legendre).
  5. Theorem 3: exact discrete explicit-Euler eigenvalue and amplitude-loss law
     for solve.cpp, plus worst-case ODE error audit.
  6. Theorem 4: flat LCDM+radiation (Planck 2018) fixed-background RK4 benchmark
     with step-halving convergence checks (including split-segment late-onset
     and DE-proportional profiles for Grimm+25), equal-f_d EdS vs LCDM
     decomposition (Delta and delta_m), early-start amplification,
     fixed-background growth-memory illustration, and labeled observational
     benchmark table.
  7. Thirteen self-contained tamper tests.
"""

from __future__ import annotations

import fractions
import gzip
import hashlib
import json
import math
import os
import statistics
import sys

ROOT = os.path.dirname(os.path.abspath(__file__))
Frac = fractions.Fraction

# ---------------------------------------------------------------------------
# Pure-stdlib outward-rounded fixed-point interval arithmetic (S = 10**60)
# ---------------------------------------------------------------------------
PREC = 60
SCALE = 10 ** PREC


def _cdiv(a: int, b: int) -> int:
    if b < 0:
        a, b = -a, -b
    return -((-a) // b)


class IV:
    """Rigorous outward-rounded interval [lo / SCALE, hi / SCALE]."""

    __slots__ = ("lo", "hi")

    def __init__(self, lo: int, hi: int) -> None:
        if lo > hi:
            raise AssertionError(f"Invalid interval: lo={lo} > hi={hi}")
        self.lo = lo
        self.hi = hi

    @classmethod
    def from_int(cls, n: int) -> "IV":
        v = n * SCALE
        return cls(v, v)

    @classmethod
    def from_frac(cls, p: int, q: int = 1) -> "IV":
        if q < 0:
            p, q = -p, -q
        lo = (p * SCALE) // q
        hi = _cdiv(p * SCALE, q)
        return cls(lo, hi)

    def __add__(self, o: "IV") -> "IV":
        return IV(self.lo + o.lo, self.hi + o.hi)

    def __sub__(self, o: "IV") -> "IV":
        return IV(self.lo - o.hi, self.hi - o.lo)

    def __neg__(self) -> "IV":
        return IV(-self.hi, -self.lo)

    def __mul__(self, o: "IV") -> "IV":
        prods = (self.lo * o.lo, self.lo * o.hi, self.hi * o.lo, self.hi * o.hi)
        return IV(min(prods) // SCALE, max(_cdiv(p, SCALE) for p in prods))

    def __truediv__(self, o: "IV") -> "IV":
        if o.lo <= 0 <= o.hi:
            raise ZeroDivisionError("Interval division straddles zero")
        q_lo = []
        q_hi = []
        for a in (self.lo, self.hi):
            for b in (o.lo, o.hi):
                num = a * SCALE
                if b > 0:
                    q_lo.append(num // b)
                    q_hi.append(_cdiv(num, b))
                else:
                    q_lo.append((-num) // (-b))
                    q_hi.append(_cdiv(-num, -b))
        return IV(min(q_lo), max(q_hi))

    def pow_int(self, n: int) -> "IV":
        if n == 0:
            return IV.from_int(1)
        if n < 0:
            return IV.from_int(1) / self.pow_int(-n)
        res = IV.from_int(1)
        base = self
        k = n
        while k > 0:
            if k & 1:
                res = res * base
            k >>= 1
            if k:
                base = base * base
        return res

    def sqrt(self) -> "IV":
        if self.lo < 0:
            raise ValueError("sqrt of negative interval")
        lo = math.isqrt(self.lo * SCALE)
        hi_s = math.isqrt(self.hi * SCALE)
        hi = hi_s if hi_s * hi_s == self.hi * SCALE else hi_s + 1
        return IV(lo, hi)

    def mid_float(self) -> float:
        return ((self.lo + self.hi) // 2) / float(SCALE)

    def fmt(self, digits: int = 16) -> str:
        """Decimal midpoint rounded for display, verified enclosed."""
        mid = (self.lo + self.hi) // 2
        neg = mid < 0
        val = -mid if neg else mid
        whole = val // SCALE
        frac = val % SCALE
        s = f"{whole}.{frac:0{PREC}d}"
        # Round to requested decimal digits (strictly truncating/rounding safely)
        if digits < PREC:
            s = s[: len(str(whole)) + 1 + digits]
        return ("-" if neg else "") + s

    def width_float(self) -> float:
        return (self.hi - self.lo) / float(SCALE)


ZERO = IV.from_int(0)
ONE = IV.from_int(1)
TWO = IV.from_int(2)


def _atan_small(x: IV) -> IV:
    """Alternating Gregory series for 0 <= x <= 1/8, rigorous remainder."""
    if x.lo < 0 or x.hi * 8 > SCALE:
        raise ValueError("atan_small domain violated")
    x2 = x * x
    term = x
    s = ZERO
    # Odd powers: x - x^3/3 + x^5/5 - ... ; choose N so (1/8)^(2N+1) < 10^-63
    n_terms = 40
    for k in range(n_terms):
        add = term / IV.from_int(2 * k + 1)
        s = s + add if k % 2 == 0 else s - add
        term = term * x2
    # Next omitted term magnitude upper bound
    rem_hi = (term / IV.from_int(2 * n_terms + 1)).hi
    if n_terms % 2 == 0:
        # Next term is positive: true value in [s, s + rem_hi]
        return IV(s.lo, s.hi + rem_hi)
    # Next term is negative: true value in [s - rem_hi, s]
    return IV(s.lo - rem_hi, s.hi)


def iv_atan_nonneg(x: IV, pi_half: IV | None = None) -> IV:
    if x.lo < 0:
        raise ValueError("iv_atan_nonneg expects x >= 0")
    if x.hi == 0:
        return ZERO
    if x.lo > SCALE:
        assert pi_half is not None
        return pi_half - iv_atan_nonneg(ONE / x, pi_half)
    if x.hi > SCALE and x.lo <= SCALE:
        # Evaluate safely on endpoints since atan is strictly increasing
        lo_v = iv_atan_nonneg(IV(x.lo, x.lo), pi_half).lo
        hi_v = iv_atan_nonneg(IV(x.hi, x.hi), pi_half).hi
        return IV(lo_v, hi_v)
    shifts = 0
    u = x
    while u.hi * 16 > SCALE:
        u = u / (ONE + (ONE + u * u).sqrt())
        shifts += 1
    res = _atan_small(u)
    return res * IV.from_int(1 << shifts)


def make_pi() -> IV:
    # Machin's formula: pi/4 = 4 atan(1/5) - atan(1/239)
    # Use half-angle reduction for 1/5 so domain <= 1/8 is guaranteed
    a1 = iv_atan_nonneg(IV.from_frac(1, 5))
    a2 = _atan_small(IV.from_frac(1, 239))
    return (IV.from_int(4) * a1 - a2) * IV.from_int(4)


PI = make_pi()
PI_HALF = PI / TWO


def iv_atan(x: IV) -> IV:
    if x.lo >= 0:
        return iv_atan_nonneg(x, PI_HALF)
    if x.hi <= 0:
        return -iv_atan_nonneg(-x, PI_HALF)
    lo_v = -iv_atan_nonneg(IV(-x.lo, -x.lo), PI_HALF).hi
    hi_v = iv_atan_nonneg(IV(x.hi, x.hi), PI_HALF).hi
    return IV(lo_v, hi_v)


def _ln_near_one(u: IV) -> IV:
    """ln(u) = 2 artanh((u-1)/(u+1)) for u in [0.9, 1.1]."""
    z = (u - ONE) / (u + ONE)
    if abs(z.lo) * 15 > SCALE or abs(z.hi) * 15 > SCALE:
        raise ValueError("ln_near_one domain violated")
    z2 = z * z
    term = z
    s = ZERO
    n_terms = 35
    for k in range(n_terms):
        s = s + term / IV.from_int(2 * k + 1)
        term = term * z2
    # Remainder magnitude <= |z|^(2N+1) / ((2N+1)*(1 - |z|^2))
    zabs_hi = max(abs(z.lo), abs(z.hi))
    zabs = IV(0, zabs_hi)
    tail_hi = (zabs.pow_int(2 * n_terms + 1) / (IV.from_int(2 * n_terms + 1) * (ONE - zabs * zabs))).hi
    return IV(2 * (s.lo - tail_hi), 2 * (s.hi + tail_hi))


LN2 = _ln_near_one(TWO.sqrt().sqrt().sqrt().sqrt()) * IV.from_int(16)


def iv_ln(x: IV) -> IV:
    if x.lo <= 0:
        raise ValueError("ln of non-positive interval")
    # Strict monotonicity: evaluate at endpoints if wide
    if x.lo != x.hi:
        return IV(iv_ln(IV(x.lo, x.lo)).lo, iv_ln(IV(x.hi, x.hi)).hi)
    # Factor out power of 2 so u in [1, 2)
    u = x
    k = 0
    while u.lo >= 2 * SCALE:
        u = u / TWO
        k += 1
    while u.hi < SCALE:
        u = u * TWO
        k -= 1
    # Take 4 square roots so u^(1/16) in [0.99, 1.05]
    p = 0
    while u.hi * 10 > 11 * SCALE or u.lo * 10 < 9 * SCALE:
        u = u.sqrt()
        p += 1
    res = _ln_near_one(u) * IV.from_int(1 << p)
    if k != 0:
        res = res + LN2 * IV.from_int(k)
    return res


def F_antideriv(t: IV) -> IV:
    """Exact antiderivative of t^2 / (1 + t^4)."""
    s2 = TWO.sqrt()
    t2 = t * t
    return (s2 / IV.from_int(8)) * (
        iv_ln(t2 - s2 * t + ONE)
        - iv_ln(t2 + s2 * t + ONE)
        + TWO * iv_atan(s2 * t - ONE)
        + TWO * iv_atan(s2 * t + ONE)
    )


def exact_yukawa_eds_iv(kl: IV, a0: IV, a1: IV, fd: IV) -> tuple[IV, IV]:
    r1 = (a1 / kl).sqrt()
    r0 = (a0 / kl).sqrt()
    dF = F_antideriv(r1) - F_antideriv(r0)
    dat = iv_atan(a1 / kl) - iv_atan(a0 / kl)
    k_over_a = kl / a1
    del_over_a = IV.from_int(3) * fd * k_over_a * (dat - TWO * k_over_a.sqrt() * dF)
    delp_over_a = IV.from_int(3) * fd * k_over_a * k_over_a.sqrt() * dF
    return del_over_a, delp_over_a


# ---------------------------------------------------------------------------
# Float ODE solvers (pure stdlib)
# ---------------------------------------------------------------------------
def solve_cpp_euler(range_mpc: float, amp: float, k: float, nsteps: int = 2000) -> tuple[float, float, float, float, float, float]:
    b = d = v = u = 0.01
    h = math.log(100.0) / nsteps
    for j in range(nsteps):
        a = 0.01 * math.exp(j * h)
        mass = 0.16 * b + 0.84 * d
        y = amp * k * k / (k * k + (a / range_mpc) ** 2)
        du = -0.5 * u + 1.5 * (mass + 0.84 * d * y)
        dv = -0.5 * v + 1.5 * mass
        b += v * h
        d += u * h
        u += du * h
        v += dv * h
    return b, d, v, u, d / b - 1.0, u / v - 1.0


def _rhs_twofluid(N: float, state: tuple[float, ...], rng: float, amp: float, k: float,
                  fb: float, fd: float, om: float, ol: float, orr: float) -> tuple[float, ...]:
    b, d, v, u = state
    a = math.exp(N)
    a3 = om * (a ** -3)
    a4 = orr * (a ** -4)
    E2 = a4 + a3 + ol
    dlnE2 = (-4.0 * a4 - 3.0 * a3) / E2
    gamma = 2.0 + 0.5 * dlnE2
    om_m = a3 / E2
    mass = fb * b + fd * d
    y = amp * k * k / (k * k + (a / rng) ** 2)
    return (v, u, -gamma * v + 1.5 * om_m * mass, -gamma * u + 1.5 * om_m * (mass + fd * d * y))


def rk4_integrate(rng: float, amp: float, k: float, a0: float, a1: float,
                  fb: float, fd: float, om: float, ol: float, orr: float,
                  init: tuple[float, float, float, float], nsteps: int = 800) -> tuple[float, float, float, float]:
    n0 = math.log(a0)
    n1 = math.log(a1)
    h = (n1 - n0) / nsteps
    y = init
    for j in range(nsteps):
        t = n0 + j * h
        k1 = _rhs_twofluid(t, y, rng, amp, k, fb, fd, om, ol, orr)
        y2 = tuple(y[m] + 0.5 * h * k1[m] for m in range(4))
        k2 = _rhs_twofluid(t + 0.5 * h, y2, rng, amp, k, fb, fd, om, ol, orr)
        y3 = tuple(y[m] + 0.5 * h * k2[m] for m in range(4))
        k3 = _rhs_twofluid(t + 0.5 * h, y3, rng, amp, k, fb, fd, om, ol, orr)
        y4 = tuple(y[m] + h * k3[m] for m in range(4))
        k4 = _rhs_twofluid(t + h, y4, rng, amp, k, fb, fd, om, ol, orr)
        y = tuple(y[m] + (h / 6.0) * (k1[m] + 2.0 * k2[m] + 2.0 * k3[m] + k4[m]) for m in range(4))
    return y  # type: ignore[return-value]


def rk4_integrate_step_onset(rng: float, amp: float, k: float, a0: float, a_on: float, a1: float,
                             fb: float, fd: float, om: float, ol: float, orr: float,
                             init: tuple[float, float, float, float],
                             n1: int = 1200, n2: int = 1200) -> tuple[float, float, float, float]:
    """Split-segment RK4: alpha=0 on [a0, a_on], constant alpha=amp on [a_on, a1]."""
    if a_on <= a0:
        return rk4_integrate(rng, amp, k, a0, a1, fb, fd, om, ol, orr, init, nsteps=n1 + n2)
    if a_on >= a1:
        return rk4_integrate(rng, 0.0, k, a0, a1, fb, fd, om, ol, orr, init, nsteps=n1 + n2)
    mid = rk4_integrate(rng, 0.0, k, a0, a_on, fb, fd, om, ol, orr, init, nsteps=n1)
    return rk4_integrate(rng, amp, k, a_on, a1, fb, fd, om, ol, orr, mid, nsteps=n2)


def rk4_integrate_de_prop(rng: float, gamma0: float, k: float, a0: float, a1: float,
                          fb: float, fd: float, om: float, ol: float, orr: float,
                          init: tuple[float, float, float, float], nsteps: int = 1200) -> tuple[float, float, float, float]:
    """RK4 with dark-energy-proportional coupling alpha(a) = (gamma0/fd) * Omega_L(a)/Omega_L,0."""
    def rhs(N: float, state: tuple[float, ...]) -> tuple[float, ...]:
        b, d, v, u = state
        a = math.exp(N)
        a3 = om * (a ** -3)
        a4 = orr * (a ** -4)
        E2 = a4 + a3 + ol
        dlnE2 = (-4.0 * a4 - 3.0 * a3) / E2
        gamma = 2.0 + 0.5 * dlnE2
        om_m = a3 / E2
        alp_a = (gamma0 / fd) / E2  # Omega_L(a) / Omega_L,0 = (ol / E2) / ol = 1 / E2
        mass = fb * b + fd * d
        y_val = alp_a * k * k / (k * k + (a / rng) ** 2)
        return (v, u, -gamma * v + 1.5 * om_m * mass, -gamma * u + 1.5 * om_m * (mass + fd * d * y_val))

    n0 = math.log(a0)
    n1 = math.log(a1)
    h = (n1 - n0) / nsteps
    y = init
    for j in range(nsteps):
        t = n0 + j * h
        k1 = rhs(t, y)
        y2 = tuple(y[m] + 0.5 * h * k1[m] for m in range(4))
        k2 = rhs(t + 0.5 * h, y2)
        y3 = tuple(y[m] + 0.5 * h * k2[m] for m in range(4))
        k3 = rhs(t + 0.5 * h, y3)
        y4 = tuple(y[m] + h * k3[m] for m in range(4))
        k4 = rhs(t + h, y4)
        y = tuple(y[m] + (h / 6.0) * (k1[m] + 2.0 * k2[m] + 2.0 * k3[m] + k4[m]) for m in range(4))
    return y  # type: ignore[return-value]


def det4(cols: list[tuple[float, float, float, float]]) -> float:
    m = [[cols[c][r] for c in range(4)] for r in range(4)]
    det = 1.0
    for i in range(4):
        piv = max(range(i, 4), key=lambda r: abs(m[r][i]))
        if piv != i:
            m[i], m[piv] = m[piv], m[i]
            det = -det
        det *= m[i][i]
        for r in range(i + 1, 4):
            f = m[r][i] / m[i][i]
            for c in range(i, 4):
                m[r][c] -= f * m[i][c]
    return det


# 8-point Gauss-Legendre nodes/weights on [-1, 1]
_GL8_X = (
    -0.96028985649753623,
    -0.79666647741362674,
    -0.52553240991632899,
    -0.18343464249564980,
    0.18343464249564980,
    0.52553240991632899,
    0.79666647741362674,
    0.96028985649753623,
)
_GL8_W = (
    0.10122853629037626,
    0.22238103445337447,
    0.31370664587788729,
    0.36268378337836198,
    0.36268378337836198,
    0.31370664587788729,
    0.22238103445337447,
    0.10122853629037626,
)


def composite_gl8(func, a: float, b: float, panels: int = 64) -> float:
    # Log-spaced panels capture steep small-s variation cleanly across 7 decades
    edges = [a * ((b / a) ** (j / panels)) for j in range(panels + 1)]
    total = 0.0
    for j in range(panels):
        lo, hi = edges[j], edges[j + 1]
        mid = 0.5 * (lo + hi)
        half = 0.5 * (hi - lo)
        for x, w in zip(_GL8_X, _GL8_W):
            total += w * func(mid + half * x) * half
    return total


# ---------------------------------------------------------------------------
# Verification routines (accept optional tamper mode)
# ---------------------------------------------------------------------------
def sha256_bytes(b: bytes) -> str:
    return hashlib.sha256(b).hexdigest()


def verify_manifest(tamper: str | None = None) -> dict:
    manifest = json.load(open(os.path.join(ROOT, "data", "manifest.json")))
    assert manifest["problem"] == "PC-000048"
    for rel, info in manifest["files"].items():
        path = os.path.join(ROOT, rel)
        raw_file = open(path, "rb").read()
        if tamper == "manifest_sha" and rel == "data/results_0.json.gz":
            raw_file = raw_file[:-1] + bytes([raw_file[-1] ^ 1])
        if rel.endswith(".gz"):
            assert len(raw_file) == info["gz_bytes"], f"gz_bytes mismatch for {rel}"
            assert sha256_bytes(raw_file) == info["gz_sha256"], f"gz_sha256 mismatch for {rel}"
            dec = gzip.decompress(raw_file)
            assert len(dec) == info["raw_bytes"], f"raw_bytes mismatch for {rel}"
            assert sha256_bytes(dec) == info["raw_sha256"], f"raw_sha256 mismatch for {rel}"
        else:
            assert len(raw_file) == info["bytes"], f"bytes mismatch for {rel}"
            assert sha256_bytes(raw_file) == info["sha256"], f"sha256 mismatch for {rel}"
    return manifest


def audit_shards(tamper: str | None = None) -> dict:
    total_reps = 0
    total_modes = 0
    total_zeros = 0
    total_neg = 0
    total_nonzero = 0
    max_repro_abs = 0.0
    max_repro_rel = 0.0
    shard_summaries = []
    worst_euler_case = None

    for sh in range(4):
        path = os.path.join(ROOT, "data", f"results_{sh}.json.gz")
        with gzip.open(path, "rt", encoding="utf-8") as f:
            data = json.load(f)
        assert data["pc"] == 48 and data["shard"] == sh and data["target"] == 1024
        reps = data["replicas"]
        assert len(reps) == 1024
        rng_expected = 0.1 * (10 ** sh)
        assert all(r["range_Mpc"] == rng_expected for r in reps)
        expected_seeds = [48 * 10**9 + sh * 10**6 + i for i in range(1024)]
        assert [r["seed"] for r in reps] == expected_seeds

        amps = [r["amplitude"] for r in reps]
        nz_amps = [r["amplitude"] for i, r in enumerate(reps) if i % 32 != 0]
        n_zeros = sum(1 for i, r in enumerate(reps) if i % 32 == 0)
        n_neg = sum(1 for a in nz_amps if a < 0)
        assert n_zeros == 32

        for i, r in enumerate(reps):
            modes = r["modes"]
            assert len(modes) == 25
            total_modes += 25
            amp = r["amplitude"]
            if i % 32 == 0:
                assert amp == 0
                assert all(m[1] == 0 and m[2] == 0 for m in modes)
            else:
                for idx_k, m in enumerate(modes):
                    if tamper == "shard_sign" and sh == 0 and i == 1 and idx_k == 0:
                        m = [m[0], -m[1], m[2]]
                    assert all(math.isfinite(x) for x in m)
                    assert m[1] * amp > 0 and m[2] * amp > 0, "Sign mismatch vs amplitude"

        min_idx = min(range(1024), key=lambda i: reps[i]["amplitude"])
        max_idx = max(range(1024), key=lambda i: reps[i]["amplitude"])
        sample_idxs = sorted({0, 1, min_idx, max_idx})
        for i in sample_idxs:
            r = reps[i]
            for k, db_j, uv_j in r["modes"]:
                _, _, _, _, db, uv = solve_cpp_euler(r["range_Mpc"], r["amplitude"], k)
                ae = max(abs(db - db_j), abs(uv - uv_j))
                max_repro_abs = max(max_repro_abs, ae)
                if r["amplitude"] != 0:
                    re = max(abs(db - db_j) / abs(db), abs(uv - uv_j) / abs(uv))
                    max_repro_rel = max(max_repro_rel, re)
        assert max_repro_abs < 1.0e-7 and max_repro_rel < 2.0e-5

        best_d = max(((abs(m[1]), m[1], m[0], r["amplitude"]) for r in reps for m in r["modes"]))
        best_u = max(((abs(m[2]), m[2], m[0], r["amplitude"]) for r in reps for m in r["modes"]))
        shard_summaries.append({
            "shard": sh,
            "range_Mpc": rng_expected,
            "replicas": len(reps),
            "zeros": n_zeros,
            "neg_nonzero": n_neg,
            "mean_amp": round(statistics.mean(amps), 8),
            "std_amp": round(statistics.pstdev(amps), 8),
            "min_amp": min(nz_amps),
            "max_amp": max(nz_amps),
            "max_abs_db": best_d[1],
            "max_abs_uv": best_u[1],
        })
        if sh == 1:
            worst_euler_case = (rng_expected, reps[min_idx]["amplitude"], 0.001 * 10 ** (14 / 6.0))
        total_reps += len(reps)
        total_zeros += n_zeros
        total_neg += n_neg
        total_nonzero += len(nz_amps)

    # Exact k*range_Mpc degeneracy check across all 100 (range, k) pairs
    by_key: dict[int, list[tuple[float, float]]] = {}
    for s in range(4):
        rng = 0.1 * (10 ** s)
        for i in range(25):
            k = 0.001 * (10 ** (i / 6.0))
            _, _, _, _, db, uv = solve_cpp_euler(rng, 0.01, k, nsteps=400)
            by_key.setdefault(6 * s + i, []).append((db, uv))
    n_distinct = len(by_key)
    if tamper == "degeneracy_count":
        n_distinct += 1
    assert n_distinct == 43
    max_deg_diff = max(
        max(abs(x[0] - vals[0][0]), abs(x[1] - vals[0][1]))
        for vals in by_key.values()
        for x in vals
    )
    assert max_deg_diff < 1.0e-14

    return {
        "total_replicas": total_reps,
        "total_modes": total_modes,
        "total_zeros": total_zeros,
        "total_neg_nonzero": total_neg,
        "total_nonzero": total_nonzero,
        "neg_fraction": round(total_neg / total_nonzero, 6),
        "max_repro_abs": max_repro_abs,
        "max_repro_rel": max_repro_rel,
        "distinct_k_range_keys": n_distinct,
        "max_degeneracy_diff": max_deg_diff,
        "worst_euler_case": worst_euler_case,
        "shards": shard_summaries,
    }


def verify_theorem1(tamper: str | None = None) -> dict:
    # 0. Exact rational identity for Eq. (4):
    #    eta = 2*eps_Y/(2+eps_Y) == 2*fd*y*d / (fd*(2+y)*d + 2*fb*b)
    #    with eps_Y = fd*y*d / (fb*b + fd*d); reduces to 2*fd*y/(2 + fd*y) for b = d.
    eq_b, eq_d, eq_y = Frac(100, 100), Frac(103, 100), Frac(7, 100)
    fb_e, fd_e = Frac(2237, 14237), Frac(12000, 14237)
    eps_y = fd_e * eq_y * eq_d / (fb_e * eq_b + fd_e * eq_d)
    eta_def = 2 * eps_y / (2 + eps_y)
    denom_eq4 = fd_e * (2 + eq_y) * eq_d + 2 * fb_e * eq_b
    if tamper == "eq4_eta":
        # Missing factor of f_d multiplying y in the denominator (old typo)
        denom_eq4 = (2 + fd_e * eq_y) * eq_d + 2 * fb_e * eq_b
    assert eta_def == (2 * fd_e * eq_y * eq_d) / denom_eq4
    eta_eq_bd = (2 * fd_e * eq_y * eq_d) / (fd_e * (2 + eq_y) * eq_d + 2 * fb_e * eq_d)
    assert eta_eq_bd == (2 * fd_e * eq_y) / (2 + fd_e * eq_y)

    # 1. Exact rational matrix similarity P A P^-1 = B for (delta_m, Delta, delta_m', Delta')
    fb, fd, om, gam, alp = Frac(16, 100), Frac(84, 100), Frac(315, 1000), Frac(14, 10), Frac(7, 1000)
    A = [
        [Frac(0), Frac(0), Frac(1), Frac(0)],
        [Frac(0), Frac(0), Frac(0), Frac(1)],
        [Frac(3, 2) * om * fb, Frac(3, 2) * om * fd, -gam, Frac(0)],
        [Frac(3, 2) * om * fb, Frac(3, 2) * om * fd * (1 + alp), Frac(0), -gam],
    ]
    P = [
        [fb, fd, Frac(0), Frac(0)],
        [Frac(-1), Frac(1), Frac(0), Frac(0)],
        [Frac(0), Frac(0), fb, fd],
        [Frac(0), Frac(0), Frac(-1), Frac(1)],
    ]
    Pinv = [
        [Frac(1), -fd, Frac(0), Frac(0)],
        [Frac(1), fb, Frac(0), Frac(0)],
        [Frac(0), Frac(0), Frac(1), -fd],
        [Frac(0), Frac(0), Frac(1), fb],
    ]
    def mm(X, Y):
        return [[sum(X[i][k] * Y[k][j] for k in range(4)) for j in range(4)] for i in range(4)]
    assert mm(P, Pinv) == [[Frac(1 if i == j else 0) for j in range(4)] for i in range(4)]
    B_got = mm(mm(P, A), Pinv)
    # Using d = delta_m + fb * Delta:
    #   delta_m'' + gamma delta_m' = (3/2) om [ (1 + fd^2 alpha) delta_m + fb fd^2 alpha Delta ]
    #   Delta''   + gamma Delta'   = (3/2) om [ fd alpha delta_m       + fb fd alpha Delta   ]
    B_exp = [
        [Frac(0), Frac(0), Frac(1), Frac(0)],
        [Frac(0), Frac(0), Frac(0), Frac(1)],
        [Frac(3, 2) * om * (1 + fd * fd * alp), Frac(3, 2) * om * fb * fd * fd * alp, -gam, Frac(0)],
        [Frac(3, 2) * om * fd * alp, Frac(3, 2) * om * fb * fd * alp, Frac(0), -gam],
    ]
    assert B_got == B_exp

    # 2. Liouville-Wronskian identity on EdS, LCDM, and LCDM+radiation
    wronskian_errs = {}
    for name, omv, olv, orrv, a0 in [
        ("EdS", 1.0, 0.0, 0.0, 0.01),
        ("LCDM", 0.313772, 0.686228, 0.0, 0.01),
        ("LCDM_rad", 0.313772, 0.686136, 9.219967e-5, 1.0 / 1090.0),
    ]:
        cols = [
            rk4_integrate(1.0, 0.05, 0.2, a0, 1.0, 0.157126, 0.842874, omv, olv, orrv, tuple(1.0 if i == c else 0.0 for i in range(4)), nsteps=1600)
            for c in range(4)
        ]
        det_num = det4(cols)
        H0 = math.sqrt(orrv * a0**-4 + omv * a0**-3 + olv)
        H1 = math.sqrt(orrv + omv + olv)
        det_exp = ((a0 * a0 * H0) / (1.0 * H1)) ** 2
        if tamper == "wronskian" and name == "LCDM_rad":
            det_exp *= 1.01
        err = abs(det_num / det_exp - 1.0)
        assert err < 1.0e-9, f"Wronskian mismatch for {name}: {err}"
        wronskian_errs[name] = err

    # 3. Exact alpha=0 Compton-drag relaxation in EdS: b(ar)=b'(ar)=0, d(ar)=d'(ar)=1
    ar = 1.0 / 1090.0
    b, d, v, u = rk4_integrate(100.0, 0.0, 0.1, ar, 1.0, 0.16, 0.84, 1.0, 0.0, 0.0, (0.0, 1.0, 0.0, 1.0), nsteps=1600)
    Del_ex = 3.0 - 2.0 * math.sqrt(ar)
    dm_ex = 0.84 / ar
    assert abs((d - b) - Del_ex) < 1.0e-9
    assert abs((0.16 * b + 0.84 * d) - dm_ex) / dm_ex < 1.0e-10
    db_cd_eds_z0 = d / b - 1.0
    uv_cd_eds_z0 = u / v - 1.0
    b99, d99, v99, u99 = rk4_integrate(100.0, 0.0, 0.1, ar, 0.01, 0.16, 0.84, 1.0, 0.0, 0.0, (0.0, 1.0, 0.0, 1.0), nsteps=1000)

    return {
        "eq4_eta_exact_residual": 0,
        "matrix_similarity_exact_residual": 0,
        "wronskian_rel_errors": wronskian_errs,
        "compton_drag_EdS_z99_db": d99 / b99 - 1.0,
        "compton_drag_EdS_z99_uv": u99 / v99 - 1.0,
        "compton_drag_EdS_z0_db": db_cd_eds_z0,
        "compton_drag_EdS_z0_uv": uv_cd_eds_z0,
    }


def verify_theorem2(tamper: str | None = None) -> dict:
    # 1. Exact rational quartic factorization p(lam) == q_s(lam*(lam + 1/2))
    for fd_f, alp_f, lam_f in [
        (Frac(84, 100), Frac(1, 100), Frac(101, 100)),
        (Frac(12000, 14237), Frac(-3, 100), Frac(-3, 2)),
        (Frac(5, 10), Frac(2, 10), Frac(7, 10)),
    ]:
        fb_f = 1 - fd_f
        # det(lam*I - A) for block companion form = det(s*I - (3/2)*M) with s = lam*(lam+1/2)
        s = lam_f * (lam_f + Frac(1, 2))
        det_block = (s - Frac(3, 2) * fb_f) * (s - Frac(3, 2) * fd_f * (1 + alp_f)) - Frac(9, 4) * fb_f * fd_f
        q_s = s * s - Frac(3, 2) * (1 + fd_f * alp_f) * s + Frac(9, 4) * fb_f * fd_f * alp_f
        if tamper == "quartic":
            q_s += Frac(1, 1000)
        assert det_block == q_s

    # 1b. Exact rational equivalence to Creminelli et al. (2014, arXiv:1312.6074) Eq. (14):
    #     with w_A = f_b, w_B = f_d, b_C = d/b, alpha = 2*alpha_C^2, and s = (3/2)*(f_b + f_d*b_C),
    #     q_s(s) == (9/4)*f_d*b_C * [ f_d*b_C + f_b*(1 - 1/b_C) - f_d*(1 + 2*alpha_C^2) ].
    for fd_f, alp_c, b_c in [
        (Frac(84, 100), Frac(1, 10), Frac(11, 10)),
        (Frac(12000, 14237), Frac(3, 20), Frac(105, 100)),
        (Frac(7, 10), Frac(1, 5), Frac(9, 10)),
    ]:
        fb_f = 1 - fd_f
        alp_f = 2 * alp_c * alp_c
        if tamper == "creminelli_equiv":
            alp_f = alp_c * alp_c  # wrong factor of 2
        s_c = Frac(3, 2) * (fb_f + fd_f * b_c)
        q_c = s_c * s_c - Frac(3, 2) * (1 + fd_f * alp_f) * s_c + Frac(9, 4) * fb_f * fd_f * alp_f
        crem_lhs = fd_f * b_c + fb_f * (1 - Frac(1, 1) / b_c) - fd_f * (1 + 2 * alp_c * alp_c)
        assert q_c == Frac(9, 4) * fd_f * b_c * crem_lhs
        # Also verify b_C = 0 is never a root for 0 < f_d < 1
        s_zero = Frac(3, 2) * fb_f
        q_zero = s_zero * s_zero - Frac(3, 2) * (1 + fd_f * alp_f) * s_zero + Frac(9, 4) * fb_f * fd_f * alp_f
        assert q_zero == -Frac(9, 4) * fb_f * fd_f and q_zero < 0

    # 2. Outward-rounded 60-digit interval enclosures for solve.cpp & Planck 2018
    constants = {}
    for label, fdn, fdd in [("solve_cpp", 84, 100), ("Planck18", 12000, 14237)]:
        fd = IV.from_frac(fdn, fdd)
        fb = ONE - fd
        disc_min = IV.from_int(4) * fb * fd
        # Exact alpha_osc = -25 / (24*fd*(25 - 24*fd))
        ao = -IV.from_int(25) / (IV.from_int(24) * fd * (IV.from_int(25) - IV.from_int(24) * fd))
        if tamper == "alpha_osc" and label == "solve_cpp":
            ao = ao + IV.from_frac(1, 100)
        # Verify 1 + 16 s_-(alpha_osc) == 0 rigorously!
        disc_ao = (ONE + fd * ao).pow_int(2) - IV.from_int(4) * fb * fd * ao
        sm_ao = IV.from_frac(3, 4) * (ONE + fd * ao - disc_ao.sqrt())
        chk = ONE + IV.from_int(16) * sm_ao
        assert chk.lo <= 0 <= chk.hi
        entries = {}
        for aln, ald in [(5, 1000), (1, 100), (7, 100), (-1, 100)]:
            alp = IV.from_frac(aln, ald)
            disc = (ONE + fd * alp).pow_int(2) - IV.from_int(4) * fb * fd * alp
            assert disc.lo >= disc_min.lo
            sp = IV.from_frac(3, 4) * (ONE + fd * alp + disc.sqrt())
            sm = IV.from_frac(3, 4) * (ONE + fd * alp - disc.sqrt())
            lp = (-ONE + (ONE + IV.from_int(16) * sp).sqrt()) / IV.from_int(4)
            ln = (-ONE + (ONE + IV.from_int(24) * (ONE + fd * alp)).sqrt()) / IV.from_int(4)
            if aln > 0:
                assert lp.hi < ln.lo
            dbp = (IV.from_frac(2, 3) * sp - fb) / fd
            lgm = (-ONE + (ONE + IV.from_int(16) * sm).sqrt()) / IV.from_int(4)
            entries[f"{aln/ald:+.3f}"] = {
                "lam_plus": lp.fmt(15),
                "lam_naive": ln.fmt(15),
                "d_plus_over_b_plus": dbp.fmt(15),
                "lam_gm": lgm.fmt(15),
            }
        constants[label] = {
            "disc_min_4fbfd": disc_min.fmt(15),
            "alpha_osc": ao.fmt(15),
            "slope_exact_3fd2_over_5": (IV.from_frac(3, 5) * fd * fd).fmt(15),
            "slope_naive_3fd_over_5": (IV.from_frac(3, 5) * fd).fmt(15),
            "alpha_table": entries,
        }

    # 3. Exact O(alpha) constant-y EdS formulas vs RK4 at alpha = 1e-6
    eps = 1.0e-6
    b, d, v, u = rk4_integrate(1e9, eps, 1.0, 0.01, 1.0, 0.16, 0.84, 1.0, 0.0, 0.0, (0.01, 0.01, 0.01, 0.01), nsteps=1600)
    del1_ex = 0.84 * (1.0 - 3.0 * 0.01 + 2.0 * 0.01**1.5)
    delp1_ex = 0.84 * (1.0 - 0.01**1.5)
    dm1_ex = 0.6 * 0.84**2 * math.log(100.0) - 0.24 * 0.84**2 * (1.0 - 0.01**2.5)
    assert abs((d / b - 1.0) / eps - del1_ex) < 1.0e-5
    assert abs((u / v - 1.0) / eps - delp1_ex) < 1.0e-5
    assert abs(((0.16 * b + 0.84 * d) - 1.0) / eps - dm1_ex) < 1.0e-5

    # 4. Exact finite-range Yukawa EdS closed form (IV) vs composite GL8 quadrature
    fd_iv = IV.from_frac(84, 100)
    a0_iv = IV.from_frac(1, 100)
    a1_iv = ONE
    yukawa_rows = []
    max_gl_diff = 0.0
    for kn, kd in [(1, 10000), (1, 1000), (1, 100), (1, 10), (1, 1), (10, 1), (1000, 1)]:
        kl_iv = IV.from_frac(kn, kd)
        del_iv, delp_iv = exact_yukawa_eds_iv(kl_iv, a0_iv, a1_iv, fd_iv)
        if tamper == "yukawa_cf" and kn == 1 and kd == 10:
            del_iv = del_iv + IV.from_frac(1, 1000)
        kl_f = kn / kd
        del_gl = 3.0 * 0.84 * composite_gl8(lambda s: (1.0 - math.sqrt(s)) / (1.0 + (s / kl_f) ** 2), 0.01, 1.0, panels=64)
        delp_gl = 1.5 * 0.84 * composite_gl8(lambda s: math.sqrt(s) / (1.0 + (s / kl_f) ** 2), 0.01, 1.0, panels=64)
        err = max(abs(del_iv.mid_float() - del_gl), abs(delp_iv.mid_float() - delp_gl))
        max_gl_diff = max(max_gl_diff, err)
        assert err < 1.0e-12, f"Yukawa GL8 mismatch at kl={kl_f}: {err}"
        assert del_iv.width_float() < 1.0e-40 and delp_iv.width_float() < 1.0e-40
        yukawa_rows.append({
            "k_lambda": kl_f,
            "Del1_over_a": del_iv.fmt(15),
            "Del1p_over_a": delp_iv.fmt(15),
            "gl8_diff": err,
        })

    # Verify small-k*lambda asymptotic scaling at kl = 1e-4:
    # Del1/a ~ 3*fd*kl^2 * (1/(a0*a) - 2/(a^(3/2)*a0^(1/2)) + 1/a^2)
    kl_s = 1.0e-4
    asym_del = 3.0 * 0.84 * kl_s**2 * (1.0 / 0.01 - 2.0 / math.sqrt(0.01) + 1.0)
    asym_delp = 3.0 * 0.84 * kl_s**2 * (1.0 - math.sqrt(0.01)) / math.sqrt(0.01)
    assert abs(float(yukawa_rows[0]["Del1_over_a"]) / asym_del - 1.0) < 1.0e-3
    assert abs(float(yukawa_rows[0]["Del1p_over_a"]) / asym_delp - 1.0) < 1.0e-3

    return {
        "constants": constants,
        "creminelli_eq14_exact_residual": 0,
        "const_y_O_alpha_del1": del1_ex,
        "const_y_O_alpha_delp1": delp1_ex,
        "const_y_O_alpha_dm1": dm1_ex,
        "yukawa_closed_form_max_gl8_diff": max_gl_diff,
        "yukawa_table": yukawa_rows,
    }


def verify_theorem3(worst_case: tuple[float, float, float], tamper: str | None = None) -> dict:
    h_iv = iv_ln(IV.from_int(100)) / IV.from_int(2000)
    amp_g = IV.from_frac(1, 100) * (ONE + h_iv).pow_int(2000)
    deficit = ONE - amp_g
    if tamper == "euler_deficit":
        deficit = deficit + IV.from_frac(1, 1000)
    amp_d = IV.from_frac(1, 100) * (ONE - IV.from_frac(3, 2) * h_iv).pow_int(2000)
    # Compare with actual solve_cpp_euler(amp=0)
    b, _, _, _, _, _ = solve_cpp_euler(1.0, 0.0, 0.1)
    assert abs(b - amp_g.mid_float()) < 1.0e-12
    assert 0.005279 < deficit.mid_float() < 0.005281
    # Worst-case shard-1 Euler error vs converged RK4
    rng, amp, k = worst_case
    _, _, _, _, db_eu, uv_eu = solve_cpp_euler(rng, amp, k)
    br, dr, vr, ur = rk4_integrate(rng, amp, k, 0.01, 1.0, 0.16, 0.84, 1.0, 0.0, 0.0, (0.01, 0.01, 0.01, 0.01), nsteps=1600)
    db_rk = dr / br - 1.0
    uv_rk = ur / vr - 1.0
    err_d = abs(db_eu - db_rk)
    err_u = abs(uv_eu - uv_rk)
    assert 2.0e-5 < err_d < 3.0e-5 and 1.0e-5 < err_u < 2.0e-5
    return {
        "h": h_iv.fmt(15),
        "euler_zero_amp_b1": amp_g.fmt(15),
        "euler_zero_amp_deficit": deficit.fmt(15),
        "euler_decaying_factor_vs_1e_3": (amp_d / IV.from_frac(1, 100)).fmt(15),
        "worst_case_range": rng,
        "worst_case_amp": amp,
        "worst_case_k": k,
        "worst_case_abs_err_db": err_d,
        "worst_case_abs_err_uv": err_u,
    }


def verify_theorem4(tamper: str | None = None) -> dict:
    # Planck 2018 TT,TE,EE+lowE+lensing (arXiv:1807.06209 Table 2)
    h = 0.6736
    ob_h2 = 0.02237
    oc_h2 = 0.1200
    og_h2 = 2.47282e-5  # T_CMB = 2.7255 K
    or_h2 = og_h2 * (1.0 + 0.2271073 * 3.046)
    om = (ob_h2 + oc_h2) / (h * h)
    orr = or_h2 / (h * h)
    ol = 1.0 - om - orr
    fb = ob_h2 / (ob_h2 + oc_h2)
    fd = oc_h2 / (ob_h2 + oc_h2)
    a_rec = 1.0 / 1090.0

    # RK4 step-halving convergence checks:
    # (a) toughest constant-coupling case (a_rec -> 1, radiation, lam=0.1, k=0.2)
    y_1200 = rk4_integrate(0.1, 0.07, 0.2, a_rec, 1.0, fb, fd, om, ol, orr, (a_rec, a_rec, a_rec, a_rec), nsteps=1200)
    y_2400 = rk4_integrate(0.1, 0.07, 0.2, a_rec, 1.0, fb, fd, om, ol, orr, (a_rec, a_rec, a_rec, a_rec), nsteps=2400)
    conv_err = max(abs(y_1200[i] - y_2400[i]) / abs(y_2400[i]) for i in range(4))
    assert conv_err < 1.0e-10, f"RK4 convergence failed: {conv_err}"
    # (b) split-segment late-onset case (z_on=1.0, Gamma=-0.21 -> alpha=-0.21/fd, z=0.55)
    a_on_1 = 1.0 / (1.0 + 1.0)
    a_055 = 1.0 / 1.55
    s_1200 = rk4_integrate_step_onset(100.0, -0.21 / fd, 0.1, a_rec, a_on_1, a_055, fb, fd, om, ol, orr, (a_rec, a_rec, a_rec, a_rec), n1=1200, n2=1200)
    s_2400 = rk4_integrate_step_onset(100.0, -0.21 / fd, 0.1, a_rec, a_on_1, a_055, fb, fd, om, ol, orr, (a_rec, a_rec, a_rec, a_rec), n1=2400, n2=2400)
    conv_late = max(abs(s_1200[i] - s_2400[i]) / abs(s_2400[i]) for i in range(4))
    assert conv_late < 1.0e-10, f"Late-onset RK4 convergence failed: {conv_late}"
    # (c) DE-proportional case (Gamma_0=-0.34, z=0.55)
    d_1200 = rk4_integrate_de_prop(100.0, -0.34, 0.1, a_rec, a_055, fb, fd, om, ol, orr, (a_rec, a_rec, a_rec, a_rec), nsteps=1200)
    d_2400 = rk4_integrate_de_prop(100.0, -0.34, 0.1, a_rec, a_055, fb, fd, om, ol, orr, (a_rec, a_rec, a_rec, a_rec), nsteps=2400)
    conv_de = max(abs(d_1200[i] - d_2400[i]) / abs(d_2400[i]) for i in range(4))
    assert conv_de < 1.0e-10, f"DE-prop RK4 convergence failed: {conv_de}"

    # EdS vs LCDM(a=0.01) vs LCDM+rad(a_rec) ratios at alpha=0.005
    # Track both mixed f_d (vs solve.cpp f_d=0.84) and equal f_d (both at Planck 2018 f_d=12000/14237)
    # plus Delta = d - b and delta_m = fb*b + fd*d ratios at equal f_d.
    ol_lcdm = 1.0 - om  # strictly flat zero-radiation LCDM (om + ol_lcdm = 1)
    ratios = []
    for rng, k in [(0.1, 0.001), (0.1, 0.1), (1.0, 0.1), (10.0, 0.1), (100.0, 0.1), (100.0, 10.0)]:
        be, de, _, _ = rk4_integrate(rng, 0.005, k, 0.01, 1.0, 0.16, 0.84, 1.0, 0.0, 0.0, (0.01, 0.01, 0.01, 0.01), nsteps=2400)
        bep, dep, _, _ = rk4_integrate(rng, 0.005, k, 0.01, 1.0, fb, fd, 1.0, 0.0, 0.0, (0.01, 0.01, 0.01, 0.01), nsteps=2400)
        bl, dl, _, _ = rk4_integrate(rng, 0.005, k, 0.01, 1.0, fb, fd, om, ol_lcdm, 0.0, (0.01, 0.01, 0.01, 0.01), nsteps=2400)
        br, dr, _, _ = rk4_integrate(rng, 0.005, k, a_rec, 1.0, fb, fd, om, ol, orr, (a_rec, a_rec, a_rec, a_rec), nsteps=2400)
        r_e = de / be - 1.0
        r_ep = dep / bep - 1.0
        r_l = dl / bl - 1.0
        r_r = dr / br - 1.0
        Del_ep = dep - bep
        Del_l = dl - bl
        dm_ep = fb * bep + fd * dep
        dm_l = fb * bl + fd * dl
        if tamper == "eq_fd_lcdm" and rng == 0.1 and k == 0.001:
            r_ep = r_e  # erroneously substitute mixed-f_d EdS baseline
        ratios.append({
            "range_Mpc": rng,
            "k_Mpc_inv": k,
            "EdS_a01": r_e,
            "EdS_a01_fdP18": r_ep,
            "LCDM_a01": r_l,
            "LCDM_rad_arec": r_r,
            "LCDM_a01_over_EdS": r_l / r_e,
            "LCDM_a01_over_EdS_eq_fd": r_l / r_ep,
            "Delta_LCDM_over_EdS_eq_fd": Del_l / Del_ep,
            "deltam_LCDM_over_EdS_eq_fd": dm_l / dm_ep,
            "LCDM_arec_over_EdS": r_r / r_e,
            "LCDM_arec_over_EdS_eq_fd": r_r / r_ep,
        })
    # Verify equal-f_d EdS->LCDM shifts and mechanism (Delta drops ~3%, delta_m drops ~21%)
    assert 1.230 < ratios[0]["LCDM_a01_over_EdS_eq_fd"] < 1.233
    assert 0.991 < ratios[-1]["LCDM_a01_over_EdS_eq_fd"] < 0.994
    assert 0.96 < ratios[0]["Delta_LCDM_over_EdS_eq_fd"] < 0.98
    assert 0.78 < ratios[0]["deltam_LCDM_over_EdS_eq_fd"] < 0.80
    assert abs(ratios[0]["LCDM_a01_over_EdS"] / ratios[0]["LCDM_a01_over_EdS_eq_fd"] - (fd / 0.84)) < 1.0e-5
    # Verify (a0^2 H0)/(a^2 H) falls faster in LCDM than EdS at a=1
    inv_a2H_eds = (0.01 ** 2 * 0.01 ** -1.5) / 1.0
    inv_a2H_lcdm = (0.01 ** 2 * math.sqrt(om * 0.01 ** -3 + ol_lcdm)) / math.sqrt(om + ol_lcdm)
    inv_a2H_ratio_z0 = inv_a2H_lcdm / inv_a2H_eds
    assert 0.55 < inv_a2H_ratio_z0 < 0.57

    # Interval-certified Grimm+25 coupling conversion alpha = Gamma / f_d at Planck 2018
    fd_iv = IV.from_frac(12000, 14237)
    a_osc_p18_iv = -IV.from_int(25) / (IV.from_int(24) * fd_iv * (IV.from_int(25) - IV.from_int(24) * fd_iv))
    grimm_conv = {}
    for g_label, gn, gd in [("+0.07", 7, 100), ("-0.21", -21, 100), ("+0.02", 2, 100)]:
        alp_iv = IV.from_frac(gn, gd) / fd_iv
        grimm_conv[g_label] = {
            "alpha_equiv": alp_iv.fmt(15),
            "alpha_over_fd_sq": (IV.from_frac(gn, gd) / (fd_iv * fd_iv)).fmt(15),
            "margin_above_alpha_osc": (alp_iv - a_osc_p18_iv).fmt(15),
        }
    grimm_neg_margin = (-IV.from_frac(21, 100) / fd_iv - a_osc_p18_iv).mid_float()
    assert 0.0098 < grimm_neg_margin < 0.0100

    def _obs_metrics(st, st0, alp_end, rng, k, a1):
        b, d, v, u = st
        b0, d0, v0, u0 = st0
        dm = fb * b + fd * d
        dm0 = fb * b0 + fd * d0
        fm = (fb * v + fd * u) / dm
        fm0 = (fb * v0 + fd * u0) / dm0
        dfs8 = (fm * dm) / (fm0 * dm0) - 1.0
        dpm = (dm / dm0) ** 2 - 1.0
        yk = alp_end * k * k / (k * k + (a1 / rng) ** 2)
        eps_y = fd * yk * d / dm
        eta = 2.0 * eps_y / (2.0 + eps_y)
        return d / b - 1.0, u / v - 1.0, dfs8, dpm, eta

    # Observational benchmark table (fixed-background LCDM+rad Eq. 1; NOT full scalar-field model predictions)
    # Note: Constant-coupling a_rec rows omit background DM mass-evolution & expansion terms (e.g., Clini+26 Eqs. 3-5
    # give beta*f^2 rather than (3/5)*beta*f^2; Costa+26 arXiv:2510.00098 shows total density perturbation growth
    # cancels at leading order for a massless linearly coupled scalar) and are labeled as fixed-bg. illustrations.
    # Grimm+25 (arXiv:2502.12843) maps Gamma ~ f_d * alpha (so alpha = Gamma / f_d) with late onset z_on = 1.0.
    fd_map = 1.0 if tamper == "grimm_mapping" else fd
    z_on_grimm = 1089.0 if tamper == "grimm_late_onset" else 1.0
    obs_specs = [
        ("Desmond+26 stat (lam=8, k=0.1, z=0; fixed-bg illus., a_rec)", 7.7e-4, 8.0, 0.1, 0.0, None, None),
        ("Desmond+26 sys (lam=8, k=0.1, z=0; fixed-bg illus., a_rec)", 1.7e-3, 8.0, 0.1, 0.0, None, None),
        ("Desmond+26 sys (lam=100, k=0.1, z=0; fixed-bg illus., a_rec)", 1.7e-3, 100.0, 0.1, 0.0, None, None),
        ("Clini+26 hint (0.005, lam=100, k=0.1, z=0; fixed-bg illus., a_rec)", 0.005, 100.0, 0.1, 0.0, None, None),
        ("Grimm+25 Gamma=+0.07 (alpha=+0.07/fd, z_on=1.0, lam=100, k=0.1, z=0.55; fixed-bg)", 0.07 / fd_map, 100.0, 0.1, 0.55, z_on_grimm, 0.07),
        ("Grimm+25 Gamma=-0.21 (alpha=-0.21/fd, z_on=1.0, lam=100, k=0.1, z=0.55; fixed-bg)", -0.21 / fd_map, 100.0, 0.1, 0.55, z_on_grimm, -0.21),
        ("Grimm+25 fcst Gamma=+0.02 (alpha=+0.02/fd, z_on=1.0, lam=100, k=0.1, z=0.55; fixed-bg)", 0.02 / fd_map, 100.0, 0.1, 0.55, z_on_grimm, 0.02),
        ("Kesden+06 10% (lam=100, k=0.1, z=0; fixed-bg illus., a_rec)", 0.10, 100.0, 0.1, 0.0, None, None),
        ("Short lam=0.1 (alpha=0.07, k=0.2, z=0; fixed-bg illus., a_rec)", 0.07, 0.1, 0.2, 0.0, None, None),
        ("Short lam=1.0 (alpha=0.07, k=0.2, z=0; fixed-bg illus., a_rec)", 0.07, 1.0, 0.2, 0.0, None, None),
    ]
    obs_rows = []
    for label, alp, rng, k, z, z_on, g_eq in obs_specs:
        a1 = 1.0 / (1.0 + z)
        if z_on is None or z_on >= 1089.0:
            st = rk4_integrate(rng, alp, k, a_rec, a1, fb, fd, om, ol, orr, (a_rec, a_rec, a_rec, a_rec), nsteps=1200)
            st0 = rk4_integrate(rng, 0.0, k, a_rec, a1, fb, fd, om, ol, orr, (a_rec, a_rec, a_rec, a_rec), nsteps=1200)
            onset_lbl = "a_rec"
        else:
            a_on = 1.0 / (1.0 + z_on)
            st = rk4_integrate_step_onset(rng, alp, k, a_rec, a_on, a1, fb, fd, om, ol, orr, (a_rec, a_rec, a_rec, a_rec), n1=1200, n2=1200)
            st0 = rk4_integrate(rng, 0.0, k, a_rec, a1, fb, fd, om, ol, orr, (a_rec, a_rec, a_rec, a_rec), nsteps=2400)
            onset_lbl = f"z_on={z_on:.1f}"
        db, uv, dfs8, dpm, eta = _obs_metrics(st, st0, alp, rng, k, a1)
        row = {
            "case": label,
            "alpha": alp,
            "onset": onset_lbl,
            "range_Mpc": rng,
            "k_Mpc_inv": k,
            "z": z,
            "d_over_b_minus_1": db,
            "u_over_v_minus_1": uv,
            "delta_fs8_frac": dfs8,
            "delta_Pm_frac": dpm,
            "eta_inst": eta,
        }
        if g_eq is not None:
            row["Gamma_equiv"] = g_eq
        obs_rows.append(row)

    # Guard the corrected Grimm+25 alpha = Gamma/f_d mapping and late-onset scaling
    assert abs(obs_rows[4]["alpha"] - 0.07 / fd) < 1.0e-12
    assert abs(obs_rows[5]["alpha"] - (-0.21 / fd)) < 1.0e-12
    assert abs(obs_rows[6]["alpha"] - 0.02 / fd) < 1.0e-12
    assert obs_rows[4]["delta_Pm_frac"] < 0.01  # late onset vs +51.6% from a_rec
    assert obs_rows[5]["delta_Pm_frac"] > -0.02  # late onset vs -71.9% from a_rec
    assert obs_rows[6]["delta_Pm_frac"] < 0.002  # late onset vs +12.7% from a_rec
    # Check instantaneous eta matches 2*Gamma/(2+Gamma) up to tiny Yukawa factor (0.9959) and bias
    for idx, g_eq in [(4, 0.07), (5, -0.21), (6, 0.02)]:
        eta_approx = 2.0 * g_eq / (2.0 + g_eq)
        assert abs(obs_rows[idx]["eta_inst"] - eta_approx) < 2.0e-3

    # Grimm+25 onset-profile sensitivity table (lam=100, k=0.1, z=0.55)
    st0_055 = rk4_integrate(100.0, 0.0, 0.1, a_rec, a_055, fb, fd, om, ol, orr, (a_rec, a_rec, a_rec, a_rec), nsteps=2400)
    grimm_sens = {"step_onset": [], "de_proportional": []}
    for g_eq in [0.07, -0.21, 0.02]:
        alp = g_eq / fd
        for z_on in [0.8, 1.0, 1.7, 2.0, 1089.0]:
            if z_on >= 1089.0:
                st = rk4_integrate(100.0, alp, 0.1, a_rec, a_055, fb, fd, om, ol, orr, (a_rec, a_rec, a_rec, a_rec), nsteps=2400)
                olbl = "a_rec (illustrative, not implied by bound)"
            else:
                st = rk4_integrate_step_onset(100.0, alp, 0.1, a_rec, 1.0 / (1.0 + z_on), a_055, fb, fd, om, ol, orr, (a_rec, a_rec, a_rec, a_rec), n1=1200, n2=1200)
                olbl = f"z_on={z_on:.1f}"
            db, uv, dfs8, dpm, eta = _obs_metrics(st, st0_055, alp, 100.0, 0.1, a_055)
            grimm_sens["step_onset"].append({
                "Gamma": g_eq,
                "alpha": alp,
                "onset": olbl,
                "d_over_b_minus_1": db,
                "u_over_v_minus_1": uv,
                "delta_fs8_frac": dfs8,
                "delta_Pm_frac": dpm,
                "eta_inst": eta,
            })
    # Published DE-proportional model Gamma(z) = Gamma_0 * Omega_L(z)/Omega_L,0 (Gamma_0 = -0.12 +/- 0.22)
    E2_055 = orr * (1.55 ** 4) + om * (1.55 ** 3) + ol
    for g0 in [0.10, -0.34]:
        st = rk4_integrate_de_prop(100.0, g0, 0.1, a_rec, a_055, fb, fd, om, ol, orr, (a_rec, a_rec, a_rec, a_rec), nsteps=2400)
        alp_end = (g0 / fd) / E2_055
        db, uv, dfs8, dpm, eta = _obs_metrics(st, st0_055, alp_end, 100.0, 0.1, a_055)
        grimm_sens["de_proportional"].append({
            "Gamma_0": g0,
            "alpha_0": g0 / fd,
            "Gamma_z055": g0 / E2_055,
            "d_over_b_minus_1": db,
            "u_over_v_minus_1": uv,
            "delta_fs8_frac": dfs8,
            "delta_Pm_frac": dpm,
            "eta_inst": eta,
        })

    # Velocity-to-density bias discriminant: Compton-dragged alpha=0 vs fifth force
    cd_rows = []
    for z in [99.0, 0.55, 0.0]:
        a1 = 1.0 / (1.0 + z)
        b, d, v, u = rk4_integrate(100.0, 0.0, 0.1, a_rec, a1, fb, fd, om, ol, orr, (0.0, a_rec, 0.0, a_rec), nsteps=1200)
        db = d / b - 1.0
        uv = u / v - 1.0
        cd_rows.append({"z": z, "d_over_b_minus_1": db, "u_over_v_minus_1": uv, "ratio_uv_to_db": uv / db})

    assert ratios[0]["LCDM_a01_over_EdS"] > 1.23 and ratios[0]["LCDM_arec_over_EdS"] > 15.0
    assert ratios[-1]["LCDM_a01_over_EdS"] < 1.0
    assert cd_rows[-1]["ratio_uv_to_db"] < 0.02
    assert obs_rows[3]["u_over_v_minus_1"] / obs_rows[3]["d_over_b_minus_1"] > 0.99
    assert obs_rows[8]["delta_Pm_frac"] / obs_rows[8]["eta_inst"] > 8000.0

    return {
        "planck18_params": {"h": h, "om": om, "ol": ol, "ol_lcdm_flat_norad": ol_lcdm, "or": orr, "fb": fb, "fd": fd},
        "rk4_step_halving_rel_err": conv_err,
        "rk4_late_onset_rel_err": conv_late,
        "rk4_de_prop_rel_err": conv_de,
        "fd_shift_factor_p18_over_084": fd / 0.84,
        "inv_a2H_lcdm_over_eds_z0": inv_a2H_ratio_z0,
        "eds_vs_lcdm_ratios": ratios,
        "grimm25_coupling_conversion": grimm_conv,
        "grimm25_neg_margin_above_alpha_osc_p18": grimm_neg_margin,
        "observational_mapping": obs_rows,
        "grimm25_onset_sensitivity": grimm_sens,
        "compton_drag_lcdm_rad": cd_rows,
    }


def run_tamper_tests(worst_case: tuple[float, float, float]) -> int:
    tests = [
        ("manifest_sha", lambda: verify_manifest("manifest_sha")),
        ("shard_sign", lambda: audit_shards("shard_sign")),
        ("degeneracy_count", lambda: audit_shards("degeneracy_count")),
        ("eq4_eta", lambda: verify_theorem1("eq4_eta")),
        ("wronskian", lambda: verify_theorem1("wronskian")),
        ("quartic", lambda: verify_theorem2("quartic")),
        ("creminelli_equiv", lambda: verify_theorem2("creminelli_equiv")),
        ("alpha_osc", lambda: verify_theorem2("alpha_osc")),
        ("yukawa_cf", lambda: verify_theorem2("yukawa_cf")),
        ("euler_deficit", lambda: verify_theorem3(worst_case, "euler_deficit")),
        ("eq_fd_lcdm", lambda: verify_theorem4("eq_fd_lcdm")),
        ("grimm_mapping", lambda: verify_theorem4("grimm_mapping")),
        ("grimm_late_onset", lambda: verify_theorem4("grimm_late_onset")),
    ]
    passed = 0
    for name, fn in tests:
        failed_as_expected = False
        try:
            fn()
        except AssertionError:
            failed_as_expected = True
        if not failed_as_expected:
            raise AssertionError(f"Tamper test {name} unexpectedly succeeded!")
        passed += 1
        print(f"  [TAMPER PASS] {name} rejected as expected")
    return passed


def main() -> int:
    print("PC-000048 (PC-48) standalone pure-stdlib verification")
    verify_manifest()
    print("[OK] Manifest SHA-256 and lossless gzip integrity verified (solve.cpp + 4 shards)")

    audit = audit_shards()
    print(
        f"[OK] Shard audit: {audit['total_replicas']} replicas, {audit['total_modes']} modes, "
        f"{audit['total_zeros']} zero controls, {audit['total_neg_nonzero']}/{audit['total_nonzero']} "
        f"({100*audit['neg_fraction']:.2f}%) negative alpha, "
        f"repro max_abs={audit['max_repro_abs']:.3e} max_rel={audit['max_repro_rel']:.3e}, "
        f"k*range classes={audit['distinct_k_range_keys']}/100 (deg diff={audit['max_degeneracy_diff']:.1e})"
    )

    t1 = verify_theorem1()
    print(
        f"[OK] Theorem 1: eq4 eta residual=0, exact similarity residual=0, "
        f"Wronskian rel_err max={max(t1['wronskian_rel_errors'].values()):.3e}, "
        f"Compton-drag EdS d/b-1(z=99)={t1['compton_drag_EdS_z99_db']:.6f}, "
        f"(z=0)={t1['compton_drag_EdS_z0_db']:.6f}"
    )

    t2 = verify_theorem2()
    print(
        f"[OK] Theorem 2: quartic exact, Creminelli+14 Eq.14 residual=0, "
        f"alpha_osc(0.84)={t2['constants']['solve_cpp']['alpha_osc']}, "
        f"alpha_osc(Planck18)={t2['constants']['Planck18']['alpha_osc']}, "
        f"Yukawa closed-form max GL8 diff={t2['yukawa_closed_form_max_gl8_diff']:.3e}"
    )

    t3 = verify_theorem3(audit["worst_euler_case"])
    print(
        f"[OK] Theorem 3: Euler zero-amp deficit={t3['euler_zero_amp_deficit']}, "
        f"worst_err_db={t3['worst_case_abs_err_db']:.3e}, worst_err_uv={t3['worst_case_abs_err_uv']:.3e}"
    )

    t4 = verify_theorem4()
    print(
        f"[OK] Theorem 4: RK4 conv={t4['rk4_step_halving_rel_err']:.3e} "
        f"(late={t4['rk4_late_onset_rel_err']:.3e}, DE={t4['rk4_de_prop_rel_err']:.3e}), "
        f"eq-fd LCDM(a=.01)/EdS(lam=0.1,k=1e-3)={t4['eds_vs_lcdm_ratios'][0]['LCDM_a01_over_EdS_eq_fd']:.4f} "
        f"(Delta={t4['eds_vs_lcdm_ratios'][0]['Delta_LCDM_over_EdS_eq_fd']:.4f}, dm={t4['eds_vs_lcdm_ratios'][0]['deltam_LCDM_over_EdS_eq_fd']:.4f}), "
        f"eq-fd long={t4['eds_vs_lcdm_ratios'][-1]['LCDM_a01_over_EdS_eq_fd']:.4f}, "
        f"LCDM(a_rec)/EdS(P18)={t4['eds_vs_lcdm_ratios'][0]['LCDM_arec_over_EdS_eq_fd']:.4f}, "
        f"Grimm+25(z_on=1.0,G=+0.07) dPm={t4['observational_mapping'][4]['delta_Pm_frac']:+.4e}, "
        f"Compton-drag(z=0) u/v-1 / d/b-1={t4['compton_drag_lcdm_rad'][-1]['ratio_uv_to_db']:.5f}, "
        f"memory boost(fixed-bg illus., lam=0.1,k=0.2)={t4['observational_mapping'][8]['delta_Pm_frac']/t4['observational_mapping'][8]['eta_inst']:.1f}x"
    )

    n_tamper = run_tamper_tests(audit["worst_euler_case"])

    if "--write-candidate" in sys.argv:
        cand = {
            "claim": "partial result",
            "problem": "PC-000048",
            "problem_remains_open": True,
            "revision": 2,
            "shard_audit": audit,
            "short_id": "PC-48",
            "theorem_1": t1,
            "theorem_2": t2,
            "theorem_3": t3,
            "theorem_4": t4,
            "title": "Universality of free fall for dark matter and ordinary matter",
        }
        with open(os.path.join(ROOT, "candidate.json"), "w", encoding="utf-8") as f:
            json.dump(cand, f, indent=2, sort_keys=True)
            f.write("\n")

    verdict = {
        "problem": "PC-000048",
        "status": "PASS",
        "claim": "partial_result",
        "problem_remains_open": True,
        "shards_audited": 4,
        "replicas_audited": audit["total_replicas"],
        "modes_audited": audit["total_modes"],
        "theorems_verified": 4,
        "tamper_tests_passed": n_tamper,
    }
    print("VERDICT:", json.dumps(verdict, sort_keys=True))
    return 0


if __name__ == "__main__":
    sys.exit(main())
