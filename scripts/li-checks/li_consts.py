#!/usr/bin/env python3
# SPDX-License-Identifier: Apache-2.0
# Copyright 2026 Jacob Sussman
"""Independent recomputation of Xiannan Li's five sieve losses (arXiv:2111.05403v1, Section 4).

Written on 29 Oct 2026 by a second AI checking agent from the TeX source of Li's arXiv paper (v1),
not from the programs in scripts/ (Jacob Sussman). Line numbers (TeX :N) refer to that source.

Units: everything is printed in Li's unit  calX = sigma0 eta^2 X Y / log X  (TeX :929)
and also as a share of the expected count nu*pi(B) = calX/3 (TeX :210, :230, :238).

Exponents are in "X-units": a prime ideal of norm X^v has coordinate v; the whole ideal has norm about X^3.
B-side truths are FM-type measures computed from the Prime Ideal Theorem (Li's Lemma 9 + Lemma "integral"):
   nu * #{I in B : shape} = calX * integral over the shape of  dv_1..dv_{k-1} / (v_1 ... v_k)   (X-units, sum = 3)
because nu * eta Z / log X = calX exactly (Z = 3X^3, nu = sigma0 eta Y / (3 X^2)).
A-side upper bounds use Li's (25)/(26)/(28) with the linear-sieve F(s) = 2 e^gamma / s (valid as an upper
bound for 0 < s <= 3), so  e^{-gamma} F((2-g-u)/u) / u^2 = 2 / (u (2 - g - u)).

Usage: python3 -I li_consts.py [tau] [mc_samples] [seed]
"""
import math, random, sys
from fractions import Fraction


def c3_parts(t, g):
    # truth: S_3^1 (two primes) + S_3^2 (three primes), TeX (13),(14)
    lo, hi = 1 - t / 2, 1 + t
    T31 = (math.log(hi / (3 - hi)) - math.log(lo / (3 - lo))) / 3.0
    # S_3^2: int_{lo}^{1} ln((3-2v)/v) / (v (3-v)) dv   (inner integral done in closed form)
    T32 = simpson(lambda v: math.log((3 - 2 * v) / v) / (v * (3 - v)), lo, 1.0, 2000)
    U3 = (2.0 / (2 - g)) * (math.log(hi / (2 - g - hi)) - math.log(lo / (2 - g - lo)))
    return T31, T32, U3


def c5_parts(t, g, lo=None):
    hi = 1.5
    if lo is None:
        lo = 1.5 - t
    T5 = (math.log(hi / (3 - hi)) - math.log(lo / (3 - lo))) / 3.0
    U5 = (2.0 / (2 - g)) * (math.log(hi / (2 - g - hi)) - math.log(lo / (2 - g - lo)))
    return T5, U5


def gap_parts(t, g):
    # primes P with X^{3/2(1-t)} <= N(P) < X^{3/2 - t}: in no term of Li's split (TeX :255-256)
    lo, hi = 1.5 * (1 - t), 1.5 - t
    if hi <= lo:
        return 0.0, 0.0
    T = (math.log(hi / (3 - hi)) - math.log(lo / (3 - lo))) / 3.0
    U = (2.0 / (2 - g)) * (math.log(hi / (2 - g - hi)) - math.log(lo / (2 - g - lo)))
    return T, U


def simpson(f, a, b, n):
    if n % 2:
        n += 1
    h = (b - a) / n
    s = f(a) + f(b)
    for i in range(1, n):
        s += (4 if i % 2 else 2) * f(a + i * h)
    return s * h / 3.0


def cofactor_count(a, lo, maxk=6):
    """Measure (X-units) of factorisations of a cofactor of size a into primes >= lo, each unordered
    factorisation once:  sum_k int_{lo<=r1<=...<=rk, sum=a} dr/(r1...rk)  (k-1 dims).
    k = 1: 1/a.  k = 2: closed form.  k >= 3: nested Simpson on the smallest part, recursion."""
    return _cof(a, lo, maxk)


def _cof(a, lo, maxk):
    if a < lo:
        return 0.0
    tot = 1.0 / a  # one prime
    if maxk >= 2 and a >= 2 * lo:
        # two primes r <= a - r, r >= lo:  int_lo^{a/2} dr / (r (a - r)) = (1/a) ln((a-lo)/lo)
        tot += math.log((a - lo) / lo) / a
    if maxk >= 3 and a >= 3 * lo:
        # smallest part r in [lo, a/3]; the rest (a - r) split into >= 2 primes each >= r
        def h(r):
            rest = a - r
            s = 0.0
            if rest >= 2 * r:
                s += math.log((rest - r) / r) / rest
            if maxk >= 4 and rest >= 3 * r:
                s += _cof_ge2(rest, r, maxk - 1)
            return s / r
        tot += simpson(h, lo, a / 3.0, 60)
    return tot


def _cof_ge2(a, lo, maxk):
    # factorisations of a into >= 3 primes each >= lo (helper for depth); smallest r in [lo, a/3]
    def h(r):
        rest = a - r
        s = 0.0
        if rest >= 2 * r:
            s += math.log((rest - r) / r) / rest
        if maxk >= 4 and rest >= 3 * r:
            s += _cof_ge2(rest, r, maxk - 1)
        return s / r
    if a < 3 * lo:
        return 0.0
    return simpson(h, lo, a / 3.0, 24)


def s6_truth(t):
    """nu*S6(B)/calX: I = P1 P2 M, X^delta <= N(P2) < N(P1) < X^{1-t/2}, X^{3/2(1-t)} <= N(P1P2) <= X^{3/2(1+t)},
    M N(P2)-rough (Li's convention S(C_E,z): every prime factor of I has norm >= z; TeX :247-251, :1108-1118)."""
    a1, b1 = 1 - t / 2, None
    vmin = 1.5 * (1 - t) - (1 - t / 2)  # = 1/2 - t
    n = 400
    tot = 0.0
    # outer v2 in [vmin, (3/2(1+t))/2], inner v1 in [max(v2, 3/2(1-t)-v2), min(1-t/2, 3/2(1+t)-v2)]
    v2hi = min(1 - t / 2, 0.75 * (1 + t))
    h2 = (v2hi - vmin) / n
    for i in range(n):
        v2 = vmin + (i + 0.5) * h2
        lo1 = max(v2, 1.5 * (1 - t) - v2)
        hi1 = min(1 - t / 2, 1.5 * (1 + t) - v2)
        if hi1 <= lo1:
            continue
        m = 80
        h1 = (hi1 - lo1) / m
        s = 0.0
        for j in range(m):
            v1 = lo1 + (j + 0.5) * h1
            a = 3 - v1 - v2
            s += cofactor_count(a, v2, 4) / v1
        tot += s * h1 / v2
    return tot * h2


def s7_parts(t, g, N, rng):
    """nu*S7(B)/calX (truth, all cofactor factorisations, each once) and the A-side upper bound (28), by Monte
    Carlo over R7 (TeX :1121-1131, :1166-1174)."""
    lo3 = 0.5 - 2.5 * t
    hi1 = 1 - t / 2
    # box: v3 in [lo3, (1+t)/2], v2 in [v3, (1+t)/2], v1 in [v2, hi1]
    b3 = (lo3, 0.5 * (1 + t)); b2 = (lo3, 0.5 * (1 + t)); b1 = (lo3, hi1)
    vol = (b3[1] - b3[0]) * (b2[1] - b2[0]) * (b1[1] - b1[0])
    st = su = 0.0; st2 = su2 = 0.0
    for _ in range(N):
        v3 = rng.uniform(*b3); v2 = rng.uniform(*b2); v1 = rng.uniform(*b1)
        if not (v3 < v2 < v1 < hi1):
            continue
        if not (v1 + v2 < 1 + t):
            continue
        s = v1 + v2 + v3
        if not (1.5 * (1 - t) < s < 1.5 * (1 + t)):
            continue
        a = 3 - s
        tr = cofactor_count(a, v3, 6) / (v1 * v2 * v3)
        up = 2.0 / (v1 * v2 * v3 * (2 - g - s))
        st += tr; su += up; st2 += tr * tr; su2 += up * up
    mt, mu = st / N * vol, su / N * vol
    et = vol * math.sqrt(max(st2 / N - (st / N) ** 2, 0) / N)
    eu = vol * math.sqrt(max(su2 / N - (su / N) ** 2, 0) / N)
    return mt, et, mu, eu


def s8_truth(t, N, rng):
    lo = 0.5 - 2.5 * t
    hi1 = 1 - t / 2
    top = (1 + t) / 2
    vol = (top - lo) ** 3 * (hi1 - lo)
    st = 0.0
    for _ in range(N):
        v4 = rng.uniform(lo, top); v3 = rng.uniform(lo, top); v2 = rng.uniform(lo, top); v1 = rng.uniform(lo, hi1)
        if not (v4 < v3 < v2 < v1 < hi1):
            continue
        if not (v1 + v2 + v3 < 1 + t):
            continue
        s = v1 + v2 + v3 + v4
        if not (1.5 * (1 - t) < s < 1.5 * (1 + t)):
            continue
        st += cofactor_count(3 - s, v4, 6) / (v1 * v2 * v3 * v4)
    return st / N * vol


def main():
    t = float(Fraction(sys.argv[1])) if len(sys.argv) > 1 else 5 / 67
    N = int(sys.argv[2]) if len(sys.argv) > 2 else 200000
    seed = int(sys.argv[3]) if len(sys.argv) > 3 else 1
    g = t  # Li substitutes 5/67 for tau and gamma (TeX :931)
    rng = random.Random(seed)
    T31, T32, U3 = c3_parts(t, g)
    c3 = T31 + T32 - U3
    T5, U5 = c5_parts(t, g)
    c5 = T5 - U5
    T5w, _ = c5_parts(t, g, lo=1.5 * (1 - t))
    c5_li = T5w - U5  # truth over [3/2(1-t), 3/2] minus upper over [3/2-t, 3/2]
    Tg, Ug = gap_parts(t, g)
    s6 = s6_truth(t)
    s7t, e7t, s7u, e7u = s7_parts(t, g, N, rng)
    c7 = s7t - s7u
    s8 = s8_truth(t, N, rng)
    print(f"tau = gamma = {t:.6f}   (units: calX = sigma0 eta^2 XY/log X; expected count = calX/3)")
    print(f"c3: truth S31 {T31:.5f} + S32 {T32:.5f}, A-upper {U3:.5f}  =>  c3 = {c3:.5f}   (Li prints -0.187)")
    print(f"c5: truth {T5:.5f}, A-upper {U5:.5f}  =>  c5 = {c5:.5f}   (Li prints -0.172)")
    print(f"    truth over [3/2(1-t),3/2] {T5w:.5f} minus upper over [3/2-t,3/2] => {c5_li:.5f}")
    print(f"c6: nu S6(B) = {s6:.5f}  =>  -nu S6(B) = {-s6:.5f}   (Li prints -0.088)")
    print(f"c7: truth {s7t:.5f} +- {e7t:.5f}, A-upper {s7u:.5f} +- {e7u:.5f} => c7 = {c7:.5f}   (Li prints -0.124 = 0.114 - 0.238)")
    print(f"c8: nu S8(B) = {s8:.6f}   (Li prints -0.037)")
    print(f"gap [3/2(1-t), 3/2-t): truth {Tg:.5f}, A-upper {Ug:.5f}, loss {Ug - Tg:.5f}")
    printed = -(0.187 + 0.172 + 0.088 + 0.124 + 0.037)
    tot = c3 + c5 - s6 + c7 - s8
    print(f"printed total {printed:.3f} calX = {3 * printed:.4f} x expected;  recomputed total {tot:.5f} calX = {3 * tot:.4f} x expected")
    print(f"with the gap charged: {tot - (Ug - Tg):.5f} calX = {3 * (tot - (Ug - Tg)):.4f} x expected")
    print(f"normalisation-free: c3 + c5 (recomputed) = {c3 + c5:.5f} calX = {3 * (c3 + c5):.4f} x expected; printed c3 + c5 = -0.359 calX = -1.077 x expected")
    print(f"Li's printed bound pi(A) >= 0.392 calX = {3 * 0.392:.3f} x expected count (conjecture: pi(A) ~ calX/3)")


def scan():
    # loss / expected count as a function of tau (= gamma), printed ranges and with the gap charged
    rng = random.Random(7)
    print("tau     c3       c5      -nuS6    c7      -nuS8    gap     loss/expected  with-gap")
    for t in [0.030, 0.040, 0.044, 0.046, 0.047, 0.050, 0.053, 0.054, 0.055, 0.060, 0.065, 0.070, 5 / 67]:
        g = t
        T31, T32, U3 = c3_parts(t, g); c3 = T31 + T32 - U3
        T5, U5 = c5_parts(t, g); c5 = T5 - U5
        Tg, Ug = gap_parts(t, g)
        s6 = s6_truth(t)
        s7t, e7t, s7u, e7u = s7_parts(t, g, 400000, rng); c7 = s7t - s7u
        s8 = s8_truth(t, 200000, rng)
        tot = c3 + c5 - s6 + c7 - s8
        print(f"{t:.4f} {c3:.5f} {c5:.5f} {-s6:.5f} {c7:.5f} {-s8:.6f} {-(Ug - Tg):.5f}   {-3 * tot:.4f}        {-3 * (tot - (Ug - Tg)):.4f}")


if __name__ == "__main__":
    if len(sys.argv) > 1 and sys.argv[1] == "scan":
        scan()
    else:
        main()
