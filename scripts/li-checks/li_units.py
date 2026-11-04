#!/usr/bin/env python3
# SPDX-License-Identifier: Apache-2.0
# Copyright 2026 Jacob Sussman
"""Checker's own recomputation of Xiannan Li's constants c3..c8 (arXiv 2111.05403 v1, Sec. 4).

Written from Li's definitions, not from the programs in scripts/.
Units: calX = sigma0 eta^2 X Y / log X.  The expected count is nu*pi(B) = calX/3
(Li :206-209, :232-235, :244-246), so "share of expected count" = 3 * (value in calX).

Formulas used (u, v_i = log N / log X):
  truth  nu*S(B-piece) = calX * Int omega((3 - sum v)/v_last) / (v_1...v_{k-1} v_last^2)
         (k = 1: Int du/(u(3-u)) for a prime cofactor; Li (13), (15))
  upper  S(A-piece) <= calX * e^{-gammaE} Int F(s) / (v_1...v_{k-1} v_last^2),
         s = (2 - g - sum v)/v_last, F(s) = 2 e^{gammaE}/s for s <= 3   (Li (25), (26), (27))
  lower  f(s) = 0 for s <= 2, so S6(A), S8(A) >= 0 is all the sieve gives here.
Regions from Li :258-268 (Buchstab split), :337-392 (S6, S7, S8).
Python 3.9 stdlib only.  Runs in seconds.
"""
import math, sys

# ---------- Buchstab omega on [1, 8] ----------
H = 1e-4
N_OM = int(7 / H) + 2
OM = [0.0] * N_OM      # OM[i] = omega(1 + i*H)
for i in range(N_OM):
    u = 1 + i * H
    if u <= 2 + 1e-15:
        OM[i] = 1.0 / u
# (u omega(u))' = omega(u-1) for u > 2 ; trapezoid
shift = int(round(1 / H))
uo = 2 * OM[shift]  # u*omega at u=2
for i in range(shift + 1, N_OM):
    u = 1 + i * H
    uo += 0.5 * H * (OM[i - 1 - shift] + OM[i - shift])
    OM[i] = uo / u


def omega(u):
    if u < 1:
        return 0.0
    x = (u - 1) / H
    i = int(x)
    if i >= N_OM - 1:
        return math.exp(-0.5772156649)  # limit, not reached here
    t = x - i
    return OM[i] * (1 - t) + OM[i + 1] * t

# sanity: omega(2.5) = (1+log 1.5)/2.5
assert abs(omega(2.5) - (1 + math.log(1.5)) / 2.5) < 1e-6
assert abs(omega(3.5) * 3.5 - (3 * omega(3) + 0)) > 0  # just exercise

# ---------- Gauss-Legendre ----------
def gl_nodes(n):
    xs, ws = [], []
    for i in range(1, n + 1):
        x = math.cos(math.pi * (i - 0.25) / (n + 0.5))
        for _ in range(100):
            p0, p1 = 1.0, x
            for k in range(2, n + 1):
                p0, p1 = p1, ((2 * k - 1) * x * p1 - (k - 1) * p0) / k
            dp = n * (x * p1 - p0) / (x * x - 1)
            dx = p1 / dp
            x -= dx
            if abs(dx) < 1e-15:
                break
        xs.append(x)
        ws.append(2 / ((1 - x * x) * dp * dp))
    return xs, ws

GL = {}
def integ(f, a, b, n=40, breaks=()):
    if b <= a:
        return 0.0
    pts = [a] + sorted(p for p in breaks if a < p < b) + [b]
    if n not in GL:
        GL[n] = gl_nodes(n)
    xs, ws = GL[n]
    tot = 0.0
    for lo, hi in zip(pts[:-1], pts[1:]):
        m, r = (lo + hi) / 2, (hi - lo) / 2
        tot += r * sum(w * f(m + r * x) for x, w in zip(xs, ws))
    return tot

# ---------- pieces ----------
def c3_parts(tau, g):
    lo, hi = 1 - tau / 2, 1 + tau
    S31 = (math.log(hi / (3 - hi)) - math.log(lo / (3 - lo))) / 3          # (13)
    # (14): int_{1-tau/2}^{1} (1/v) int_{v}^{(3-v)/2} du/(u(3-v-u)) dv
    def inner(v):
        a, b = v, (3 - v) / 2
        if b <= a:
            return 0.0
        c = 3 - v
        # int du/(u(c-u)) = (1/c) ln(u/(c-u))
        return (math.log(b / (c - b)) - math.log(a / (c - a))) / c / v
    S32 = integ(inner, lo, 1.0, 60)
    up = 2 * (math.log(hi / (2 - g - hi)) - math.log(lo / (2 - g - lo))) / (2 - g)   # (25)
    return S31, S32, up


def two_prime_piece(a, b, g):
    """prime P with exponent in [a,b], cofactor one prime: truth (15), upper (26)."""
    tr = (math.log(b / (3 - b)) - math.log(a / (3 - a))) / 3
    up = 2 * (math.log(b / (2 - g - b)) - math.log(a / (2 - g - a))) / (2 - g)
    return tr, up


def S6_truth(tau, n=60):
    L, U, A = 1.5 * (1 - tau), 1.5 * (1 + tau), 1 - tau / 2
    # v2 < v1 < A, L <= v1+v2 < U
    def f2(v2):
        lo = max(v2, L - v2)
        hi = min(A, U - v2)
        return integ(lambda v1: omega((3 - v1 - v2) / v2) / (v1 * v2 * v2), lo, hi, n)
    return integ(f2, 0.0, A, n, breaks=(L - A, L / 2, U - A, U / 2))


def S7_parts(tau, g, n=28):
    L, U, A, B = 1.5 * (1 - tau), 1.5 * (1 + tau), 1 - tau / 2, 1 + tau
    # v3 < v2 < v1 < A ; v1 + v2 < B ; L <= v1+v2+v3 < U
    def f1(v1, v2):
        s12 = v1 + v2
        lo = max(0.0, L - s12)
        hi = min(v2, U - s12)
        if hi <= lo:
            return (0.0, 0.0)
        tr = integ(lambda v3: omega((3 - s12 - v3) / v3) / (v1 * v2 * v3 * v3), lo, hi, n)
        up = integ(lambda v3: 2.0 / (v1 * v2 * v3 * (2 - g - s12 - v3)), lo, hi, n)
        return (tr, up)
    acc = [0.0, 0.0]
    def f2(v2, k):
        lo, hi = v2, min(A, B - v2)
        return integ(lambda v1: f1(v1, v2)[k], lo, hi, n,
                     breaks=(L - v2, U - 2 * v2))
    vmax = B / 2
    br = (B - A, L / 2, U / 3, (U - A) / 2, U - B, L - A, L - B)
    tr = integ(lambda v2: f2(v2, 0), 0.0, vmax, n, breaks=br)
    up = integ(lambda v2: f2(v2, 1), 0.0, vmax, n, breaks=br)
    return tr, up


def S8_truth(tau, n=16):
    L, U, A, B = 1.5 * (1 - tau), 1.5 * (1 + tau), 1 - tau / 2, 1 + tau
    # v4 < v3 < v2 < v1 < A ; v1+v2+v3 < B ; L < sum4 < U
    def f(v1, v2, v3):
        s = v1 + v2 + v3
        lo = max(0.0, L - s)
        hi = min(v3, U - s)
        if hi <= lo:
            return 0.0
        return integ(lambda v4: omega((3 - s - v4) / v4) / (v1 * v2 * v3 * v4 * v4), lo, hi, n)
    def g3(v2, v3):
        return integ(lambda v1: f(v1, v2, v3), v2, min(A, B - v2 - v3), n)
    def g2(v3):
        return integ(lambda v2: g3(v2, v3), v3, (B - v3) / 2, n)
    # v4 > L - B so v3 > L - B
    return integ(g2, max(0.0, L - B), B / 3, n)


def report(tau, g, out):
    S31, S32, up3 = c3_parts(tau, g)
    c3 = S31 + S32 - up3
    tr5, up5 = two_prime_piece(1.5 - tau, 1.5, g)
    c5 = tr5 - up5
    trg, upg = two_prime_piece(1.5 * (1 - tau), 1.5 - tau, g)
    gap = trg - upg
    tr5w, _ = two_prime_piece(1.5 * (1 - tau), 1.5, g)
    c5_mixed = tr5w - up5     # truth over the wide range, upper over Li's printed range
    s6 = S6_truth(tau)
    tr7, up7 = S7_parts(tau, g)
    c7 = tr7 - up7
    s8 = S8_truth(tau)
    tot = c3 + c5 - s6 + c7 - s8
    out.append((tau, g, c3, c5, c5_mixed, gap, -s6, c7, -s8, tot, tot + gap, S31, S32, up3, tr5, up5, tr7, up7))
    return out[-1]


if __name__ == "__main__":
    out = []
    print("Units: calX.  Expected count = calX/3.  Share of expected = 3 * value.")
    r = report(5 / 67, 5 / 67, out)
    tau, g, c3, c5, c5m, gap, c6, c7, c8, tot, totg = r[:11]
    S31, S32, up3, tr5, up5, tr7, up7 = r[11:]
    print("tau = g = 5/67")
    print("  S31 = %.5f  S32 = %.5f  upper S3(A) = %.5f  -> c3 = %.5f  (Li prints -0.187)" % (S31, S32, up3, c3))
    print("  S5 truth = %.5f  upper = %.5f -> c5 = %.5f  (Li prints -0.172)" % (tr5, up5, c5))
    print("  c5 with truth over [3/2(1-tau),3/2] but upper over [3/2-tau,3/2] = %.5f" % c5m)
    print("  uncovered range [3/2(1-tau), 3/2-tau): truth - upper = %.5f  (= %.4f of expected)" % (gap, 3 * gap))
    print("  nu S6(B) = %.5f  (Li bound 0.088)" % (-c6))
    print("  S7: truth %.5f upper %.5f -> c7 = %.5f  (Li: 0.114 - 0.238 = -0.124)" % (tr7, up7, c7))
    print("  nu S8(B) = %.5f  (Li bound 0.037)" % (-c8))
    print("  total (ranges as printed) = %.5f calX = %.4f x expected" % (tot, 3 * tot))
    print("  total with gap charged    = %.5f calX = %.4f x expected" % (totg, 3 * totg))
    print("  Li printed sum c3+c5 = 0.359 calX = %.3f x expected; all five 0.608 calX = %.3f x expected" % (3 * 0.359, 3 * 0.608))
    print()
    print("tau(=g) scan: total loss in units of the expected count (method closes when < 1)")
    for t in [0.03, 0.04, 0.045, 0.046, 0.047, 0.05, 0.053, 0.054, 0.055, 0.06, 0.065, 0.07, 5 / 67]:
        r = report(t, t, out)
        print("  tau=%.4f  c3=%.4f c5=%.4f c6=%.4f c7=%.4f c8=%.4f gap=%.4f | loss/E printed-ranges %.4f, with gap %.4f"
              % (t, r[2], r[3], r[6], r[7], r[8], r[5], -3 * r[9], -3 * r[10]))
