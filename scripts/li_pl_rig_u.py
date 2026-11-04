# SPDX-License-Identifier: Apache-2.0
# Copyright 2026 Jacob Sussman
"""Jacob Sussman, 28 Oct 2026 (written with the help of AI agents).  RIGOROUS UPPER BOUNDS (upper Riemann sums with monotone bounds) for the measures I3, J, Q'
of the floating-point version (not shipped), hence a LOWER bound for the patched-Legendre sieve value at X. Li's clue triple P_g:
    V >= 1 - 2 (I3 + J) - (3/2) Q' - 2 mu5 - 15 mu6   (paper, Theorem 3, Section 13.3),
with mu5, mu6 from scripts/bb_measure.py (upper bounds of the 5- and 6-prime measures).  [enclosure, modulo
floating-point rounding: every term is computed in doubles and inflated by a relative 1e-9; the sums have < 1e6 terms]
Method: J = int_{y1} (1/y1) int_{y2 in [lo(y1), hi(y1)]} dy2 / (y2 (1 - y1 - y2)).  On a cell y1 in [a, b]:
lo(y1) >= max(a, 1/2 - b), hi(y1) <= min(theta, 1 - T - a), 1/(1 - y1 - y2) <= 1/(1 - b - y2), 1/y1 <= 1/a,
and the inner integral is in closed form.  Same for I3 (y2 in [max(y1, 1 - y1 - theta, 1-2theta), (1 - y1)/2]) and for
Q' (cells in (s1, s2), s3 in closed form).
UNIFORM VERSION (paper, Section 13.3): g is an interval [g0, g1]; every region is replaced by the union over g in
[g0, g1], using the loosest parameter value in each constraint (theta, T, nu, 1-2theta are monotone in g):
theta(g1) (largest), T(g1) (smallest), nu(g1) (smallest), 1-2theta at g1 where it is a lower limit and at g0 where
it is an upper limit (the s-range in Q').  The bounds then hold for every g in [g0, g1].
usage: python3 li_pl_rig_u.py <g0> <g1> <n1> <n2>"""
import sys, math
from fractions import Fraction as Fr
g0 = Fr(sys.argv[1]); g1 = Fr(sys.argv[2]); n1 = int(sys.argv[3]); n2 = int(sys.argv[4]); g = '[%s, %s]' % (g0, g1)
th = float((1 + g1) / 3); T = float((1 - g1) / 2); nu = float((1 - 5 * g1) / 6); a12 = 1 - 2 * th   # a12 at g1: lower limits
a12u = float((1 - 2 * g0) / 3)                                                                     # a12 at g0: upper limits
INF = 1 + 1e-9
def F(K, lo, hi):           # int_lo^hi dy/(y(K-y)), needs 0 < lo < hi < K
    if hi <= lo: return 0.0
    assert 0 < lo and hi < K
    return (math.log(hi / (K - hi)) - math.log(lo / (K - lo))) / K
def up1(A, B, lofun, hifun, n):
    tot = 0.0; h = (B - A) / n
    for i in range(n):
        a = A + i * h; b = a + h
        lo, hi = lofun(a, b), hifun(a, b)
        tot += h * F(1 - b, lo, hi) / a
    return tot * INF
# I3: y1 in (1-2th, 1/3): y2 in [max(y1, 1-y1-th, 1-2th), (1-y1)/2]
I3 = up1(a12, 1 / 3, lambda a, b: max(a, 1 - b - th, a12), lambda a, b: min((1 - a) / 2, th), n1)
# J: y1 in [nu, th): y2 in [max(y1, 1/2 - y1), min(th, 1 - T - y1)]
J = up1(nu, th, lambda a, b: max(a, 0.5 - b), lambda a, b: min(th, 1 - T - a), n1)
# Q': s1 in [nu, a12), s2 in [s1, a12), s3 in [max(s2, 1/2 - s1 - s2), min(a12, 1 - T - s1 - s2, th - s2)]
Q = 0.0; h1 = (a12u - nu) / n2
for i in range(n2):
    a1 = nu + i * h1; b1 = a1 + h1
    for j in range(n2):
        a2 = nu + j * h1; b2 = a2 + h1
        if b2 < a1: continue                      # s2 >= s1 impossible in this cell
        lo = max(a2, 0.5 - b1 - b2); hi = min(a12u, 1 - T - a1 - a2, th - a2)
        if hi <= lo: continue
        Q += h1 * h1 * F(1 - b1 - b2, lo, hi) / (a1 * a2)
Q *= INF
print('g', g, 'n1', n1, 'n2', n2, ' upper bounds: I3 <= %.7f  J <= %.7f  Q\' <= %.7f' % (I3, J, Q))
print('lower bound (dims <= 4): 1 - 2(I3+J) - 1.5 Q\' >= %.6f' % (1 - 2 * (I3 + J) - 1.5 * Q))
