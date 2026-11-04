# SPDX-License-Identifier: Apache-2.0
# Copyright 2026 Jacob Sussman
"""Jacob Sussman, 28 Oct 2026 (written with the help of AI agents).  The H-part of the J piece at X. Li's clue triple P_g (paper, Section 13.3).
J-region: x = (y1, y2, c), nu <= y1 <= y2 < theta, c = 1 - y1 - y2 in (T, 1/2).
LEMMA (Lemma L2 of the paper, Section 13.3): x is in C(R) iff some a in (c - theta, theta) avoids the four closed
intervals F1 = [theta - y1, T - y1], F2 = [theta - y2, T - y2], F3 = [1 - T - y2, 1 - theta - y2],
F4 = [1 - T - y1, 1 - theta - y1]  (c split as a + (c - a), both pieces < theta; no other fragmentation needed).
Such an a exists iff for some l in {L0 = c - theta, r1, r2, r3, r4} (r_j = right end of F_j): L0 <= l < theta and, for
every j, p_j > l or r_j <= l (p_j = left end).  Each choice is a convex polygon in (y1, y2); the H-part is their union.
RIGOROUS UPPER BOUND for mu(J_H) = int dy1 dy2 / (y1 y2 c): strips y1 in [a1, b1]; for each polygon, each linear
constraint is loosened over the strip (superset of the projection onto y2); union of the y2-intervals; then
int <= (1/a1) * int dy2 / (y2 (1 - b1 - y2)) in closed form.  Doubles, endpoints widened by 1e-12, total inflated by
1e-9 [enclosure, modulo that floating-point margin].  Also prints a float midpoint estimate (exact test at strip
midpoints) and the superset J (as in li_pl_rig_u.py) for comparison.
UNIFORM VERSION (paper, Section 13.3): g is an interval [g0, g1].  Every constraint is u*y1 + v*y2 + w(g) > 0 with
u, v independent of g and w affine in g, so the union over g in [g0, g1] is covered by using max(w(g0), w(g1)).
The bound then holds for every g in [g0, g1].  (The midpoint float is evaluated at g1.)
usage: python3 li_J_exact_u.py <g0> <g1> <n1>"""
import sys, math, itertools
from fractions import Fraction as Fr
g0 = Fr(sys.argv[1]); g1 = Fr(sys.argv[2]); n1 = int(sys.argv[3]); g = '[%s, %s]' % (g0, g1)
def params(gg): return float((1 + gg) / 3), float((1 - gg) / 2), float((1 - 5 * gg) / 6)
EPS = 1e-12
def build(th, T, nu):
    def sub(A, B): return (A[0] - B[0], A[1] - B[1], A[2] - B[2])
    L0 = (-1.0, -1.0, 1 - th)
    p = [(-1.0, 0.0, th), (0.0, -1.0, th), (0.0, -1.0, 1 - T), (-1.0, 0.0, 1 - T)]
    r = [(-1.0, 0.0, T), (0.0, -1.0, T), (0.0, -1.0, 1 - th), (-1.0, 0.0, 1 - th)]
    TH = (0.0, 0.0, th)
    base = [(1.0, 0.0, -nu), (-1.0, 1.0, 0.0), (0.0, -1.0, th), (-1.0, -1.0, 1 - T), (1.0, 1.0, -0.5)]
    out = []
    for l in [L0] + r:
        for choice in itertools.product((0, 1), repeat=4):
            cons = base + [sub(TH, l), sub(l, L0)]
            for j, ch in enumerate(choice):
                cons.append(sub(p[j], l) if ch == 0 else sub(l, r[j]))
            out.append(cons)
    return out
PA = build(*params(g0)); PB = build(*params(g1))
polys = []
for ca, cb in zip(PA, PB):
    cons = []
    for (u, v, wa), (u2, v2, wb) in zip(ca, cb):
        assert u == u2 and v == v2
        cons.append((u, v, max(wa, wb)))
    polys.append(cons)
polys_mid = PB
th, T, nu = params(g1); nu = min(params(g0)[2], nu); th = max(params(g0)[0], th)
def y2_range(cons, a1, b1):
    lo, hi = -1.0, 2.0
    for u, v, w in cons:
        if v == 0.0:
            if max(u * a1 + w, u * b1 + w) < -EPS: return None
            continue
        b_a = (-w - u * a1) / v; b_b = (-w - u * b1) / v
        if v > 0: lo = max(lo, min(b_a, b_b))     # y2 >= (-w - u y1)/v, loosest over the strip
        else: hi = min(hi, max(b_a, b_b))         # y2 <= (-w - u y1)/v
    lo -= EPS; hi += EPS
    return (lo, hi) if lo < hi else None
def y2_exact(cons, y1):
    lo, hi = -1.0, 2.0
    for u, v, w in cons:
        if v == 0.0:
            if u * y1 + w < 0: return None
            continue
        b = (-w - u * y1) / v
        if v > 0: lo = max(lo, b)
        else: hi = min(hi, b)
    return (lo, hi) if lo < hi else None
def merge(iv):
    iv.sort(); out = []
    for a, b in iv:
        if out and a <= out[-1][1]: out[-1] = (out[-1][0], max(out[-1][1], b))
        else: out.append((a, b))
    return out
def Fint(K, lo, hi):
    lo = max(lo, 1e-300)
    if hi <= lo: return 0.0
    assert hi < K
    return (math.log(hi / (K - hi)) - math.log(lo / (K - lo))) / K
h = (th - nu) / n1; up = 0.0; mid = 0.0; supJ = 0.0
for i in range(n1):
    a1 = nu + i * h; b1 = a1 + h; m = a1 + h / 2
    ivs = [rg for rg in (y2_range(c, a1, b1) for c in polys) if rg]
    for lo, hi in merge(ivs):
        lo = max(lo, nu); hi = min(hi, th)
        if hi > lo: up += h * Fint(1 - b1, lo, hi) / a1
    ive = [rg for rg in (y2_exact(c, m) for c in polys_mid) if rg]
    for lo, hi in merge(ive):
        mid += h * Fint(1 - m, lo, hi) / m
    lo = max(m, 0.5 - m); hi = min(th, 1 - T - m)          # superset J (li_pl_value.py), midpoint
    if hi > lo: supJ += h * Fint(1 - m, lo, hi) / m
up *= 1 + 1e-9
print('g', g, 'n1', n1, ' J_H <= %.7f (rigorous upper sum)   J_H ~ %.7f (midpoint float)   superset J ~ %.7f (midpoint)' % (up, mid, supJ))
