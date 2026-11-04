#!/usr/bin/env python3
# SPDX-License-Identifier: Apache-2.0
# Copyright 2026 Jacob Sussman
"""Checker's own strip integrator for the two big pieces of the patched-Legendre value (not the code in scripts/).

  I3  = int dy1 dy2 / (y1 y2 c),  c = 1-y1-y2,  over  y1 <= y2 <= c < theta          (m.m.m triples, in R)
  J_H = same integrand over  nu <= y1 <= y2 < theta, T < c < 1/2, and the 2-piece condition of the lemma
        (exists a in (c-theta, theta) with y1+a, y1+c-a, y2+a, y2+c-a all outside W = [theta, T]).

The 2-piece condition is turned into a union of polygons by the "left end of an uncovered gap" rule: an uncovered
a exists iff some candidate p in {c-theta, r_1..r_4} (r_j = right end of forbidden interval F_j) satisfies
c-theta <= p < theta and, for every j, p < l_j or p >= r_j.  Each choice (candidate, side for each j) is a polygon.
Upper bound: for a strip y1 in [a,b], each polygon's y2-range is loosened to [max_k min_strip lower_k,
min_k max_strip upper_k]; the union over polygons is integrated in closed form with the integrand's sup over the
strip, 1/(a y2 (1-a-y2)) (y1*c is increasing in y1 because c - y1 > 0 on these regions).  Intervals are padded
outward by 1e-12 and the total is inflated by 1e-9 (relative) for float rounding.
Float estimate: the exact y2-set at the strip midpoint, integrand at the midpoint (midpoint rule).
usage: strips.py <g as fraction> <nstrips>
"""
import sys, math
from fractions import Fraction as Fr
from itertools import product

g = float(Fr(sys.argv[1])); NS = int(sys.argv[2])
th, T, nu = (1 + g) / 3, (1 - g) / 2, (1 - 5 * g) / 6

# affine function: (c0, c1, c2) = c0 + c1*y1 + c2*y2 ; constraint means f >= 0 (strictness irrelevant for measure)
def A(c0, c1, c2): return (c0, c1, c2)
def sub(f, h): return (f[0] - h[0], f[1] - h[1], f[2] - h[2])

C = A(1, -1, -1)                        # c
dom_J = [A(-nu, 1, 0),                  # y1 >= nu
         A(0, -1, 1),                   # y2 >= y1
         A(th, 0, -1),                  # y2 <= theta
         sub(C, A(T, 0, 0)),            # c >= T
         sub(A(0.5, 0, 0), C)]          # c <= 1/2
p0 = sub(C, A(th, 0, 0))                # c - theta
ls = [A(th, -1, 0), A(th, 0, -1), A(1 - T, 0, -1), A(1 - T, -1, 0)]
rs = [A(T, -1, 0), A(T, 0, -1), A(1 - th, 0, -1), A(1 - th, -1, 0)]
polys_J = []
for cand in [p0] + rs:
    base = dom_J + [sub(cand, p0), sub(A(th, 0, 0), cand)]
    for sides in product((0, 1), repeat=4):
        P = list(base)
        for j, sd in enumerate(sides):
            if sd == 0:
                P.append(sub(ls[j], cand))      # p < l_j
            else:
                P.append(sub(cand, rs[j]))      # p >= r_j
        polys_J.append(P)

poly_I3 = [A(0, -1, 1),                 # y2 >= y1
           sub(C, A(0, 0, 1)),          # c >= y2
           sub(A(th, 0, 0), C)]         # c <= theta


def interval_strip(P, a, b):
    """superset of union over y1 in [a,b] of {y2 : P}; returns (lo, hi) or None"""
    lo, hi = -1e9, 1e9
    for (c0, c1, c2) in P:
        if c2 == 0:
            if max(c0 + c1 * a, c0 + c1 * b) < 0:
                return None
            continue
        # c0 + c1 y1 + c2 y2 >= 0
        va, vb = -(c0 + c1 * a) / c2, -(c0 + c1 * b) / c2
        if c2 > 0:
            lo = max(lo, min(va, vb))
        else:
            hi = min(hi, max(va, vb))
    if hi <= lo:
        return None
    return (lo - 1e-12, hi + 1e-12)


def interval_point(P, y1):
    return interval_strip(P, y1, y1)


def union(ivs):
    ivs = sorted(iv for iv in ivs if iv)
    out = []
    for lo, hi in ivs:
        if out and lo <= out[-1][1]:
            out[-1] = (out[-1][0], max(out[-1][1], hi))
        else:
            out.append((lo, hi))
    return out


def prim(y, Cc):  # int dy/(y (Cc - y)) = ln(y/(Cc-y))/Cc
    return math.log(y / (Cc - y)) / Cc


def strip_integral(polys, a, b, y1w):
    """(b-a) * int_{union} dy2 / (y1w y2 (1-y1w-y2)) with union = loosened (a<b) or exact (a==b)"""
    U = union(interval_strip(P, a, b) for P in polys)
    Cc = 1 - y1w
    tot = 0.0
    for lo, hi in U:
        lo = max(lo, 1e-9); hi = min(hi, Cc - 1e-9)
        if hi > lo:
            tot += prim(hi, Cc) - prim(lo, Cc)
    return tot / y1w


def run(polys, y1lo, y1hi):
    h = (y1hi - y1lo) / NS
    up = fl = 0.0
    for i in range(NS):
        a, b = y1lo + i * h, y1lo + (i + 1) * h
        up += h * strip_integral(polys, a, b, a)
        m = (a + b) / 2
        fl += h * strip_integral(polys, m, m, m)
    return up * (1 + 1e-9), fl


I3u, I3f = run([poly_I3], 1 - 2 * th, 1 / 3 + 1e-12)
JHu, JHf = run(polys_J, nu, 0.5)
# superset J (no 2-piece condition) for comparison with the 0.1204 of scripts/li_pl_rig_u.py
Jsu, Jsf = run([dom_J], nu, 0.5)
print("g=%s nstrips=%d" % (sys.argv[1], NS))
print("  I3  <= %.7f   (midpoint float %.7f)" % (I3u, I3f))
print("  J_H <= %.7f   (midpoint float %.7f)" % (JHu, JHf))
print("  J superset <= %.7f   (float %.7f)" % (Jsu, Jsf))
print("  dims<=3 cost 2(I3+J_H) <= %.7f" % (2 * (I3u + JHu)))
