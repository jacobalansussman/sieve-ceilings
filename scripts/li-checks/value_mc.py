#!/usr/bin/env python3
# SPDX-License-Identifier: Apache-2.0
# Copyright 2026 Jacob Sussman
"""Checker's own Monte Carlo check of the patched Legendre sieve at g (not the code in scripts/).

F(x) = sum over subvectors y of g(y), with g computed from the definition in the paper, Section 13.3:
  g(empty) = 1; g(y) = (-1)^dim y if |y| < 1/2 (and -1 if |y| = 1/2, dim odd);
  g(y) = -3/2 if dim y = 3, all parts < 1 - 2 theta, 1/2 < |y| < 1 - T; else 0.
For k = 3..6 it samples x uniformly on {x_i >= nu, sum 1}, keeps x in S (no proper subsum in W or W'),
records max F (the (H) condition needs F <= 0), and estimates int_{S_k sorted} F / prod x  and  mu(S_k).
For k = 4 it also estimates Q_H: the (s,s,s,c) vectors that are in C(R) (c split into a, c-a, both < theta,
no proper subsum of (s1,s2,s3,a,c-a) in W or W'; two pieces suffice: Lemma L2, paper, Section 13.3).
usage: value_mc.py <g fraction> <samples per k> <seed>
"""
import sys, random, math
from fractions import Fraction as Fr
from itertools import combinations

g = float(Fr(sys.argv[1])); M = int(sys.argv[2]); random.seed(int(sys.argv[3]))
th, T, nu = (1 + g) / 3, (1 - g) / 2, (1 - 5 * g) / 6
S_ = 1 - 2 * th


def inW(s):
    return (th <= s <= T) or (1 - T <= s <= 1 - th)


def gw(y):
    d = len(y); s = sum(y)
    if d == 0:
        return 1.0
    if s < 0.5:
        return (-1.0) ** d
    if s == 0.5:
        return -1.0 if d % 2 else 0.0
    if d == 3 and max(y) < S_ and 0.5 < s < 1 - T:
        return -1.5
    return 0.0


def F(x):
    k = len(x); tot = 0.0
    for r in range(0, k + 1):
        for A in combinations(range(k), r):
            tot += gw([x[i] for i in A])
    return tot


def inS(x):
    k = len(x)
    for r in range(1, k):
        for A in combinations(range(k), r):
            if inW(sum(x[i] for i in A)):
                return False
    return True


def sssc_in_H(x):
    s = x[:3]; c = x[3]
    lo, hi = c - th, th
    if hi <= lo:
        return False
    forb = []
    for r in range(0, 4):
        for B in combinations(range(3), r):
            sb = sum(s[i] for i in B)
            for (L, U) in ((th, T), (1 - T, 1 - th)):
                forb.append((L - sb, U - sb))                 # sb + a in [L,U]
                forb.append((c - U + sb, c - L + sb))         # sb + c - a in [L,U]
    forb.sort()
    # is (lo, hi) covered by the union of closed intervals?
    cur = lo
    for (L, U) in forb:
        if U < cur:
            continue
        if L > cur:
            return True          # gap (cur, min(L, hi)) uncovered
        cur = max(cur, U)
        if cur >= hi:
            return False
    return cur < hi


print("g=%s  theta=%.6f T=%.6f nu=%.6f  samples/k=%d" % (sys.argv[1], th, T, nu, M))
for k in (3, 4, 5, 6):
    slack = 1 - k * nu
    if slack <= 0:
        continue
    vol = slack ** (k - 1) / math.factorial(k - 1) / math.factorial(k)   # sorted region volume in x1..x_{k-1}
    sF = sF2 = sMu = 0.0; nS = 0; maxF = -1e9; QS = QH = 0.0; argmax = None
    for _ in range(M):
        e = [random.expovariate(1.0) for _ in range(k)]
        se = sum(e)
        x = sorted(nu + slack * v / se for v in e)
        if not inS(x):
            continue
        nS += 1
        f = F(x)
        if f > maxF:
            maxF, argmax = f, x
        w = 1.0
        for v in x:
            w *= v
        w = 1.0 / w
        sF += f * w; sF2 += (f * w) ** 2; sMu += w
        if k == 4 and max(x[:3]) < S_ and T < x[3] < 0.5:
            QS += w
            if sssc_in_H(x):
                QH += w
    est = lambda s: vol * s / M
    sd = vol * math.sqrt(max(sF2 / M - (sF / M) ** 2, 0) / M)
    print("k=%d: hits in S %d/%d; max F = %.3f at %s" % (k, nS, M, maxF, [round(v, 4) for v in argmax] if argmax else None))
    print("      int_S F/prod = %.6f (+- %.6f)   mu(S_k) = %.6e" % (est(sF), sd, est(sMu)))
    if k == 4:
        print("      Q_S (s,s,s,c in S) = %.6f   Q_H (also in C(R)) = %.6f" % (est(QS), est(QH)))
