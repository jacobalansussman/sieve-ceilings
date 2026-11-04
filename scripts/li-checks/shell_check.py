#!/usr/bin/env python3
# SPDX-License-Identifier: Apache-2.0
# Copyright 2026 Jacob Sussman
"""Does (1*g)(v) <= 0 survive on the 'shell' (sum of v = 1 + e, e = O(1/log X)) when v(I) is
normalised by log x with x = X^3 fixed (as the bridge's Type I step needs) and 'invisible' means only
'no proper sub-sum in W = [theta, T]'?  Random search near the critical hyperplanes.
Usage: python3 -I shell_check.py <tau> <e> <trials> <seed>"""
import sys, random, itertools
from fractions import Fraction as Fr
t = float(Fr(sys.argv[1])); e = float(sys.argv[2]); M = int(sys.argv[3]); rng = random.Random(int(sys.argv[4]))
th, T, nu = (1 + t) / 3, (1 - t) / 2, (1 - 5 * t) / 6
def g(sub):
    d = len(sub)
    if d == 0: return 1.0
    s = sum(sub)
    if s < 0.5: return (-1.0) ** d
    if d == 3 and all(p < 1 - 2 * th for p in sub) and 0.5 < s < 1 - T: return -1.5
    return 0.0
def F(x): return sum(g(c) for r in range(len(x) + 1) for c in itertools.combinations(x, r))
def invisible(x):
    return not any(th <= sum(c) <= T for r in range(1, len(x)) for c in itertools.combinations(x, r))
worst = (-99, None); npos = 0; ninv = 0
for _ in range(M):
    k = rng.choice((2, 3, 4, 5, 6))
    tot = 1 + e
    free = tot - k * nu
    if free <= 0: continue
    w = [rng.expovariate(1) for _ in range(k)]; sw = sum(w)
    x = [nu + free * wi / sw for wi in w]
    # push one sub-sum onto a critical value (1/2, 1-T, 1-th, th, T) with a random small offset
    if rng.random() < 0.7:
        r = rng.randint(1, k - 1); idx = rng.sample(range(k), r)
        target = rng.choice((0.5, 1 - T, 1 - th, th, T)) + rng.uniform(-2 * abs(e) - 1e-4, 2 * abs(e) + 1e-4)
        cur = sum(x[i] for i in idx)
        rest = [i for i in range(k) if i not in idx]
        delta = target - cur
        ok = True
        for i in idx: x[i] += delta / r
        for i in rest: x[i] -= delta / len(rest)
        if min(x) < nu: continue
    x = tuple(sorted(x))
    if not invisible(x): continue
    ninv += 1
    f = F(x)
    if f > 0:
        npos += 1
        if f > worst[0]: worst = (f, x)
print(f"tau={t:.5f} e={e}: invisible samples {ninv}, with F > 0: {npos}; worst {worst}")
