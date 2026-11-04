# SPDX-License-Identifier: Apache-2.0
# Copyright 2026 Jacob Sussman
"""Jacob Sussman, 28 Oct 2026 (written with the help of AI agents).  Exact branch-and-bound (Fractions): are there d-dimensional vectors in FM's set H at
X. Li's clue triple P_g = ((2-g)/3, (1+g)/3, (1-5g)/6), for g in [g0, g1]?
A vector x = (x_1 <= ... <= x_d), sum 1, all x_i >= nu(g), every proper sub-sum outside [theta, T] and outside
[1-T, 1-theta] (theta = (1+g)/3, T = (1-g)/2).  (H is a subset of these: membership in C(R) is an extra condition.)
For d >= 7 a C-sized part (in (T, 1-T)) or a part >= 1-theta is impossible (T + 6 nu > 1, 1-theta + 6nu > 1 for g < 1/11),
so the search box is x_i in [nu, theta).  A box is discarded when one of these holds for every point of it
(interval arithmetic, exact): some x_i < nu(g); ordering impossible; some proper sub-sum lies inside a window for every
g in the box (intersection of the windows over the g-range).  Otherwise bisect the widest coordinate (or g).
Prints 'EMPTY' if every box is discarded (a proof that no such vector exists for g in [g0, g1]) [checked by computer],
or the undecided boxes when the budget runs out.
MEASURE MODE (this copy): boxes are not split below width W0; the surviving boxes cover the feasible set, and
sum over them of vol * sup(1/(x_1...x_d)) is a rigorous UPPER bound for mu of the d-dimensional vectors with these
properties (H_d is contained in this set) [checked by computer; exact rationals].
usage: python3 bb_measure.py <d> <g0> <g1> <W0 as 1/k>"""
import sys, itertools
from fractions import Fraction as Fr
d = int(sys.argv[1]); g0 = Fr(sys.argv[2]); g1 = Fr(sys.argv[3]); W0 = Fr(sys.argv[4]); MAXB = 10 ** 9
th = lambda g: (1 + g) / 3
Tf = lambda g: (1 - g) / 2
nuf = lambda g: (1 - 5 * g) / 6
subsets = [I for r in range(1, d) for I in itertools.combinations(range(d), r)]
# a subset containing index d-1 is evaluated through its complement (which lies in 0..d-2)
sub_free = [(I, d - 1 in I, tuple(j for j in range(d - 1) if j not in I)) for I in subsets]
def infeasible(lo, hi, ga, gb):
    nu_min = nuf(gb)                       # nu is decreasing in g: smallest admissible part over the g-range
    xl = 1 - sum(hi); xh = 1 - sum(lo)     # range of x_d
    LO = lo + [xl]; HI = hi + [xh]
    for i in range(d):
        if HI[i] < nu_min: return True
    for i in range(d - 1):
        if LO[i] > HI[i + 1]: return True
    a, b = th(gb), Tf(gb)                  # intersection of the windows [theta(g), T(g)] over g in [ga, gb]
    if a > b: return False
    a2, b2 = 1 - b, 1 - a
    for I, has_last, comp in sub_free:
        if has_last:
            L = 1 - sum(hi[j] for j in comp); U = 1 - sum(lo[j] for j in comp)
        else:
            L = sum(lo[j] for j in I); U = sum(hi[j] for j in I)
        if (a <= L and U <= b) or (a2 <= L and U <= b2): return True
    return False
def tighten(lo, hi):
    lo = lo[:]; hi = hi[:]
    for i in range(1, d - 1): lo[i] = max(lo[i], lo[i - 1])
    for i in range(d - 3, -1, -1): hi[i] = min(hi[i], hi[i + 1])
    return lo, hi
stack = [([nuf(g1)] * (d - 1), [th(g1)] * (d - 1), g0, g1)]
nb = 0; undecided = []
while stack:
    lo, hi, ga, gb = stack.pop(); nb += 1
    lo, hi = tighten(lo, hi)
    if any(l > h for l, h in zip(lo, hi)): continue
    if infeasible(lo, hi, ga, gb): continue
    w = [h - l for l, h in zip(lo, hi)]; k = max(range(d - 1), key=lambda i: w[i])
    if w[k] <= W0:
        undecided.append((lo, hi, ga, gb)); continue
    if (gb - ga) * 4 > w[k]:               # split g when its range is comparable to the widest coordinate
        gm = (ga + gb) / 2; stack.append((lo, hi, ga, gm)); stack.append((lo, hi, gm, gb)); continue
    m = (lo[k] + hi[k]) / 2
    h1 = hi[:]; h1[k] = m; l2 = lo[:]; l2[k] = m
    stack.append((lo, h1, ga, gb)); stack.append((l2, hi, ga, gb))
bound = Fr(0)
for lo, hi, ga, gb in undecided:
    vol = Fr(1)
    for l, h in zip(lo, hi): vol *= (h - l)
    xd_lo = max(1 - sum(hi), nuf(gb))
    den = xd_lo
    for l in lo: den *= max(l, nuf(gb))
    bound += vol / den
print('d', d, 'g in [%s, %s]' % (g0, g1), 'W0', W0, 'boxes', nb, 'surviving', len(undecided), 'mu upper bound <= %.6e' % float(bound))
