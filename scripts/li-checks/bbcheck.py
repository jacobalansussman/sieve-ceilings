#!/usr/bin/env python3
# SPDX-License-Identifier: Apache-2.0
# Copyright 2026 Jacob Sussman
"""Checker's own exact branch-and-bound for the set S_k of k-part vectors of H_over(P_tau) (paper, Section 13.3; the
parameter called g here is the paper's tau) (not scripts/bb.py).

S_k(g) = { x in R^k sorted, x_i >= nu(g), sum x = 1, no proper subsum in W = [theta, T] or W' = [1-T, 1-theta] },
theta = (1+g)/3, T = (1-g)/2, nu = (1-5g)/6.

Boxes live in (g, x_1..x_{k-1}); x_k = 1 - sum.  All arithmetic in Fractions.  A box is discarded only if
every point of it is outside S_k (or outside the extra shape), by one of these sufficient tests:
  * x_i < nu(g) everywhere; sortedness violated everywhere;
  * some nonempty A subset [k-1] has its sum in W everywhere or in W' everywhere
    (subsets containing x_k are complements of these, so they are covered);
  * shape test (optional).
Modes:
  empty  k g_lo g_hi [maxboxes]        -> prints EMPTY if every box is discarded
  measure k g_lo g_hi wmin [shape]     -> rigorous upper bound of int_{S_k (union over g)} dx/(x_1...x_k)
                                          (dx = dx_1...dx_{k-1}); boxes of width < wmin are counted whole with
                                          sup of the integrand.  shape 'sssc' restricts k=4 to three s-parts
                                          (< 1-2theta) and x_4 in (T, 1/2).
Initial box: x_1..x_{k-1} in [nu(g_hi), theta(g_hi)]; x_k = 1 - sum is NOT bounded above.
Why x_1..x_{k-1} < theta: a part >= theta must lie above T (W is forbidden), and two parts above T leave
1 - 2T = g < 2 nu for the rest when k >= 4, so at most the largest part x_k is >= theta.
(For k >= 7 even x_k < theta, since T + 6 nu > 1 for g < 1/11; for k = 5 (g > 1/23) and k = 6 (g > 1/14) x_k can
exceed T, which is why x_k is left free.)  For shape 'sssc' the three s-parts are boxed in [nu, 1-2theta].
"""
import sys
from fractions import Fraction as Fr


def th(g): return (1 + g) / 3
def TT(g): return (1 - g) / 2
def nu(g): return (1 - 5 * g) / 6


def sums_lohi(lo, hi):
    m = len(lo)
    SL = [Fr(0)] * (1 << m)
    SH = [Fr(0)] * (1 << m)
    for mask in range(1, 1 << m):
        b = (mask & -mask).bit_length() - 1
        prev = mask & (mask - 1)
        SL[mask] = SL[prev] + lo[b]
        SH[mask] = SH[prev] + hi[b]
    return SL, SH


def discard(box, k, shape):
    glo, ghi = box[0]
    lo = [b[0] for b in box[1:]]
    hi = [b[1] for b in box[1:]]
    m = k - 1
    sL, sH = sum(lo), sum(hi)
    xk_lo, xk_hi = 1 - sH, 1 - sL
    nmin = nu(ghi)                      # min over g of nu
    for i in range(m):
        if hi[i] < nmin:
            return True
    if xk_hi < nmin:
        return True
    for i in range(m - 1):
        if lo[i] > hi[i + 1]:
            return True
    if lo[m - 1] > xk_hi:
        return True
    if shape == 'sssc':
        # s-part: x < 1 - 2 theta(g) for some g in box  -> discard if x_lo >= max_g(1-2theta) = 1-2theta(glo)
        for i in range(3):
            if lo[i] >= 1 - 2 * th(glo):
                return True
        # x4 in (T(g), 1/2): discard if x4_hi <= min_g T = T(ghi) or x4_lo >= 1/2
        if xk_hi <= TT(ghi) or xk_lo >= Fr(1, 2):
            return True
    SL, SH = sums_lohi(lo, hi)
    tmax, Tmin = th(ghi), TT(ghi)              # in W for all g: s_lo >= theta(ghi), s_hi <= T(ghi)
    wlo, whi = (1 + ghi) / 2, (2 - ghi) / 3     # in W' for all g: s_lo >= (1+ghi)/2, s_hi <= (2-ghi)/3
    for mask in range(1, 1 << m):
        a, b = SL[mask], SH[mask]
        if a >= tmax and b <= Tmin:
            return True
        if a >= wlo and b <= whi:
            return True
    return False


def init_box(k, glo, ghi, shape):
    if shape == 'sssc':
        xs = [(nu(ghi), 1 - 2 * th(glo))] * 3
    else:
        xs = [(nu(ghi), th(glo) if th(glo) > th(ghi) else th(ghi))] * (k - 1)
    return [(glo, ghi)] + list(xs)


def split(box):
    j = max(range(len(box)), key=lambda i: box[i][1] - box[i][0])
    a, b = box[j]
    mid = (a + b) / 2
    b1 = list(box); b1[j] = (a, mid)
    b2 = list(box); b2[j] = (mid, b)
    return b1, b2


def run_empty(k, glo, ghi, maxboxes=10 ** 6):
    stack = [init_box(k, glo, ghi, None)]
    n = 0
    while stack:
        box = stack.pop()
        n += 1
        if n > maxboxes:
            return 'UNDECIDED', n
        if discard(box, k, None):
            continue
        stack.extend(split(box))
    return 'EMPTY', n


def run_measure(k, glo, ghi, wmin, shape=None, tighten=True, x1range=None):
    b0 = init_box(k, glo, ghi, shape)
    if x1range is not None:          # restrict x_1 to a sub-interval (to split a long run into chunks)
        a, b = x1range
        b0[1] = (max(b0[1][0], a), min(b0[1][1], b))
    stack = [b0]
    if glo == ghi:
        pass
    tot = Fr(0)
    n = kept = 0
    while stack:
        box = stack.pop()
        n += 1
        if tighten:
            # sound: on sorted points x_i >= x_{i-1} >= lo_{i-1} and x_i <= x_{i+1} <= hi_{i+1}
            lo = [b[0] for b in box[1:]]; hi = [b[1] for b in box[1:]]
            for i in range(1, len(lo)):
                lo[i] = max(lo[i], lo[i - 1])
            for i in range(len(hi) - 2, -1, -1):
                hi[i] = min(hi[i], hi[i + 1])
            if any(l > h for l, h in zip(lo, hi)):
                continue
            box = [box[0]] + list(zip(lo, hi))
        if discard(box, k, shape):
            continue
        widths = [b[1] - b[0] for b in box[1:]]
        if max(widths) <= wmin:
            lo = [b[0] for b in box[1:]]
            hi = [b[1] for b in box[1:]]
            xk_lo = 1 - sum(hi)
            nlo = nu(box[0][1])
            ls = [max(l, nlo) for l in lo] + [max(xk_lo, nlo)]
            p = Fr(1)
            for v in ls:
                p *= v
            vol = Fr(1)
            for w in widths:
                vol *= w
            t = vol / p
            # round each box term UP to a multiple of 2^-64 (exact, keeps denominators small)
            tot += Fr(t.numerator * 2 ** 64 // t.denominator + 1, 2 ** 64)
            kept += 1
            continue
        # split only x-dimensions (g is a parameter interval here)
        j = 1 + max(range(len(widths)), key=lambda i: widths[i])
        a, b = box[j]
        mid = (a + b) / 2
        b1 = list(box); b1[j] = (a, mid)
        b2 = list(box); b2[j] = (mid, b)
        stack.extend([b1, b2])
    return tot, n, kept


if __name__ == '__main__':
    mode = sys.argv[1]
    k = int(sys.argv[2])
    glo, ghi = Fr(sys.argv[3]), Fr(sys.argv[4])
    if mode == 'empty':
        r, n = run_empty(k, glo, ghi)
        print('k=%d g in [%s, %s]: %s after %d boxes' % (k, glo, ghi, r, n))
    else:
        wmin = Fr(sys.argv[5])
        shape = sys.argv[6] if len(sys.argv) > 6 and sys.argv[6] != 'none' else None
        x1r = (Fr(sys.argv[7]), Fr(sys.argv[8])) if len(sys.argv) > 8 else None
        tot, n, kept = run_measure(k, glo, ghi, wmin, shape, x1range=x1r)
        if x1r:
            print('  (x1 restricted to [%s, %s])' % x1r)
        print('k=%d g in [%s, %s] wmin=%s shape=%s: measure <= %.9e (rounded up: %d / 2^64) boxes %d kept %d'
              % (k, glo, ghi, wmin, shape, float(tot) * (1 + 1e-15), -((-tot.numerator * 2 ** 64) // tot.denominator), n, kept))
