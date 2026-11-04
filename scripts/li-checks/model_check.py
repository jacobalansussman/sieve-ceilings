#!/usr/bin/env python3
# SPDX-License-Identifier: Apache-2.0
# Copyright 2026 Jacob Sussman
"""Independent checks of the in-model patched Legendre sieve (paper, Section 13.3) at P_tau.

Written on 29 Oct 2026 by a second AI checking agent from the definitions in the paper and FM Def. 4.3/4.5
(Jacob Sussman). Does not import or copy the other programs here.

Modes
  grid  <tau> <N> <kmax>   exact integer-grid test of (1*g) <= 0 on S_k (all sorted grid vectors, sum exactly 1,
                           parts multiples of 1/N), including vectors ON the closed boundaries; reports max F and
                           the number of grid points of S_k (k = 7..9 should have none).
  value <tau> <n_outer> <mc> <seed>   float value: tier 1 = 1 + sum_k int_{S_k} F dmu, tier 2 = tier 1 + 2 mu(J \\ C(R)).
                           k = 3 by 1-D quadrature with the inner integral in closed form; J_H by a 2-D midpoint
                           rule with an exact two-piece test; k = 4, 5, 6 by Monte Carlo (uniform on the simplex).
  frag  <tau> <trials> <seed>   random search for a 3- or 4-piece fragmentation of c that puts (y1,y2,c) in C(R)
                           when no 2-piece fragmentation does (would refute the two-piece lemma).
"""
import sys, math, random, itertools
from fractions import Fraction as Fr


def params(t):
    th = (1 + t) / 3
    T = (1 - t) / 2
    nu = (1 - 5 * t) / 6
    return th, T, nu


# ---------- exact integer version (all quantities scaled by N; tau rational) ----------

def make_exact(tau, N):
    th = (1 + tau) / 3 * N
    T = (1 - tau) / 2 * N
    nu = (1 - 5 * tau) / 6 * N
    return th, T, nu


def g_exact(sub, N, th, T, nu):
    """weight g(y) times 2 (integer), sub = tuple of integer parts (scaled by N)."""
    d = len(sub)
    if d == 0:
        return 2
    s = sum(sub)
    two_s = 2 * s
    if two_s < N:
        return 2 * (-1) ** d
    if two_s == N:
        return -2 if d % 2 == 1 else 0
    if d == 3 and all(p < N - 2 * th for p in sub) and two_s > N and s < N - T:
        return -3
    return 0


def in_S_exact(x, N, th, T, nu):
    k = len(x)
    if any(p < nu for p in x):
        return False
    for r in range(1, k):
        for c in itertools.combinations(range(k), r):
            s = sum(x[i] for i in c)
            if th <= s <= T or N - T <= s <= N - th:
                return False
    return True


def F_exact(x, N, th, T, nu):
    k = len(x)
    tot = 0
    for r in range(0, k + 1):
        for c in itertools.combinations(range(k), r):
            tot += g_exact(tuple(x[i] for i in c), N, th, T, nu)
    return Fr(tot, 2)


def partitions_sorted(n, k, lo):
    """non-decreasing k-tuples of integers >= lo summing to n"""
    if k == 1:
        if n >= lo:
            yield (n,)
        return
    for first in range(lo, n // k + 1):
        for rest in partitions_sorted(n - first, k - 1, first):
            yield (first,) + rest


def grid_mode(tau, N, kmax):
    th, T, nu = make_exact(tau, N)
    lo = math.ceil(nu)
    print(f"grid: tau={tau} N={N}  theta*N={float(th):.3f} T*N={float(T):.3f} nu*N={float(nu):.3f}")
    for k in range(2, kmax + 1):
        cnt = 0
        npts = 0
        fmax = None
        fmin = None
        argmax = None
        for x in partitions_sorted(N, k, lo):
            npts += 1
            if not in_S_exact(x, N, th, T, nu):
                continue
            cnt += 1
            f = F_exact(x, N, th, T, nu)
            if fmax is None or f > fmax:
                fmax, argmax = f, x
            if fmin is None or f < fmin:
                fmin = f
        print(f"  k={k}: grid vectors {npts}, in S {cnt}, max F {fmax} at {argmax}, min F {fmin}")


# ---------- float version ----------

def g_float(sub, th, T, nu, tol=0.0):
    d = len(sub)
    if d == 0:
        return 1.0
    s = sum(sub)
    if s < 0.5:
        return (-1.0) ** d
    if d == 3 and all(p < 1 - 2 * th for p in sub) and 0.5 < s < 1 - T:
        return -1.5
    return 0.0


def F_float(x, th, T, nu):
    k = len(x)
    tot = 0.0
    for r in range(0, k + 1):
        for c in itertools.combinations(x, r):
            tot += g_float(c, th, T, nu)
    return tot


def in_S_float(x, th, T, nu):
    k = len(x)
    if min(x) < nu:
        return False
    for r in range(1, k):
        for c in itertools.combinations(x, r):
            s = sum(c)
            if th <= s <= T or 1 - T <= s <= 1 - th:
                return False
    return True


def two_piece_ok(y1, y2, c, th, T):
    """exists a in (c - th, th) with y1+a, y1+c-a, y2+a, y2+c-a all outside [th, T]"""
    lo, hi = max(c - th, 0.0), min(th, c)
    if hi <= lo:
        return False
    bad = []
    for y in (y1, y2):
        bad.append((th - y, T - y))          # y + a in W
        bad.append((c + y - T, c + y - th))  # y + c - a in W
    bad.sort()
    cur = lo
    for (a, b) in bad:
        if a > cur and cur < hi:
            # gap (cur, min(a, hi)) is free
            if min(a, hi) > cur:
                return True
        cur = max(cur, b)
        if cur >= hi:
            return False
    return cur < hi


def k3_parts(t, n_outer):
    """I3 + J (F = -2 part of S_3) and J alone, by quadrature in a with closed-form inner integral in b."""
    th, T, nu = params(t)
    thr = [th, T, 1 - T, 1 - th, 0.5, nu, 1 - 2 * th]

    def inner(a):
        # b in [a, (1-a)/2], c = 1 - a - b >= b; integrand db / (a b c); need F = -2 class: all parts < 1/2, in S
        blo, bhi = a, (1 - a) / 2
        if bhi <= blo:
            return 0.0, 0.0
        bps = {blo, bhi}
        for t0 in thr:
            for b in (t0, 1 - a - t0, t0 - a, 1 - t0):
                if blo < b < bhi:
                    bps.add(b)
        bps = sorted(bps)
        tot = totJ = 0.0
        A = 1 - a
        for b0, b1 in zip(bps, bps[1:]):
            bm = 0.5 * (b0 + b1)
            cm = 1 - a - bm
            x = (a, bm, cm)
            if max(x) >= 0.5 or not in_S_float(x, th, T, nu):
                continue
            val = (math.log(b1 / (A - b1)) - math.log(b0 / (A - b0))) / A / a
            tot += val
            if T < cm < 0.5:
                totJ += val
        return tot, totJ

    lo, hi = nu, 1.0 / 3
    h = (hi - lo) / n_outer
    s = sJ = 0.0
    for i in range(n_outer):
        a = lo + (i + 0.5) * h
        v, vJ = inner(a)
        s += v; sJ += vJ
    return s * h, sJ * h


def JH_grid(t, n):
    """mu(J intersect C(R)) by 2-D midpoint rule over (y1, y2), y1 <= y2, two-piece test exact per point."""
    th, T, nu = params(t)
    # y1 in [nu, th), y2 in [y1, th), c = 1 - y1 - y2 in (T, 1/2)
    h = (th - nu) / n
    tot = totJ = 0.0
    for i in range(n):
        y1 = nu + (i + 0.5) * h
        for j in range(n):
            y2 = nu + (j + 0.5) * h
            if y2 < y1:
                continue
            c = 1 - y1 - y2
            if not (T < c < 0.5):
                continue
            w = 1.0 / (y1 * y2 * c)
            if y2 == y1:
                w *= 0.5
            totJ += w
            if two_piece_ok(y1, y2, c, th, T):
                tot += w
    return tot * h * h, totJ * h * h


def JH_quad(t, n_outer):
    """mu(J) and mu(J & C(R)) by quadrature in y1 with the y2-axis cut at every coincidence of the two-piece
    test's endpoints (each endpoint is affine in y2), so the test is constant on each piece; inner integral exact."""
    th, T, nu = params(t)
    tot = totJ = 0.0
    lo, hi = nu, th
    h = (hi - lo) / n_outer
    for i in range(n_outer):
        a = lo + (i + 0.5) * h
        A = 1 - a
        # y2 = b in [a, th), c = A - b in (T, 1/2)  =>  b in (A - 1/2, A - T)
        blo, bhi = max(a, A - 0.5), min(th, A - T)
        if bhi <= blo:
            continue
        # endpoints as (alpha, beta) meaning alpha + beta*b, with c = A - b
        E = [(th - a, 0.0), (T - a, 0.0), (th, -1.0), (T, -1.0),
             (A + a - T, -1.0), (A + a - th, -1.0), (A - T, 0.0), (A - th, 0.0),
             (A - th, -1.0), (th, 0.0)]
        bps = {blo, bhi}
        for (a1, b1), (a2, b2) in itertools.combinations(E, 2):
            if b1 != b2:
                bb = (a2 - a1) / (b1 - b2)
                if blo < bb < bhi:
                    bps.add(bb)
        bps = sorted(bps)
        for b0, b1_ in zip(bps, bps[1:]):
            bm = 0.5 * (b0 + b1_)
            val = (math.log(b1_ / (A - b1_)) - math.log(b0 / (A - b0))) / A / a
            totJ += val
            if two_piece_ok(a, bm, A - bm, th, T):
                tot += val
    return tot * h, totJ * h


def mc_k(t, k, M, rng):
    """int over sorted S_k of F dmu, by uniform sampling on {x_i >= nu, sum 1} (unsorted), divided by k!"""
    th, T, nu = params(t)
    free = 1 - k * nu
    if free <= 0:
        return 0.0, 0.0, 0
    vol = free ** (k - 1) / math.factorial(k - 1)
    s = s2 = 0.0
    hits = 0
    for _ in range(M):
        e = [-math.log(1.0 - rng.random()) for _ in range(k)]
        se = sum(e)
        x = tuple(nu + free * ei / se for ei in e)
        if not in_S_float(x, th, T, nu):
            continue
        hits += 1
        f = F_float(x, th, T, nu)
        if f == 0.0:
            continue
        w = f / math.prod(x)
        s += w; s2 += w * w
    mean = s / M
    var = max(s2 / M - mean * mean, 0.0) / M
    fac = vol / math.factorial(k)
    return mean * fac, math.sqrt(var) * fac, hits


def value_mode(t, n_outer, M, seed):
    rng = random.Random(seed)
    th, T, nu = params(t)
    k3, J = k3_parts(t, n_outer)
    I3 = k3 - J
    JH, Jg = JH_quad(t, n_outer)
    print(f"value: tau={t:.6f} theta={th:.6f} T={T:.6f} nu={nu:.6f}")
    print(f"  k=3 F=-2 class (I3 + J) = {k3:.7f};  J = {J:.7f};  I3 = {I3:.7f}   [quadrature, n_outer={n_outer}]")
    print(f"  J (2-D grid) = {Jg:.6f};  J_H = mu(J & C(R)) = {JH:.6f};  J - J_H = {Jg - JH:.6f}   [quadrature in y1, exact pieces in y2]")
    tot = 1 - 2 * k3
    for k in (4, 5, 6):
        v, e, hits = mc_k(t, k, M, rng)
        print(f"  k={k}: int_S F dmu = {v:.7f} +- {e:.7f}  (hits in S: {hits} of {M})")
        tot += v
    for k in (7, 8, 9):
        v, e, hits = mc_k(t, k, M // 4, rng)
        print(f"  k={k}: hits in S: {hits} of {M // 4}")
    print(f"  tier 1 (float) = {tot:.5f};  tier 2 (float) = tier 1 + 2(J - J_H) = {tot + 2 * (Jg - JH):.5f}")


def frag_mode(t, trials, seed):
    """Search: random (y1,y2,c) in J with no 2-piece split; try random splits of c into 3 or 4 pieces and of
    y1, y2 into 1-2 pieces; report any r in R found (that would refute the two-piece lemma)."""
    rng = random.Random(seed)
    th, T, nu = params(t)

    def in_R(r):
        if any(p <= 0 or p >= th for p in r):
            return False
        k = len(r)
        for q in range(1, k):
            for cmb in itertools.combinations(r, q):
                s = sum(cmb)
                if th <= s <= T:
                    return False
        return True

    found = tested = 0
    n2 = 0
    for _ in range(trials):
        y1 = rng.uniform(nu, th); y2 = rng.uniform(nu, th)
        if y2 < y1:
            y1, y2 = y2, y1
        c = 1 - y1 - y2
        if not (T < c < 0.5):
            continue
        tested += 1
        ok2 = two_piece_ok(y1, y2, c, th, T)
        if ok2:
            n2 += 1
            continue
        for _ in range(60):
            m = rng.choice((3, 4))
            cuts = sorted(rng.uniform(0, c) for _ in range(m - 1))
            pcs = [b - a for a, b in zip([0.0] + cuts, cuts + [c])]
            ys = []
            for y in (y1, y2):
                if rng.random() < 0.3:
                    u = rng.uniform(0, y); ys += [u, y - u]
                else:
                    ys.append(y)
            if in_R(tuple(ys + pcs)):
                found += 1
                print("COUNTEREXAMPLE", y1, y2, c, ys, pcs)
                break
    print(f"frag: tau={t:.6f} tested {tested} points of J, {n2} pass the 2-piece test; "
          f"multi-piece fragmentations found for 2-piece failures: {found}")


if __name__ == "__main__":
    mode = sys.argv[1]
    if mode == "grid":
        tau = Fr(sys.argv[2]); N = int(sys.argv[3]); kmax = int(sys.argv[4])
        grid_mode(tau, N, kmax)
    elif mode == "value":
        value_mode(float(Fr(sys.argv[2])), int(sys.argv[3]), int(sys.argv[4]), int(sys.argv[5]))
    elif mode == "frag":
        frag_mode(float(Fr(sys.argv[2])), int(sys.argv[3]), int(sys.argv[4]))
