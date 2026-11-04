"""Rigorous enclosure of V5(theta, T), the mass of the five-prime shape; I5 = V5(1/4, 1/3) (paper, Sections 1 and 11).
Written 28 Oct 2026 by an independent checking agent from the definitions, with no code taken from earlier programs.

V5 = int over P = {x1<=x2<=x3<=x4<=x5, x5 <= theta, x1 + x2 >= T, x5 = 1 - x1 - x2 - x3 - x4} of dx1..dx4/(x1..x5).
Steps (all exact rationals):
 1. vertices of P (all 4-subsets of the 6 constraints made tight, kept if feasible);
 2. a triangulation of P by recursive coning from the lexicographically first vertex over facets not containing it;
    the sum of simplex volumes is printed and compared with the exact volume by an independent formula (nested exact
    integration is not available, so it is compared with the float volume of v5_sk.py by the caller);
 3. on each simplex S with centroid c: the forms l_i (x1..x5) are l_i = c_i (1 + t_i), |t_i| <= rho_i < 1 on S
    (rho_i = max over vertices, convexity).  1/prod l_i = (1/prod c_i) (Q_m + E_m) with Q_m the Taylor polynomial of
    total degree <= m and |E_m| <= tau_m = prod 1/(1 - rho_i) - sum_{j<=m} h_j(rho) (h_j complete homogeneous).
    A Grundmann-Moeller rule of degree d = 2s+1 >= m (written here from the 1978 formula and tested for exactness on
    monomials) integrates Q_m exactly, so |GM(f) - int f| <= (1/prod c_i) tau_m (sum|w| + vol);
 4. adaptive bisection of the longest edge until the bound is small.
usage: python3 -B -I v5_rig_sk.py <theta> <T> <tol> [s]"""
import sys
import time
from fractions import Fraction as Fr
from itertools import combinations
from math import factorial

TH, T = Fr(sys.argv[1]), Fr(sys.argv[2])
TOL = Fr(sys.argv[3])
S_GM = int(sys.argv[4]) if len(sys.argv) > 4 else 4
n = 4

# constraints a.x >= b
C = [((-1, 1, 0, 0), 0), ((0, -1, 1, 0), 0), ((0, 0, -1, 1), 0), ((-1, -1, -1, -2), -1),
     ((1, 1, 1, 1), 1 - TH), ((1, 1, 0, 0), T)]
C = [(tuple(Fr(a) for a in A), Fr(b)) for A, b in C]


def dot(a, x):
    return sum((ai * xi for ai, xi in zip(a, x)), Fr(0))


def solve(A, b):
    m = len(A)
    M = [list(A[i]) + [b[i]] for i in range(m)]
    for col in range(m):
        piv = next((r for r in range(col, m) if M[r][col] != 0), None)
        if piv is None:
            return None
        M[col], M[piv] = M[piv], M[col]
        for r in range(m):
            if r != col and M[r][col] != 0:
                f = M[r][col] / M[col][col]
                M[r] = [u - f * v for u, v in zip(M[r], M[col])]
    return tuple(M[i][m] / M[i][i] for i in range(m))


def det(M):
    M = [list(r) for r in M]
    k = len(M)
    d = Fr(1)
    for c in range(k):
        p = next((r for r in range(c, k) if M[r][c] != 0), None)
        if p is None:
            return Fr(0)
        if p != c:
            M[c], M[p] = M[p], M[c]
            d = -d
        d *= M[c][c]
        for r in range(c + 1, k):
            f = M[r][c] / M[c][c]
            M[r] = [u - f * v for u, v in zip(M[r], M[c])]
    return d


def vol(Sv):
    return abs(det([[a - b for a, b in zip(v, Sv[0])] for v in Sv[1:]])) / factorial(n)


def rank(vs):
    if len(vs) <= 1:
        return 0
    M = [[a - b for a, b in zip(v, vs[0])] for v in vs[1:]]
    r = 0
    rows = [list(x) for x in M]
    for c in range(n):
        p = next((i for i in range(r, len(rows)) if rows[i][c] != 0), None)
        if p is None:
            continue
        rows[r], rows[p] = rows[p], rows[r]
        for i in range(len(rows)):
            if i != r and rows[i][c] != 0:
                f = rows[i][c] / rows[r][c]
                rows[i] = [u - f * v for u, v in zip(rows[i], rows[r])]
        r += 1
    return r


verts = {}
for Sub in combinations(range(len(C)), n):
    x = solve([C[i][0] for i in Sub], [C[i][1] for i in Sub])
    if x is not None and all(dot(a, x) >= b for a, b in C):
        verts[x] = frozenset(i for i, (a, b) in enumerate(C) if dot(a, x) == b)
V = sorted(verts)


def tri(face, d):
    """triangulate the face (list of vertices, affine dim d) by coning from its first vertex"""
    face = sorted(face)
    if d == 0:
        return [[face[0]]]
    v0 = face[0]
    common = frozenset.intersection(*[verts[v] for v in face])
    out, seen = [], set()
    for i in range(len(C)):
        if i in common:
            continue
        F = [v for v in face if i in verts[v]]
        if v0 in F or len(F) < d:
            continue
        key = frozenset(F)
        if key in seen or rank(F) != d - 1:
            continue
        seen.add(key)
        for s in tri(F, d - 1):
            out.append([v0] + s)
    return out


SIMP = tri(V, n)
VOLP = sum(vol(s) for s in SIMP)


# Grundmann-Moeller rule on the n-simplex, degree 2s+1, in barycentric coordinates; weights for unit-volume scaling
def compositions(total, parts):
    if parts == 1:
        yield (total,)
        return
    for k in range(total + 1):
        for rest in compositions(total - k, parts - 1):
            yield (k,) + rest


def gm_rule(s):
    d = 2 * s + 1
    rule = []
    for i in range(s + 1):
        w = Fr((-1) ** i, 2 ** (2 * s)) * Fr((d + n - 2 * i) ** d, factorial(i) * factorial(d + n - i))
        w *= factorial(n)  # weights relative to the simplex volume (standard simplex has volume 1/n!)
        for beta in compositions(s - i, n + 1):
            lam = tuple(Fr(2 * b + 1, d + n - 2 * i) for b in beta)
            rule.append((w, lam))
    return rule


RULE = gm_rule(S_GM)
DEG = 2 * S_GM + 1
SUMABS = sum(abs(w) for w, _ in RULE)


def test_rule():
    """exactness on monomials lambda^alpha of degree <= DEG: int = n! alpha! / (n + |alpha|)! * vol"""
    worst = Fr(0)
    for deg in range(DEG + 1):
        for alpha in compositions(deg, n + 1):
            exact = Fr(factorial(n) * eval_prod_fact(alpha), factorial(n + deg))
            q = sum(w * prod_pow(lam, alpha) for w, lam in RULE)
            worst = max(worst, abs(q - exact))
    return worst


def eval_prod_fact(alpha):
    r = 1
    for a in alpha:
        r *= factorial(a)
    return r


def prod_pow(lam, alpha):
    r = Fr(1)
    for l, a in zip(lam, alpha):
        r *= l ** a
    return r


FORMS = [((1, 0, 0, 0), 0), ((0, 1, 0, 0), 0), ((0, 0, 1, 0), 0), ((0, 0, 0, 1), 0), ((-1, -1, -1, -1), 1)]
FORMS = [(tuple(Fr(a) for a in A), Fr(b)) for A, b in FORMS]


def h_sum(rhos, m):
    """sum_{j<=m} h_j(rhos): coefficients of prod 1/(1 - rho z) up to z^m"""
    coef = [Fr(1)] + [Fr(0)] * m
    for r in rhos:
        new = [Fr(0)] * (m + 1)
        for j in range(m + 1):
            acc = Fr(0)
            p = Fr(1)
            for k in range(j + 1):
                acc += coef[j - k] * p
                p *= r
            new[j] = acc
        coef = new
    return sum(coef)


def simplex_bound(Sv):
    vS = vol(Sv)
    c = tuple(sum(v[i] for v in Sv) / (n + 1) for i in range(n))
    cs, rhos = [], []
    for A, b in FORMS:
        lc = dot(A, c) + b
        vals = [dot(A, v) + b for v in Sv]
        if min(vals) <= 0:
            raise ValueError("form not positive")
        cs.append(lc)
        rhos.append(max(abs(u - lc) for u in vals) / lc)
    if max(rhos) >= 1:
        return None
    # round rho up to a short rational to keep the arithmetic small
    rhos = [Fr(int(r * 10 ** 12) + 1, 10 ** 12) for r in rhos]
    if max(rhos) >= 1:
        return None
    P1 = Fr(1)
    for r in rhos:
        P1 /= (1 - r)
    tau = P1 - h_sum(rhos, DEG)
    Cc = Fr(1)
    for u in cs:
        Cc /= u
    q = Fr(0)
    for w, lam in RULE:
        x = tuple(sum(lam[k] * Sv[k][i] for k in range(n + 1)) for i in range(n))
        val = Fr(1)
        for A, b in FORMS:
            val /= dot(A, x) + b
        q += w * val
    q *= vS
    err = Cc * tau * (SUMABS + 1) * vS
    return q, err


def bisect(Sv):
    best, bi, bj = -1, 0, 1
    for i, j in combinations(range(n + 1), 2):
        d = sum((a - b) ** 2 for a, b in zip(Sv[i], Sv[j]))
        if d > best:
            best, bi, bj = d, i, j
    mid = tuple((a + b) / 2 for a, b in zip(Sv[bi], Sv[bj]))
    A = [mid if k == bi else Sv[k] for k in range(n + 1)]
    B = [mid if k == bj else Sv[k] for k in range(n + 1)]
    return A, B


def main():
    t0 = time.time()
    print(f"theta={TH}, T={T}: {len(V)} vertices, {len(SIMP)} simplices, triangulation volume {VOLP} = {float(VOLP):.15e}")
    print(f"GM rule s={S_GM} (degree {DEG}), {len(RULE)} nodes, sum|w| = {float(SUMABS):.3f}; "
          f"max error on monomials of degree <= {DEG}: {float(test_rule())}")
    lo = hi = Fr(0)
    stack = list(SIMP)
    pieces = 0
    while stack:
        Sv = stack.pop()
        r = simplex_bound(Sv)
        if r is None or r[1] > TOL * vol(Sv) / VOLP:
            stack.extend(bisect(Sv))
            continue
        q, e = r
        lo += q - e
        hi += q + e
        pieces += 1
    one_lo, one_hi = 1 - 24 * hi, 1 - 24 * lo
    print(f"pieces {pieces}; V5 in [{float(lo):.15f}, {float(hi):.15f}]; 1 - 24 V5 in [{float(one_lo):.15f}, "
          f"{float(one_hi):.15f}]  (width {float(one_hi - one_lo):.2e}, {time.time() - t0:.1f} s)")


if __name__ == "__main__":
    main()
