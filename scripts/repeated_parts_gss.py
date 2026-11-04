"""Test of the sieve g** on integers with a repeated prime factor (tests only; no proof uses it), 28 Oct 2026.
Written by an independent checking agent from the table of g** in the paper (Section 6, at the limit point P0),
sharing no code with the other scripts.

For an integer with a repeated prime factor (such as p^2 q) the divisor sum runs over distinct sub-multisets of its
shape (each divisor once), while the vector sum (1*g) runs over all index subsets, so the two can differ.
Lattice: parts a/N, N coprime to 6, a >= N/12, sum N, no proper sub-multiset sum in [N/4, N/3] (the invisible shapes).
Prints the number of invisible shapes, how many have a repeated part, how many of those have divisor sum > 0, and
examples; it splits them by whether some repeated part y has 2y <= 3/4 (then p^2 <= X^(3/4), inside the Type I range).
usage: python3 -I -B repeated_parts_gss.py <N>     (N = 301, 421, 601, 1009; N = 1009 takes about 40 s)"""
import sys, itertools
from collections import Counter

N = int(sys.argv[1])
assert N % 2 and N % 3
lo = -(-N // 12)            # a >= N/12 (N/12 not an integer)
Lmax = N / 4; Mlo = N / 3; half = N / 2; omt = 2 * N / 3


def isL(a): return a < Lmax          # a >= lo already
def isM(a): return Mlo < a < half


def g(sub):  # sub: tuple of parts (multiset), dim >= 1
    k = len(sub); s = sum(sub)
    nL = sum(1 for a in sub if isL(a)); nM = sum(1 for a in sub if isM(a))
    if nL + nM != k:
        return 0
    if k == 1:
        return -1
    if (nL, nM) == (2, 0):
        return 1 if s < half else 0
    if (nL, nM) == (1, 1):
        return 1 if s < omt else 0
    if (nL, nM) == (3, 0):
        if s < half: return -1
        if half < s < omt: return -3
        return 0
    if (nL, nM) == (2, 1):
        return -1 if s < omt else 0
    if (nL, nM) == (4, 0):
        return 1 if s < omt else 0
    if (nL, nM) == (5, 0):
        return 5 if s < omt else 0
    return 0


def subsums_ok(parts):
    c = Counter(parts); keys = sorted(c)
    for choice in itertools.product(*[range(c[k] + 1) for k in keys]):
        s = sum(k * m for k, m in zip(keys, choice)); d = sum(choice)
        if 0 < d < len(parts) and N / 4 <= s <= N / 3:
            return False
    return True


def divsum(parts):
    c = Counter(parts); keys = sorted(c); v = 1
    for choice in itertools.product(*[range(c[k] + 1) for k in keys]):
        d = sum(choice)
        if d == 0: continue
        sub = tuple(x for k, m in zip(keys, choice) for x in [k] * m)
        v += g(sub)
    return v


def vecsum(parts):
    v = 1
    for r in range(1, len(parts) + 1):
        for sub in itertools.combinations(parts, r):
            v += g(sub)
    return v


tot = rep = pos = pos_hi = rep_hi = 0
ex = []
A4, A3 = N / 4, N / 3
def rec(parts, sums, rem, last):
    # sums: set of sums of proper non-empty sub-multisets of parts (all already outside [N/4, N/3])
    global tot, rep, pos, pos_hi, rep_hi
    if parts and rem >= last:
        ok = not (A4 <= rem <= A3) and all(not (A4 <= s + rem <= A3) for s in sums if s + rem != N)
        if ok:
            p = parts + [rem]
            tot += 1
            c = Counter(p)
            if max(c.values()) >= 2:
                rep += 1
                hi = all(2 * y > 3 * N / 4 for y, m in c.items() if m >= 2)
                rep_hi += hi
                h = divsum(p)
                if h > 0:
                    pos += 1; pos_hi += hi
                    if len(ex) < 8: ex.append((tuple(p), h, vecsum(p), hi))
    a = max(last, lo)
    while 2 * a <= rem:
        if not (A4 <= a <= A3) and all(not (A4 <= s + a <= A3) for s in sums):
            ns = set(sums); ns.add(a); ns.update(s + a for s in sums)
            rec(parts + [a], ns, rem - a, a)
        a += 1

rec([], set(), N, lo)
print(f"N={N}: invisible shapes {tot}; with a repeated part {rep} (of which {rep_hi} have no repeated part with 2y<=3/4)")
print(f"  divisor sum > 0: {pos} (of which {pos_hi} not covered by the p^2 Type I repair)")
for e in ex: print("  example parts/N", e[0], "divisor sum", e[1], "vector sum", e[2], "uncovered" if e[3] else "covered")
