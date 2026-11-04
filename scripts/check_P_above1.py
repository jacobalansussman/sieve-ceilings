"""Check of Lemma P (paper, Section 7) for vectors whose sum is slightly ABOVE 1, 28 Oct 2026
(the case 1 < |x| <= 1 + eta used in hypothesis (H) of Theorem B; earlier lattice checks had |x| = 1 only).
Written from the definitions in the write-up the paper was built from (now Sections 6-7 of the paper), with no
code copied from other programs.

Lattice: parts in (1/N)Z, all parts >= nu, total sum = S/N with S given (S > N), no proper subsum in [theta, T].
Checks, for every such vector x:
  (a) if x is not near-degenerate: x' = x/|x| is a generic point of H_over(P0) and
      (1*g_eta)(x) = (1*g**)(x') in {0, -24}, with -24 exactly when x' has five parts < 1/4;
  (b) if x is near-degenerate: (1*g**_eta)(x) - K * (#patched proper subvectors) <= 0 for K = 4523 and for small K.
usage: python3 -B -I check_P_above1.py <eta> <N> <S> [Ksmall] [no5]   (no5 = control run without the +5 weight)"""
import sys
import time
from fractions import Fraction as Fr
from itertools import combinations

ETA = Fr(sys.argv[1])
N = int(sys.argv[2])
S = int(sys.argv[3])
KS = int(sys.argv[4]) if len(sys.argv) > 4 else 5
W5 = 0 if (len(sys.argv) > 5 and sys.argv[5] == 'no5') else 5  # control: drop the +5 weight
K = 4523
TH, T, NU, GAM = Fr(1, 4) + ETA, Fr(1, 3) - ETA, Fr(1, 12) - 2 * ETA, Fr(3, 4) - ETA
THETA_SET = [Fr(1, 12), Fr(1, 4), Fr(1, 3), Fr(1, 2), Fr(2, 3), Fr(3, 4)]
assert N < S <= N + ETA * N, "need 1 < |x| <= 1 + eta"


def units(v):
    w = v * N
    assert w.denominator == 1, f"{v} not on the lattice 1/{N}"
    return int(w)


thn, tn, nun, gamn, halfn, omtn = map(units, (TH, T, NU, GAM, Fr(1, 2), 1 - T))
w3 = units(3 * ETA)
taun = [units(t) for t in THETA_SET]


def patched(s):
    return 0 < s <= gamn and any(abs(s - t) < w3 for t in taun)


def sheet_value(x, cls, lt_half, gt_half, lt_omt):
    """sum over subvectors y of x of the g** table, with part classes cls(c) in {'L','M',None}
    and sum predicates lt_half(s), gt_half(s), lt_omt(s)"""
    L = [c for c in x if cls(c) == 'L']
    M = [c for c in x if cls(c) == 'M']
    v = 1 - len(L) - len(M)
    for a, b in combinations(L, 2):
        if lt_half(a + b):
            v += 1
    for a in L:
        for m in M:
            if lt_omt(a + m):
                v += 1
    for tr in combinations(L, 3):
        s = sum(tr)
        if lt_half(s):
            v -= 1
        elif gt_half(s) and lt_omt(s):
            v -= 3
    for a, b in combinations(L, 2):
        for m in M:
            if lt_omt(a + b + m):
                v -= 1
    for q in combinations(L, 4):
        if lt_omt(sum(q)):
            v += 1
    for q in combinations(L, 5):
        if lt_omt(sum(q)):
            v += W5
    return v


def cls_eta(c):
    if nun <= c < thn:
        return 'L'
    if tn < c < halfn:
        return 'M'
    return None


def cls_p0(c):  # class of c/S at P0: L0 = [1/12, 1/4), M0 = (1/3, 1/2)
    if 12 * c >= S and 4 * c < S:
        return 'L'
    if 3 * c > S and 2 * c < S:
        return 'M'
    return None


def positive_part(x):
    L = [c for c in x if cls_eta(c) == 'L']
    M = [c for c in x if cls_eta(c) == 'M']
    p = 1
    p += sum(1 for a, b in combinations(L, 2) if a + b < halfn)
    p += sum(1 for a in L for m in M if a + m < omtn)
    p += sum(1 for q in combinations(L, 4) if sum(q) < omtn)
    p += 5 * sum(1 for q in combinations(L, 5) if sum(q) < omtn)
    return p


t0 = time.time()
stats = dict(vec=0, nd=0, fail_a=0, fail_b=0, fail_bs=0, r5=0, zero=0, maxunp=None, minpatch=None, maxpos=0)
fails = []


def visit(x):
    stats['vec'] += 1
    sums = [0]
    for c in x:
        sums += [s + c for s in sums]
    proper = sums[1:-1]
    npat = sum(1 for s in proper if patched(s))
    v_eta = sheet_value(x, cls_eta, lambda s: s < halfn, lambda s: s > halfn, lambda s: s < omtn)
    stats['maxpos'] = max(stats['maxpos'], positive_part(x))
    if npat:
        stats['nd'] += 1
        if stats['maxunp'] is None or v_eta > stats['maxunp']:
            stats['maxunp'] = v_eta
        if stats['minpatch'] is None or npat < stats['minpatch']:
            stats['minpatch'] = npat
        if v_eta - K * npat > 0:
            stats['fail_b'] += 1
        if v_eta - KS * npat > 0:
            stats['fail_bs'] += 1
        return
    # (a): x' = x/S generic in H_over(P0)?
    gen = min(x) * 12 > S and all(not (S <= 4 * s and 3 * s <= S) for s in proper) \
        and all(12 * s not in (S, 3 * S, 4 * S, 6 * S, 8 * S, 9 * S) for s in proper)
    v0 = sheet_value(x, cls_p0, lambda s: 2 * s < S, lambda s: 2 * s > S, lambda s: 3 * s < 2 * S)
    want = -24 if (len(x) == 5 and all(4 * c < S for c in x)) else 0
    if want == -24:
        stats['r5'] += 1
    else:
        stats['zero'] += 1
    if not gen or v_eta != v0 or v0 != want:
        stats['fail_a'] += 1
        if len(fails) < 5:
            fails.append((x, gen, v_eta, v0, want))


# subset-sum bitmask of [theta, T] in units, to prune
BAD = 0
for s in range(thn, tn + 1):
    BAD |= 1 << s


def rec(rem, pmax, parts, mask):
    if rem == 0:
        if len(parts) >= 2:
            visit(tuple(sorted(parts)))
        return
    for p in range(min(pmax, rem), nun - 1, -1):
        r = rem - p
        if r != 0 and r < nun:
            continue
        nm = mask | (mask << p)
        if r != 0 and (nm & BAD):  # a proper subsum lands in [theta, T]
            continue
        if r == 0 and ((nm & ~(1 << S)) & BAD):
            continue
        parts.append(p)
        rec(r, p, parts, nm)
        parts.pop()


rec(S, S, [], 1)
print(f"eta={ETA} N={N} S={S} (|x| = {Fr(S, N)} = 1 + {Fr(S - N, N)}): {stats['vec']} vectors, "
      f"{stats['nd']} near-degenerate, {time.time() - t0:.1f}s")
print(f"(a) non-near-degenerate: {stats['vec'] - stats['nd']} (value -24: {stats['r5']}, value 0: {stats['zero']}); failures: {stats['fail_a']} {fails}")
print(f"(b) near-degenerate: max unpatched value {stats['maxunp']}, min #patched {stats['minpatch']}, "
      f"max positive part {stats['maxpos']}; (1*g_eta) > 0 with K=4523: {stats['fail_b']}, with K={KS}: {stats['fail_bs']}")
