"""Second, independent program for Lemmas G and P (paper, Sections 6-7), 28 Oct 2026. Written by an independent
checking agent from the definitions in the write-up the paper was built from (now Sections 2, 6, 7 of the paper);
check_P_above1.py was not read beyond its docstring.

Method differs from check_P_above1.py: depth-first enumeration of non-decreasing integer vectors (units 1/N),
pruned by keeping the multiset of ALL subset sums as a dict; the g** table is evaluated by
dynamic programming over subset sums grouped by (number of L parts, number of M parts), not by
itertools.combinations. All arithmetic is in integers (everything multiplied by 12*N or 12*S).

Modes:
  G  <N>                 : Lemma G at eta=0: all lattice points of H_over(P0) with denominator N
                           (N coprime to 6 so every point is generic). Checks value in {0,-24},
                           -24 iff exactly five parts all < 1/4.
  P  <eta> <N> <S> [K2]  : Lemma P at margin eta for vectors of sum S/N (N <= S <= N + eta*N),
                           parts >= nu, no proper subsum in [theta,T]. Checks (a) and (b) of Lemma P
                           with K=4523 and also with the small K2 (default 5).
  P5 ...                 : same as P but with the +5 quintuple weight replaced by 0 (control: must fail).
"""
import sys
import time
from fractions import Fraction as Fr

mode = sys.argv[1]


def make_sheet(cls_L, cls_M, lt_half, gt_half, lt_omt, w5):
    """returns f(parts) = sum over subvectors y (incl. empty and full) of the g** table.
    cls_L(c), cls_M(c): class predicates for a part; lt_half(s), gt_half(s), lt_omt(s): sum predicates."""

    def f(parts):
        Ls = [c for c in parts if cls_L(c)]
        Ms = [c for c in parts if cls_M(c)]
        # dp[(a,b)] = dict sum->count for subsets with a L-parts, b M-parts (a<=5, b<=1, a+b<=5)
        dp = {(0, 0): {0: 1}}
        for c in Ls:
            new = {k: dict(v) for k, v in dp.items()}
            for (a, b), d in dp.items():
                if a + 1 + b > 5:
                    continue
                key = (a + 1, b)
                tgt = new.setdefault(key, {})
                for s, m in d.items():
                    tgt[s + c] = tgt.get(s + c, 0) + m
            dp = new
        for c in Ms:
            new = {k: dict(v) for k, v in dp.items()}
            for (a, b), d in dp.items():
                if b >= 1 or a > 2:
                    continue
                key = (a, b + 1)
                tgt = new.setdefault(key, {})
                for s, m in d.items():
                    tgt[s + c] = tgt.get(s + c, 0) + m
            dp = new
        v = 1
        for (a, b), d in dp.items():
            for s, m in d.items():
                if (a, b) in ((1, 0), (0, 1)):
                    v -= m
                elif (a, b) == (2, 0):
                    if lt_half(s):
                        v += m
                elif (a, b) == (1, 1):
                    if lt_omt(s):
                        v += m
                elif (a, b) == (3, 0):
                    if lt_half(s):
                        v -= m
                    elif gt_half(s) and lt_omt(s):
                        v -= 3 * m
                elif (a, b) == (2, 1):
                    if lt_omt(s):
                        v -= m
                elif (a, b) == (4, 0):
                    if lt_omt(s):
                        v += m
                elif (a, b) == (5, 0):
                    if lt_omt(s):
                        v += w5 * m
        return v

    return f


def enumerate_vectors(lo, total, bad_lo, bad_hi, visit):
    """all non-decreasing integer vectors, parts >= lo, sum = total, dim >= 2, with no subset sum
    (other than 0 and total) in [bad_lo, bad_hi]. Calls visit(parts, subsetsum-dict) for each."""
    out = []

    def rec(parts, ss, rem, last):
        # try final part = rem
        if rem >= last and parts:
            ok = True
            for s in ss:
                t = s + rem
                if t != total and bad_lo <= t <= bad_hi:
                    ok = False
                    break
            if ok:
                ns = dict(ss)
                for s, m in ss.items():
                    ns[s + rem] = ns.get(s + rem, 0) + m
                visit(parts + [rem], ns)
                out.append(1)
        c = max(last, lo)
        while 2 * c <= rem:
            ok = True
            for s in ss:
                t = s + c
                if bad_lo <= t <= bad_hi:
                    ok = False
                    break
            if ok:
                ns = dict(ss)
                for s, m in ss.items():
                    ns[s + c] = ns.get(s + c, 0) + m
                rec(parts + [c], ns, rem - c, c)
            c += 1

    rec([], {0: 1}, total, lo)
    return len(out)


t0 = time.time()
if mode == 'G':
    N = int(sys.argv[2])
    assert N % 2 and N % 3, "N must be coprime to 6"
    # units 1/N; multiply by 12: part c (units) vs thresholds
    lo = -(-N // 12)  # parts >= N/12 (never equal since 12 does not divide N)
    bad_lo = -(-N // 4)  # subsums in [N/4, N/3]
    bad_hi = N // 3
    f = make_sheet(lambda c: 12 * c >= N and 4 * c < N, lambda c: 3 * c > N and 2 * c < N,
                   lambda s: 2 * s < N, lambda s: 2 * s > N, lambda s: 3 * s < 2 * N, 5)
    cnt = {}
    fails = []

    def visit(parts, ss):
        v = f(parts)
        r5 = (len(parts) == 5 and all(4 * c < N for c in parts))
        expect = -24 if r5 else 0
        cnt[v] = cnt.get(v, 0) + 1
        if v != expect:
            fails.append((parts, v, expect))

    nv = enumerate_vectors(lo, N, bad_lo, bad_hi, visit)
    print(f"Lemma G lattice N={N}: {nv} vectors of H_over(P0) (all generic); values {sorted(cnt.items())}; "
          f"failures {len(fails)} {fails[:5]}; {time.time()-t0:.1f}s")
elif mode in ('P', 'P5'):
    eta = Fr(sys.argv[2])
    N = int(sys.argv[3])
    S = int(sys.argv[4])
    K2 = int(sys.argv[5]) if len(sys.argv) > 5 else 5
    w5 = 5 if mode == 'P' else 0
    K = 4523

    def U(q):  # value of a Fraction in units of 1/(12N), must be integral
        w = q * 12 * N
        assert w.denominator == 1
        return int(w)

    assert N <= S and Fr(S, N) <= 1 + eta
    nu, th, T, gam = U(Fr(1, 12) - 2 * eta), U(Fr(1, 4) + eta), U(Fr(1, 3) - eta), U(Fr(3, 4) - eta)
    half, omt, e3 = U(Fr(1, 2)), U(Fr(2, 3) + eta), U(3 * eta)
    Th = [U(Fr(1, 12)), U(Fr(1, 4)), U(Fr(1, 3)), U(Fr(1, 2)), U(Fr(2, 3)), U(Fr(3, 4))]
    assert nu % 12 == 0 and th % 12 == 0 and T % 12 == 0, "lattice must contain nu, theta, T"
    # enumerate in units 1/N (parts integers), compare in units 1/(12N) by multiplying by 12
    f_eta = make_sheet(lambda c: nu <= 12 * c < th, lambda c: T < 12 * c < half,
                       lambda s: 12 * s < half, lambda s: 12 * s > half, lambda s: 12 * s < omt, w5)
    # P0 thresholds applied to x' = x/|x|, i.e. part c/S: c/S < 1/4 <=> 4c < S etc.
    f_0 = make_sheet(lambda c: 12 * c >= S and 4 * c < S, lambda c: 3 * c > S and 2 * c < S,
                     lambda s: 2 * s < S, lambda s: 2 * s > S, lambda s: 3 * s < 2 * S, w5)

    def is_patched(s):  # s in units 1/N
        s12 = 12 * s
        return 0 < s and s12 <= gam and any(abs(s12 - t) < e3 for t in Th)

    st = {'nnd': 0, 'nd': 0, 'maxpos': None}
    vals = {}
    fails_a = []
    fails_b = []
    fails_b2 = []

    def visit(parts, ss):
        npatch = sum(m for s, m in ss.items() if s != S and is_patched(s))
        v_unp = f_eta(parts)
        if npatch == 0:
            st['nnd'] += 1
            # x' generic in H_over(P0)?
            gen = all(12 * c > S for c in parts)
            for s in ss:
                if s in (0, S):
                    continue
                if 4 * s >= S and 3 * s <= S:
                    gen = False
                if 12 * s in (S, 3 * S, 4 * S, 6 * S, 8 * S, 9 * S):
                    gen = False
            v0 = f_0(parts)
            r5 = (len(parts) == 5 and all(4 * c < S for c in parts))
            exp = -24 if r5 else 0
            vals[v_unp] = vals.get(v_unp, 0) + 1
            if not gen or v_unp != v0 or v0 != exp:
                fails_a.append((tuple(parts), gen, v_unp, v0, exp))
        else:
            st['nd'] += 1
            st['maxpos'] = v_unp if st['maxpos'] is None else max(st['maxpos'], v_unp)
            if v_unp - K * npatch >= 0:
                fails_b.append((tuple(parts), v_unp, npatch))
            if v_unp - K2 * npatch > 0:
                fails_b2.append((tuple(parts), v_unp, npatch))
    nv = enumerate_vectors(nu // 12, S, th // 12, T // 12, visit)
    nnd, nd, maxpos_unp = st['nnd'], st['nd'], st['maxpos']
    print(f"Lemma P{' (control, +5 -> 0)' if w5 == 0 else ''} eta={eta} N={N} S={S}: {nv} vectors; "
          f"not near-degenerate {nnd} (values {sorted(vals.items())}), near-degenerate {nd}; "
          f"(a) failures {len(fails_a)} {fails_a[:4]}; (b) K=4523 failures (value>=0) {len(fails_b)}; "
          f"K={K2} failures (value>0) {len(fails_b2)} {fails_b2[:3]}; max unpatched value on near-degenerate "
          f"{maxpos_unp}; {time.time()-t0:.1f}s")
