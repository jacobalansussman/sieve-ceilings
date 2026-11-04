"""Random exact test of Lemma P (paper, Section 7), 28 Oct 2026, written by an independent checking agent, (variant: coarse lattices 1/5..1/20 and larger perturbations, to hit R5) at a REAL margin eta (default 1e-4),
for vectors with sum in [1, 1+eta], built to sit near the walls: start from a point of a coarse lattice
(denominator 12*m, so many subsums lie exactly on Theta), perturb every part by a random amount of size
up to 4*eta, rescale the total to a random value in [1, 1+eta]. Keep the vector if all parts >= nu and no
proper subsum lies in [theta, T]. Exact integer arithmetic in units of 1/U, U = 12 * 10**7.
Checks Lemma P (a) and (b) with K = 4523, and records how often each case occurs.
usage: python3 -B -I random_P_R5.py <seed> <trials> [eta_units_of_1e-7 (default 1000 = 1e-4)]"""
import random
import sys
import time
from itertools import combinations

seed = int(sys.argv[1])
trials = int(sys.argv[2])
E = int(sys.argv[3]) if len(sys.argv) > 3 else 1000  # eta in units of 1e-7
U = 12 * 10 ** 7
e = 12 * E  # eta in units 1/U
rng = random.Random(seed)
nu, th, T, gam = U // 12 - 2 * e, U // 4 + e, U // 3 - e, 3 * U // 4 - e
half, omt = U // 2, 2 * U // 3 + e
Th = [U // 12, U // 4, U // 3, U // 2, 2 * U // 3, 3 * U // 4]
K = 4523


def sheet(parts, isL, isM, lth, gth, lomt, w5=5):
    Ls = [c for c in parts if isL(c)]
    Ms = [c for c in parts if isM(c)]
    v = 1 - len(Ls) - len(Ms)
    for a, b in combinations(Ls, 2):
        v += 1 if lth(a + b) else 0
    for a in Ls:
        for m in Ms:
            v += 1 if lomt(a + m) else 0
    for t in combinations(Ls, 3):
        s = sum(t)
        if lth(s):
            v -= 1
        elif gth(s) and lomt(s):
            v -= 3
    for a, b in combinations(Ls, 2):
        for m in Ms:
            v -= 1 if lomt(a + b + m) else 0
    for q in combinations(Ls, 4):
        v += 1 if lomt(sum(q)) else 0
    for q in combinations(Ls, 5):
        v += w5 if lomt(sum(q)) else 0
    return v


t0 = time.time()
kept = nd = nnd = 0
v24 = v0 = 0
fa, fb = [], []
for _ in range(trials):
    D = rng.choice([5, 6, 7, 10, 15, 20])  # R5-type and six/seven-part shapes
    k = rng.randint(2, 12)
    # random composition of D into k parts >= 1 (units 1/D)
    amp = rng.choice([4 * e, 40 * e, U // 100, U // 40])
    cuts = sorted(rng.sample(range(1, D), k - 1)) if k <= D else None
    if cuts is None:
        continue
    q = [b - a for a, b in zip([0] + cuts, cuts + [D])]
    parts = [qi * (U // D) + rng.randint(-amp, amp) for qi in q]
    if min(parts) <= 0:
        continue
    S = U + rng.randint(0, e)
    tot = sum(parts)
    parts = [p * S // tot for p in parts]
    parts[-1] += S - sum(parts)
    parts.sort()
    if parts[0] < nu:
        continue
    n = len(parts)
    sums = []
    ok = True
    for mask in range(1, (1 << n) - 1):
        s = 0
        for i in range(n):
            if mask >> i & 1:
                s += parts[i]
        if th <= s <= T:
            ok = False
            break
        sums.append(s)
    if not ok:
        continue
    kept += 1
    npatch = sum(1 for s in sums if s <= gam and any(abs(s - t) < 3 * e for t in Th))
    v = sheet(parts, lambda c: nu <= c < th, lambda c: T < c < half, lambda s: s < half,
              lambda s: s > half, lambda s: s < omt)
    if npatch == 0:
        nnd += 1
        # x' = x/S at P0: compare c/S with fractions via cross-multiplication
        v_0 = sheet(parts, lambda c: 12 * c >= S and 4 * c < S, lambda c: 3 * c > S and 2 * c < S,
                    lambda s: 2 * s < S, lambda s: 2 * s > S, lambda s: 3 * s < 2 * S)
        gen = all(12 * c > S for c in parts) and all(not (4 * s >= S and 3 * s <= S) for s in sums) and \
            all(12 * s not in (S, 3 * S, 4 * S, 6 * S, 8 * S, 9 * S) for s in sums)
        r5 = n == 5 and all(4 * c < S for c in parts)
        exp = -24 if r5 else 0
        if v == -24:
            v24 += 1
        elif v == 0:
            v0 += 1
        if not gen or v != v_0 or v != exp:
            fa.append((parts, S, gen, v, v_0, exp))
    else:
        nd += 1
        if v - K * npatch >= 0:
            fb.append((parts, S, v, npatch))
print(f"random_P seed={seed} eta={E}e-7: {trials} trials, kept {kept} (dim<=12, parts>=nu, no subsum in [theta,T]); "
      f"not near-degenerate {nnd} (value -24: {v24}, 0: {v0}); near-degenerate {nd}; "
      f"(a) failures {len(fa)} {fa[:2]}; (b) failures {len(fb)} {fb[:2]}; {time.time()-t0:.1f}s")
