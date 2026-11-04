# Maynard's incomplete norm forms: a plan for a better constant

Jacob Sussman. **Status: a plan, not a proof.** An AI checking agent upheld it with fixes; no person has read it,
and it is not part of the paper.

## In plain words

James Maynard proved (in a paper first posted in 2015 and revised in 2019) that certain polynomials in many variables, called incomplete norm forms, take prime
values about as often as one would expect, up to a constant factor. Maynard's sieve gives at least about **1%** of the
expected number of primes. The paper does not try to make that constant large.

In Ford and Maynard's model of sieve information, Maynard's own estimates (the paper's two key counting propositions, the
"clues" in the language of the README) allow a much larger constant. A plan for carrying a better sieve over from
the model to Maynard's actual estimates would give, for example:

| n, k (a form in n − k variables of degree n) | k/n | share of the expected count the plan would give |
|---|---|---|
| 15, 4 | 0.267 | 98.26% |
| 11, 3 | 0.273 | 96.78% |
| 7, 2 (also 14, 4; 21, 6; and every n with k/n = 2/7) | 2/7 | 92.15% |
| 10, 3 (and every n with k/n = 3/10) | 3/10 | 84.46% |

These are lower bounds the plan would prove if it were written out in full. Between k/n = 3/10 and 7/22, where
Maynard's theorem also applies, the plan changes nothing.

## What the plan says

Let n, k ≥ 1, let θ be an integer such that Xⁿ − θ is irreducible, and let N_K be the incomplete norm form of
Maynard's Theorem 1.2. Suppose 1/4 < k/n ≤ 3/10. Then for every δ > 0 and all large X, the number of integer points
a in [1, X]^(n−k) with N_K(a) prime is at least (c(k/n) − δ) times the expected count 𝔖 X^(n−k)/(n log X), where

- c(t) = V(t) = 1 − 2 ∫ from 1/2 to 2t of log(t/(s − t)) ds/(s(1 − s)), for 1/4 < t ≤ 2/7 (this is the value of a
  Legendre sieve at the square root, in Ford and Maynard's notation), and
- for 2/7 < t ≤ 3/10, c(t) is V(t) minus three small corrections, from a sieve built on a classification of Ford
  and Maynard's model on that range.

**Status: argued.** The plan has four inputs: Maynard's Propositions 6.1 and 6.2 and Lemmas 6.4 and 6.5, as proved
in Maynard's paper; for 2/7 ≤ k/n ≤ 3/10 only, three theorems about Ford and Maynard's model (Theorems C, D and G of my
[working file on that plane](https://github.com/jacobalansussman/periodic-table-of-obstructions/blob/main/proofs/ford-maynard-applications/plane/RESULT.md), in the method repository), which an independent checking agent upheld; and elementary arithmetic.

## What the check found

A second AI checking agent read Maynard's paper (arXiv:1507.05080v2) itself, redid the key steps by hand and
recomputed every number with its own programs. Its verdict was "upheld with fixes":

- **The plan holds.** It found no step that fails for a reason Maynard's own tools cannot repair.
- **All the numbers match** (92.15%, 96.78%, 98.26%, and the values just past 2/7 down to 84.46% at 3/10).
- **One step was argued wrongly.** It claimed that a small edge effect needs no attention; it does. For a thin set
  of numbers near the edge, the sieve's correction term has the wrong sign. The set is small, and Maynard's own
  tools bound its size, so the conclusion survives. The checker wrote out the repair.
- **Seven smaller fixes:** a clause that Maynard prints in Proposition 6.2 contradicts its own range and is not used
  in Maynard's proofs (the plan reads it that way, and the checker agreed; Lemma 6.5 needs the same reading); one
  inequality should compare norms, not primes; a constant 6 should be 3·2^⌊1/ν′⌋; ranges should be stated for
  every n, not as lists of examples; one set should be H_over and not H; and the claim that the sieve is the best
  possible in the model should be kept apart from the lower bound.
- The checker confirmed that the 1% in Maynard's paper is a share of the expected count.

## What is not done

- The plan has not been written out as a proof.
- Nobody here has checked Maynard's Sections 8–11 (the Type II proof) line by line; the plan takes Maynard's propositions
  as proved.
- The three model theorems used for 2/7 ≤ k/n ≤ 3/10 are in that working file; the second check rechecked them by
  sampling only.
- No person has read any of it.

## Credits

James Maynard proved every estimate the plan uses (Propositions 6.1 and 6.2, Lemmas 6.4, 6.5 and 7.9, and the
decomposition in the paper's appendix). Kevin Ford and James Maynard built the model (the scores of a sieve, the set H and
the function V). Glyn Harman created the sieve method Maynard follows. The plan follows the template of this
repository's bridge for Merikoski's estimates.

## How this was done

I did this work with the help of AI agents (Anthropic's Claude). One agent wrote the plan; a separate checking
agent tried to break it, read Maynard's paper itself and recomputed the numbers with programs of its own. I chose
the problem and directed the work. No person has read the plan or the check.

## Sources

- J. Maynard, *Primes represented by incomplete norm forms*, arXiv:1507.05080v2 (28 October 2019), read as a PDF
  and as text: Theorem 1.1 and 1.2, Propositions 6.1 and 6.2, Lemmas 6.4, 6.5 and 7.9, the appendix (total
  0.98977, so 1 − 0.98977 ≈ 0.01).
- K. Ford and J. Maynard, *On the theory of prime-producing sieves*, arXiv:2407.14368v1 (2024).
- The plan and its check are in my working notes of 28 and 29 October 2026 (the check finished on 29 October at
  06:42 Eastern time).
