# How this came about

This is the honest order of events: what I tried, what did not work at first, why, and what is still only argued.
Statements carry the same status labels as the README (**proved**, **checked by computer**, **argued**,
**numerical**, **open**). Bookkeeping (times, file names) is in the sources section at the end.

## The picture I use

A proof method is a **detective** who may use only certain **clues**. Here the clues are Type I and Type II
estimates for a list of numbers. An **impostor** is a fake list that matches every clue but has fewer primes. If an
impostor passes every clue, no detective with those clues can prove more than the impostor's share of primes. A
sieve that reaches the impostor's share shows that this is exactly the limit, the **ceiling**, of the clues.

## 1. The Ford–Maynard framework (2024)

Kevin Ford and James Maynard turned this picture into mathematics. For Type I information up to x^γ and Type II
information on [x^θ, x^(θ+ν)] they define C⁻(γ, θ, ν), the largest constant every list with that information is
guaranteed to have. Their sieve theorem (Theorem 7.3) turns a weight function g into a lower bound for C⁻; their
construction theorems (6.3 and 6.4) turn a function f into an impostor and an upper bound. Their Table 1 lists the
information behind several famous results about primes of special forms, Merikoski's among them; for several rows,
Merikoski's included, they do not compute the constant. In their Section 6 they conjecture that the worst impostors are the simple ones that leave every number
with a divisor in the Type II range alone ("Type-II-trivial" impostors).

## 2. A numerical test of their conjecture (26 to 27 October)

This started inside a larger project of mine on the limits of proof methods (see the README, "My other work"). I
had a computer search that brackets a constant between a sieve (a lower end) and an impostor (an upper end). I ran
it on a grid of 24 settings of Ford and Maynard's parameters, including their own exact cases as controls. At all
but one setting the two ends agreed to within 10⁻³ (**checked by computer**: rigorous enclosures of both ends); at
one setting, (5/7, 2/7, 5/28), a window of width 1.35·10⁻³ stayed open. Agreement on a grid is evidence, not a
proof, and it says nothing between the grid points.

## 3. Proving the conjecture on regions (the night of 27 to 28 October)

The next step was to prove exact equality on whole regions rather than at points. Four lines of attack, each
followed by an independent checking agent that re-derived the proofs and rechecked them with its own code, proved
the conjecture exactly on several two- and three-dimensional regions of parameters (later, another checking agent
found that on one of these regions one step, for integers with a repeated prime factor, is still open; the note
gives the details). The statements and their
status are in [notes/ford-maynard-conjecture.md](notes/ford-maynard-conjecture.md). One of these regions is the
plane γ = 1 − θ (settings where the Type I range and the start of the Type II window add up to 1, as in most
classical applications), and that led to the next step.

## 4. The ceiling table (the early morning of 28 October)

I then went through the famous problems in Ford and Maynard's Table 1 and asked, for each, what its own clues can
prove. Four lines of attack and four checking agents again.

- **Merikoski's primes x² + (y² + 1)²**, clues (3/4, 1/4, 1/12): the answer came out exact, 1 − 24 I₅ =
  0.963602464..., against Merikoski's published 0.6. Two independent sieves reached it, with different weights, and both
  met the same impostor: delete the products of five primes, each below x^(1/4), any two multiplying to more than
  x^(1/3).
  - *Why five?* Cut a number into five nearly equal prime pieces. One piece is about 1/5 of its size (in exponents),
    below 1/4; two pieces are about 2/5, above 1/3. So no group of pieces lands in the Type II window [1/4, 1/3].
    With six or more nearly equal pieces some group always lands in the window or on its edge. Five nearly equal
    prime factors are the blind spot of these clues.
  - A checking agent found that one of the sieves needed a repair on a set of measure zero (a "≤" that should be
    "<", as in Ford and Maynard's own sieve). The lattice tests had found violations just outside the region, which
    showed that the tests could see a failure.
- **Jia's primes p with ‖αp‖ < p^(−9/28)** and **Maynard's primes with a missing digit**: only windows. The
  ceilings are 0.63452 for Jia (**proved**) and 0.586978 for Maynard (**checked by computer**, a rigorous
  enclosure, with the clues (16/25, 9/25, 13/200); with everything Maynard's paper proves, the ceiling I have is
  0.842596). The lower bounds I found in the literature are far smaller: about 0.0047 for Jia's problem (from
  Runbo Li's 2025 paper; I did not read Jia's own constant) and 0.004 for Maynard's (from Maynard's own numerics). These
  are not part of this paper.

**What was not yet right.** These matching sieves were proofs in Ford and Maynard's *model*, and the model is a
little more generous than Merikoski's real clues in two ways.

1. *Coefficients.* The model assumes the Type II estimate for all bounded coefficients. Merikoski proves it only
   for coefficients of a special kind (supported on square-free numbers free of small primes, and evenly spread
   out). Ford and Maynard say so themselves, in a footnote to their Table 1.
2. *The margin.* Merikoski's estimates hold for windows slightly narrower than [x^(1/4), x^(1/3)] and a Type I
   range slightly below x^(3/4): at every margin η > 0, not at η = 0.

There was a third, less visible problem. To apply a sieve to Merikoski's real sequence, one has to handle *every*
number the Type II estimate cannot see, not only those in Ford and Maynard's set ℋ (the invisible numbers their model has to handle). The extra invisible shapes have
positive mass; one family of them alone has mass about 0.19 (**numerical**). The first sieves gave such numbers negative scores. In the model that is
harmless; in Merikoski's setting it would be counted as a loss, and the loss would be large.

## 5. A sieve for Merikoski's real clues (the morning of 28 October)

The fix was a new sieve, g**, whose plus and minus terms cancel **exactly** on every invisible number except the
five-prime ones (Lemma G of the paper). Then the extra invisible shapes cost nothing. A patch (Lemma P) handles the
margin, at a cost that tends to zero with it (Theorem M: at most 8.17·10⁶ η, a crude constant). The step from
Merikoski's own propositions to the sieve, which I call the bridge (Theorem B), was written as a careful sketch
that follows Merikoski's proof of Proposition 25.

An independent checking agent re-derived the hand proofs, matched the lattice tests to the last digit with its own
programs, ran a new, finer test, and recomputed the constants. Its verdict: the counting core is **proved**; the
bridge is still a sketch, so the headline result stays **argued** until the bridge is written out (about two or
three pages, it estimated).

## 6. The bridge, written out (28 October, late morning)

Next the bridge was written out in full. Every Type II sum in it is cut into small boxes; each box has coefficients
literally of Merikoski's form (4.2), so Merikoski's estimate applies exactly as stated; the boxes at the edges are bounded
using that same estimate and the Brun–Titchmarsh inequality; and the leftover counts turn into the final integral.
One case that had only been argued (numbers whose prime factors add up to slightly more than log X) was proved
and also tested by computer.

Another independent checking agent then tried to break it: it read the new part line by line against Merikoski's
paper, redid every estimate and wrote its own programs. It upheld the result as **proved**, conditional on
Merikoski's propositions exactly as stated, and found **two small slips in the writing**:

- in the definition of one family of coefficients (β_j), the condition "the prime leaves remainder 1 when divided
  by 4" was missing for one prime, although the next lemma uses it;
- one sentence of the counting lemma (Lemma N) called a case by the wrong name.

Neither changed anything; both are fixed in the paper. The same checking agent repeated the literature search (nothing
above 0.6) and agreed that Merikoski's second theorem is still open here.

## 7. The paper and a referee read (28 October, afternoon and evening)

I then wrote the paper from the bridge write-up, removing internal bookkeeping, and compiled it. A fresh agent read
it as a strict referee would: it compared every quotation with Merikoski's and Ford and Maynard's papers word for
word and recomputed the numbers with its own programs, except those listed in section 9. Its recommendation was **minor revision**: the mathematics
held up wherever it could check, and it found no gap in the proofs. Its list had 6 must-fix items, 14 should-fix
items and 17 cosmetic ones. The most important:

- the paper must say on its first page that it rests on a step Merikoski only sketches (the Siegel–Walfisz property
  of the coefficients (4.2)), exactly as Merikoski's own 60% does;
- an early README said the impostor "passes every test [Merikoski's] estimates can make"; in fact it is built in Ford and
  Maynard's model, and its transfer to Merikoski's exact setting is argued, not written out; the README now says
  that;
- one sentence in the introduction had a sign the wrong way round;
- the paper said "we" in about 25 places; it now says "I";
- the reference to Merikoski's paper lacked its volume and pages;
- in the PDF, lemmas and their proofs ran together.

I applied the fixes, chose the title, and recompiled the paper (25 pages, no overfull lines).

## 8. A last check of the drafts (28 October, evening)

Before release, another independent checking agent read every file of this repository against its sources and
reran every shipped program from an empty folder; all 28 outputs matched the recorded ones apart from timings. It
found three things that had to change.

- **A small gap in the proof of Theorem 2.** The impostor has to be invisible to the Type II clue everywhere,
  including the hairline edge where the Type II window begins. The primes of the five-prime impostor can come
  arbitrarily close to X^(1/4), and my proof did not show that the impostor avoids that edge. The fix is one
  paragraph: build the impostor from five-prime numbers whose primes are a hair below X^(1/4), then let the hair
  shrink to zero. No number changed.
- **Integers with a repeated prime factor.** Earlier that evening, a checking agent working on the general theory
  had found that Ford and Maynard's passage from shapes to integers needs a separate check for integers such as
  p²q. This leaves one step open in the note on their conjecture, which I had not yet updated. The last check also
  tested this paper. Theorem 1 is not affected, because its proof treats such integers separately. For the
  exact-limit identity in Ford and Maynard's model, on four lattices every repeated-prime shape whose score has the
  wrong sign is one that the Type I clue already controls; that step is now labelled **argued**.
- **Overstatements.** Two sentences said that every number had been recomputed by a second program; a few had not
  (they are listed below).

It also found terms a newcomer could not follow, a missing credit and some inaccurate details; all are corrected.

## 9. What is still argued or open

- **The step proved in sketch.** Theorem 1 rests on the Siegel–Walfisz property of Merikoski's coefficients of the form
  (4.2), which Merikoski proves in sketch. Every coefficient I apply it to has exactly that form.
- **The transfer of the ceiling** from Ford and Maynard's model (comparison sequence b_n = 1) to Merikoski's exact
  comparison sequence: **argued** (the paper gives the outline; Theorem 1 does not depend on it).
- **The exact-limit identity** in Ford and Maynard's model (0.963602464... as the limit when the margin shrinks to
  0): **proved**, except one step for integers with a repeated prime factor, which is **argued** (lattice tests
  support it).
- **A fixed margin.** That the ceiling is strictly below 0.963602464... at each fixed η > 0: **argued** (the bound
  f ≥ −1 at a fixed margin is not written out; a program checks it numerically).
- **Ford and Maynard's paper** is an arXiv preprint; Theorem 2 uses its Theorems 6.3 and 6.4 and Lemma 5.3.
- **Not rerun by the referee:** most of the Lemma P lattice runs (four of the six were run by two separate
  programs; S = 720 and S = 960 by one) and the 458,124 random exact tests (one program). The enclosure program was
  rerun and its method read, but its error bound has not been audited line by line. The second-theorem sieve's
  value was recomputed by a checking agent's own program (floating point); its linear program, and the test that it
  never breaks hypothesis (H), were run by one program only. (The last check of section 8 reran all the shipped
  programs, including these, and got the same outputs; that shows the runs reproduce, not that a second program
  agrees.)
- **Merikoski's second theorem** (primes x² + (y³ + z³)², where Merikoski proved 10%): the bridge carries over
  (**argued**). A sieve found by linear programming gives about 99.55% (**numerical**), but its weights are not
  clean (fractional, some near ±200) and it has no proof like Lemma G. So nothing above 10% is proved here
  (**open**).
- **The unweighted count** (each prime counted once): **open**; it would need Merikoski's estimates for a
  restricted sequence.
- **Section 13 (Li's primes x³ + 2y³):** Theorem 3 is **proved** in the model, with its integrals bounded by
  computer; the step to "at least 0.7637 times the expected count" in the model is **argued** (two steps not
  written out, as above); Claim L, the step to Li's own estimates, is an outline only (**argued**, not proved);
  whether 0.7637 is best possible is **open** (section 10).
- **Maynard's incomplete norm forms:** a plan only (**argued**), upheld with fixes by one checking agent
  ([notes/maynard-incomplete-norm-forms.md](notes/maynard-incomplete-norm-forms.md); section 10).
- **No person has read any of this yet**, and no person has read Section 13 at all.

## 10. Li's primes x³ + 2y³, and Maynard's norm forms (28 and 29 October)

**Why Li.** The Ford–Maynard framework applies to any proof that turns Type I and Type II clues into primes with a
sieve. While this paper was being finished, I looked for other published constants of the same kind that might
leave room. Xiannan Li's 2021 theorem on primes x³ + 2y³ with y about x^(1−g) was one: Li proves that such primes
occur in the expected order of magnitude, for every g below 5/67, following Roger Heath-Brown's method for
x³ + 2y³.

**What I found.** In Ford and Maynard's model of Li's clues, the plain Legendre sieve (adding and subtracting
multiples, cut off at the square root) fails: lattice tests found numbers made of five primes on which its score
has the wrong sign (+6). One patch fixes it: subtract 3/2 for certain products of three small primes. With the
patch, the score is never positive on the numbers the Type II clue cannot see (Lemma L1 of the paper; **proved**,
with the case of seven to nine primes **checked by computer** by two exact programs), and its value is at least
0.7637 for every g in Li's range at once (Theorem 3; **proved**, with the integrals bounded by computer). A
floating-point linear program suggests the best constant for these clues is about 0.80 (**numerical**), so 0.7637
is not claimed to be best possible.

**The step to Li's own estimates.** A plan for carrying the sieve over from the model to Li's actual estimates was
written as six steps (Claim L in the paper). An independent checking agent went through it against Li's and
Heath-Brown's papers and upheld it with eight fixes: among them, a rounding step justified with the wrong reason (a
standard sieve bound repairs it), and a lattice count that assumed a short vector is at least as long as p (it can
be about 60 times shorter; a bound of Davenport's still gives what the step needs). All eight are now in the
outline. The paper calls Claim L what it is: an outline, not a proof, checked only by an AI agent, resting on Li's
technical estimates as Li states them.

**The last step of the arXiv version.** While preparing the section, I read the arXiv version of Li's paper (arXiv:2111.05403v1,
the only arXiv version). At its last step, as I read it, the losses are measured in a unit three times the expected
number of primes; on the scale of the expected count they come to about 1.8 times that count, so the printed
figure of 39.2% does not follow from the printed numbers. The 2019 preprint on Li's home page reads the same way.
The journal version (Duke Math. J. 171 (2022), 101–208) may differ; I have not been able to read it. None of this
takes away from Li's method: Claim L uses Li's estimates, not the final constant. Two programs, written separately,
recompute two of the five losses from Li's own integrals ([CHECKS.md](CHECKS.md), section 9).

**Maynard's incomplete norm forms.** The same search turned up James Maynard's theorem on incomplete norm forms,
whose proof gives about 1% of the expected count. In Ford and Maynard's model Maynard's own clues allow much more (for
example 92.1% for n = 7, k = 2). A plan for the step to Maynard's estimates was checked by another AI checking agent, which
upheld it with fixes, one of them a real repair of a step argued wrongly. It is written up as a plan, with its
status, in [notes/maynard-incomplete-norm-forms.md](notes/maynard-incomplete-norm-forms.md); it is not in the paper.

## Sources

- K. Ford and J. Maynard, *On the theory of prime-producing sieves*, arXiv:2407.14368v1 (2024): Theorems 6.3, 6.4,
  7.3, Lemma 5.3, Table 1 and its footnote, Section 6.
- J. Merikoski, *The polynomials X² + (Y² + 1)² and X² + (Y³ + Z³)² also capture their primes*, Proc. London Math.
  Soc. (3) 127 (2023), 1057–1133; arXiv:2112.03617v3: Theorem 24, Propositions 12 and 25, Definition 1, (4.2).
- Times of the steps above (Eastern time), from my working notes: numerical test, 26 October 20:51 to 27 October
  05:00; regions of the conjecture, finished 28 October 00:51; ceiling table, 28 October about 01:00 to 05:34;
  sieve for the real clues, 06:20 to 07:20, its check 07:57; the bridge, finished 12:15, its check 12:42; first
  draft of the paper 16:40 and first compile 16:42; the repeated-prime finding 18:45; referee read 18:57; fixes
  applied 19:17; title chosen 19:25; the last check of the drafts about 21:00.
- Section 10: the Li section was written into the paper on 29 October 2026 (morning) after the check of the step
  to Li's estimates (finished 06:50 Eastern time, verdict "upheld with fixes", eight fixes); the check of the plan
  for Maynard's norm forms finished at 06:42 (verdict "upheld with fixes", eight fixes). Li's paper as read:
  arXiv:2111.05403v1, its TeX source and PDF; the 2019 preprint on Li's home page; the journal version, Duke Math. J.
  171 (2022), 101–208, not read. Maynard's paper as read: arXiv:1507.05080v2 (28 October 2019). Heath-Brown, Acta
  Math. 186 (2001), 1–84.
- I did this work with the help of AI agents (Anthropic's Claude); see the README, "How this work was done".
