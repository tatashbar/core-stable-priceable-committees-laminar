# Code

Eleven Python 3 programs and six modules that they import. No program uses the network or writes a file; each
only prints. The saved output of each run is in `outputs/` (file name: the program's name, with the seed or the run added where a program was run several times), as produced by the commands below with Python 3.11 on a
Windows 11 machine (numpy 2.4.2, scipy 1.17.1), with LF line endings (on Windows compare with
`diff --strip-trailing-cr`). Run times are wall-clock times of these runs, made while up to fifteen other programs
were running on the same 16-core machine; alone they are shorter.

Run every command from the repository root. The programs put their own folder on the module path, so
`python3 -I -B code/<name>.py` works. Several programs check with `assert` statements: do not run them with
`python -O`. Numbers of statements refer to the note: Proposition 3.1, Definition 4.1 (q-stable PS priceability),
Conjecture 4.2, Lemma 4.3, Corollary 4.6, Lemma 5.2 (the size function), Construction 5.3, Theorem 5.4 (laminar
profiles), Corollary 5.6 (party lists), Remark 5.7, Lemma 6.1 (two-phase rule), Proposition 7.1 (the profile of
Brill, Freeman, Janson and Lackner), Example 7.2 and Proposition 7.3 (the separating example), Section 8
(computational evidence).

The statements of the note are established by its proofs; the programs check examples and finite instances, and
the searches are evidence only.

Packages: all programs except the floating-point searches use only the standard library (exact arithmetic with
`fractions`). `conjecture_search.py`, `rules_search.py`, `approval_laminar.py` and `twophase_float.py` need
`numpy`, and the first three also `scipy` (the HiGHS solver of `scipy.optimize.linprog`).

## Modules

- `exactlp.py`: an exact rational simplex (two-phase, Bland's rule) for small linear programs.
- `qstable_exact.py`: the exact linear program for Definition 4.1 (best margin q - max_d sum_{N_d} w M, capped at
  1), and `verify`, a separate routine that recomputes (B), (E), (PS) and (*) from a certificate.
- `qstable_float.py`: the same linear program in floating point (HiGHS), used only for search.
- `corecheck.py`: exact core check by enumeration of all sets T with |T| <= k and the maximal coalition.
- `rules.py`: floating-point sequential Phragmén, the Method of Equal Shares (MES) at a price, MES at the largest or
  smallest grid price r = q i/400 electing exactly k, MES's own payments, an EJR check and a float core check.
- `lamcheck.py`: the exact checker of Theorem 5.4 used by `laminar_exhaustive.py` (forest, size function,
  construction with every choice of Z up to 12, direct MES with random tie-breaking, price-system checks, core by
  brute force).

## Exact checks of the examples

### examples_check.py

Command: `python3 -I -B code/examples_check.py` (about 6 seconds).

Checks, exactly: the example after Corollary 4.6 (H = {a, b}; {a, b} has no price system; {a, d} at r = 3/10);
Example 7.2 and Proposition 7.3 (core by enumeration; the price system at 5/4; largest price 5/4 and least value
17/10 of the sum of M over the supporters of x, both by an exact linear program; the hand bound 8/5; MES elects
exactly {a, b, c, d} at r = 6/5 and 5/4, all five candidates at 20/17, and {a, b, c, x} at 5/4 + 1/1000; the best
margin of each committee of size 4, which is 2/5 for {a, b, c, x}); Remark 5.7 (two parties, r = 1 and r = 1/2);
Phragmén's own payments for one voter type approving three candidates, k = 2 (open problem 3 of Section 8); and
the example showing that the sets affordable at price 1 do not form a matroid (Section 8).

Does not check: the MES statements are checked at the listed prices only (the interval (20/17, 5/4] is shown in the
proof of Proposition 7.3).

### bfjl_example.py

Command: `python3 -I -B code/bfjl_example.py` (about 7 minutes).

Checks, exactly, on the profile of Proposition 7.1: the run of sequential Phragmén, with all candidates attaining
the minimal time at each step (ties occur only between clones); the EJR violation; the price system for
{a, c2, ..., c12} at price 5/3 with `verify` and the stability inequality; core stability of that committee by
enumeration; and, with the exact linear program, which of the 91 committees of size 12 are q-stably PS-priceable
(5 are) and the best margin of Phragmén's committee (-2/13).

### k3_mes.py

Command: `python3 -I -B code/k3_mes.py` (about 10 seconds).

The k = 3 example of Section 8: three voter types with weights 0.3768, 0.3212, 0.3019; MES at the first grid
price n s/4000 at which it elects exactly 3 candidates (s = 985, r = 1969803/8000000, below q = 0.3333) elects
{2, 4, 6}, and its own payments give sum_{N_3} w M = 1.0815 q (printed as a float of an exact value), so (*) fails.

## Exact checks of Theorem 5.4 and Corollary 5.6

### laminar_random_check.py

Command: `python3 -I -B code/laminar_random_check.py 0 20000` (about 6 minutes).

One random laminar profile per seed (1 to 8 nodes, 1 to 3 clones per node, voter mass at nodes and abstainers,
integer, small or rational weights; k from 1 to the number of approved candidates plus one, seeds with fewer
approved candidates than k skipped). It computes r*, the tight nodes, one set Z and the committee of
Construction 5.3 from the closed form, and asserts (B), (E), (PS), sum_{N_d} w M <= r* < q, r*(k+1) <= n and
|W| = k; when more than k candidates are approved it runs MES at r* directly (ties towards smaller depth) and
asserts that it buys s_u(r*) clones at every node; when at most 9 candidates are approved it asserts core
stability by enumeration. Output: 16549 profiles certified, 3451 seeds skipped, 1474 with at least two tight nodes,
9425 with the core enumerated, 13622 with more than k approved candidates.

Does not check: only one choice of Z per profile; core only for at most 9 approved candidates.

### laminar_exhaustive.py

Commands (about 7, 9 and 4 minutes):
`python3 -I -B code/laminar_exhaustive.py exh 3 3 1,2,3`,
`python3 -I -B code/laminar_exhaustive.py exh 4 2 1,2`,
`python3 -I -B code/laminar_exhaustive.py rand 16 700`.

A second exact checker, written separately from `laminar_random_check.py`. The `exh` runs take every forest
(parent array) on 3 (respectively 4) nodes, every number of clones per node up to 3 (respectively 2), every own
weight per node in {none, 1, 2, 3} (respectively {none, 1, 2}), abstainers of weight 0 or 1, and every k from 1 to
the number of approved candidates; "none" makes a node merge with a child or carry unapproved candidates, so smaller
forests are covered. The `rand` run takes 16 x 700 random laminar profiles (1 to 8 nodes, depth up to 8, 1 to 3
clones, 1 to 2 voter types per node, integer, rational, small or equal weights, abstainers, 0 to 2 unapproved
candidates). For every profile and every choice of Z (sampled when there are more than 12), it checks |W| = k,
(B), (E), (PS), sum_{N_d} w M <= r* <= n/(k+1) < q, a direct MES run (random tie-breaking) at r* and just above r*
against s_u(r*) and s_u(r*+), core stability by brute force at q = n/k, and that no T has w(S) > |T| n/(k+1)
(core at every quota in (n/(k+1), n/k]). It uses 8 worker processes.
Output: N = 3: 101736 (profile, k) pairs, 113316 constructions, 29268 with at least two tight nodes; N = 4:
285120 pairs, 338716 constructions, 125880 with two or more tight nodes; random: 11200 profiles, 11605
constructions, 1021 with two or more tight nodes; no failure in any run.

Does not check: core+ directly (Lemma 4.3(c) derives it from the characterization of Becker, Greger and Peters).

### partylist_check.py

Command: `python3 -I -B code/partylist_check.py` (about 40 seconds).

20000 random party-list draws (1 to 6 parties, integer weights 1 to 30, lists of length 1 to 5, k = 1 to 8; draws
with fewer list candidates than k skipped). D'Hondt with caps at the price pi_lo of Corollary 5.6 (or min_j n_j/s_j
when every list is filled) with equal payments pi/n_j is checked with `verify`, and, when some list is unfilled,
pi_lo (k+1) <= n and sum_{N_d} w M <= pi_lo. Output: 16667 instances verified, 15709 of them with an unfilled list.

## Two-phase rule (Lemma 6.1)

### twophase_exact.py

Command: `python3 -I -B code/twophase_exact.py 1 1000` (about 6 minutes).

Random high-laminar profiles with exact rational weights (see the header of the program). For every grid price
r = q i/400 below q at which the two-phase rule buys exactly k candidates, its own payments are checked with
`verify`. Output keys: `prof` profiles, `ok`/`fail` (profile, price) pairs, `noexact` profiles without an exact-k
grid price. Output: 519 profiles, 57834 pairs certified, 0 failures, 50 profiles without an exact-k grid price.

### twophase_float.py

Commands: `python3 -I -B code/twophase_float.py 1 2000` and `python3 -I -B code/twophase_float.py 2 2000`
(about 8 and 9 minutes).

Floating point. For each high-laminar profile, the first grid price r = q i/2000 at which the two-phase rule buys
exactly k candidates, and (PS) and (*) for its own payments there. Output keys are explained in the header.
Output: 679 and 729 profiles, an exact-k grid price for every one, no failure of (*).

## Floating-point searches (Section 8)

### conjecture_search.py

Commands: `python3 -I -B code/conjecture_search.py S 60000` for S = 1, 2, 3 (about 60 minutes each).

60000 random weighted profiles per seed (m = 4 to 8, 2 to 8 voter types, Dirichlet weights, k = 2 to 5). The
committees are tried with the floating-point LP until one has margin above 1e-9; such a pass is not re-checked
exactly. Profiles with no pass are re-solved with the exact LP: ARTIFACT if a certified committee exists, REALFAIL
otherwise. Output: 180000 profiles in all, 2 + 1 + 8 = 11 float failures, all ARTIFACT (each with a voter type of
weight below 1e-9), no REALFAIL.

### rules_search.py

Commands (about 59, 58, 58, 50 and 48 minutes): `python3 -I -B code/rules_search.py 21 20000 2,3`,
`python3 -I -B code/rules_search.py 41 10000 4,5,6`, `python3 -I -B code/rules_search.py 42 10000 4,5,6`,
`python3 -I -B code/rules_search.py 61 5000 6,7,8`, `python3 -I -B code/rules_search.py 62 5000 6,7,8`.

Sequential Phragmén and MES at the largest and smallest exact-k grid price, on random profiles with every weight at
least 1e-3. Each committee is tested with LP-optimized payments (not the rule's own): float pass, or exact
re-solution; a committee without an exact certificate is a FAIL, and its core is then checked exactly. EJR is
checked in floating point. Output, over the five runs (50000 profiles): Phragmén 50000 committees, 0 failures,
0 EJR failures; MES at the largest exact-k grid price 49909 committees, 4 failures; at the smallest 49909
committees, 13 failures; the smallest k with a failure is 3; all 17 failing committees are core-stable.

### approval_laminar.py

Command: `python3 -I -B code/approval_laminar.py 5 2000` (about 34 minutes).

Random profiles whose approval sets form a laminar family. Phragmén's committee with LP-optimized payments (float),
and MES's own payments at the exact-k grid prices r = q i/2000 (float); see the header for the output keys.
Output: 2000 profiles; Phragmén passed in all; MES's own payments failed (*) at the lowest exact-k grid price on
45 profiles and at some exact-k grid price on 211; no MES committee at the lowest exact-k price was blocked.
