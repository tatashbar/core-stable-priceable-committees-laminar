# Exact check of Corollary 5.6 (D'Hondt at the lowest Jefferson price) on random party-list profiles.
#
# Usage (from the repository root): python3 -I -B code/partylist_check.py
# 20000 random draws (seed 1): 1..6 parties with integer weights 1..30 and lists of length 1..5, k = 1..8;
# draws with fewer list candidates than k are skipped. D'Hondt with caps (ties towards the lower party index)
# gives the allocation; the price is pi_lo = max over parties with unfilled lists of n_j/(s_j+1) (if every
# list is filled, which happens only when exactly k candidates are approved, the price min_j n_j/s_j is used),
# and every voter of party j pays pi/n_j to each elected candidate of j. The program checks with verify() of
# qstable_exact.py that this is a price system satisfying (B), (E), (PS) and (*), and in addition that
# sum_{N_d} w M <= pi for every loser and pi <= n/(k+1) whenever some list is unfilled.
import os, random, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from fractions import Fraction as Fr
from qstable_exact import verify

random.seed(1); cnt = 0; unfilled_cases = 0
for it in range(20000):
    P = random.randint(1, 6); k = random.randint(1, 8)
    L = [random.randint(1, 5) for _ in range(P)]
    if sum(L) < k: continue
    nj = [Fr(random.randint(1, 30)) for _ in range(P)]
    s = [0] * P
    for _ in range(k):
        j = max((j for j in range(P) if s[j] < L[j]), key=lambda j: (nj[j] / (s[j] + 1), -j)); s[j] += 1
    unfilled = [j for j in range(P) if s[j] < L[j]]
    lo = max([nj[j] / (s[j] + 1) for j in unfilled], default=Fr(0))
    hi = min(nj[j] / s[j] for j in range(P) if s[j] > 0)
    assert lo <= hi
    pi = lo if lo > 0 else hi
    cands = []; m = 0
    for j in range(P): cands.append(list(range(m, m + L[j]))); m += L[j]
    W = [c for j in range(P) for c in cands[j][:s[j]]]
    types = [frozenset(cands[j]) for j in range(P)]
    y = {(j, c): pi / nj[j] for j in range(P) for c in cands[j][:s[j]]}
    ok, why = verify(types, nj, W, m, k, pi, y)
    assert ok, (nj, L, k, s, pi, why)
    n = sum(nj)
    if unfilled:
        unfilled_cases += 1
        assert pi * (k + 1) <= n
        for j in unfilled:   # loser of party j: every voter has leftover 1 - s_j pi/n_j and payments pi/n_j
            lam = 1 - s[j] * pi / nj[j]
            assert nj[j] * max(lam, pi / nj[j] if s[j] > 0 else 0) <= pi
    cnt += 1
print("party-list instances verified exactly:", cnt, "(with an unfilled list:", unfilled_cases, ")")
