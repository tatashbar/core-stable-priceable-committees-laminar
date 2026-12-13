# The k = 3 example of Section 8: MES's own payments can violate (*) at an exact-k price below q.
#
# Usage (from the repository root): python3 -I -B code/k3_mes.py
# Exact rationals. Three voter types {2,3,4,6}, {0,2,4,6}, {0,3,5,6} with weights 0.3768, 0.3212, 0.3019
# (n = 0.9999), m = 7, k = 3. MES at price r (budget 1 per unit of weight; ties in the equal-share level
# broken towards the lower candidate index) is run at r = n*s/4000, s = 1, 2, ...; at the first s at which
# it elects exactly 3 candidates the program prints the committee and, for every approved loser, the sum of
# the leftovers and the sum of w*M divided by q, for MES's own payments.
from fractions import Fraction as Fr
def mes(types, w, m, r):
    b = [Fr(1)] * len(types); W = []; pay = {}
    while True:
        best = None
        for c in range(m):
            if c in W: continue
            S = [j for j, A in enumerate(types) if c in A]
            if sum(w[j] * b[j] for j in S) < r: continue
            S.sort(key=lambda j: b[j]); paid = Fr(0); rem = sum(w[j] for j in S); rho = None
            for j in S:
                cr = (r - paid) / rem
                if cr <= b[j]: rho = cr; break
                paid += w[j] * b[j]; rem -= w[j]
            if rho is None: rho = b[S[-1]]
            if best is None or rho < best[0]: best = (rho, c)
        if best is None: return W, pay, b
        rho, c = best; W.append(c)
        for j, A in enumerate(types):
            if c in A:
                p = min(b[j], rho); pay[(j, c)] = p; b[j] -= p
types = [frozenset(A) for A in [[2,3,4,6],[0,2,4,6],[0,3,5,6]]]
w = [Fr(3768,10000), Fr(3212,10000), Fr(3019,10000)]; m = 7; k = 3
n = sum(w); q = n / k
steps = 4000; found = None
for s in range(1, steps):
    r = n * Fr(s, steps)
    W, pay, b = mes(types, w, m, r)
    if len(W) == k: found = r; break
print('lowest exact-3 grid price', found, float(found), 'q', float(q))
W, pay, b = mes(types, w, m, found)
print('W', W)
for d in set(range(m)) - set(W):
    Nd = [j for j, A in enumerate(types) if d in A]
    if not Nd: continue
    Ms = sum(w[j] * max([b[j]] + [p for (jj, c), p in pay.items() if jj == j]) for j in Nd)
    L = sum(w[j] * b[j] for j in Nd)
    print(' loser', d, 'sum leftover', float(L), '<= r', L <= found, ' sum M / q', float(Ms / q))
