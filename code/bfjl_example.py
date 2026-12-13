# Exact checks for the profile of Brill, Freeman, Janson and Lackner on which sequential Phragmen violates EJR
# (Example 6.9 of the journal version; Example 6 of arXiv:2102.12305v2): Proposition 7.1 of the note.
#
# Usage (from the repository root): python3 -I -B code/bfjl_example.py
# Profile (24 voters, k = 12, q = 2): 2 x {a,b,c1}, 6 x {c1..c12}, 2 x {a,b,c2}, 5 x {c2..c12}, 9 x {c3..c12}.
# The program (1) runs sequential Phragmen in exact arithmetic and reports, at every step, all candidates
# attaining the minimal time (to show that ties occur only between clones); (2) checks the EJR violation;
# (3) checks the explicit price system for {a, c2, ..., c12} at price 5/3 ((B), (E), (PS), (*), and the
# stability inequality sum_{N_d} w M <= r); (4) checks core stability of that committee by enumeration;
# (5) computes with the exact LP of qstable_exact.py, for every committee of size 12, whether it is
# q-stably PS-priceable, and the best margin of Phragmen's committee.
import itertools, os, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from fractions import Fraction as Fr
from qstable_exact import qstable_exact, verify
from corecheck import core_block
from exactlp import lp_max

names = ['a', 'b'] + ['c%d' % i for i in range(1, 13)]
a, b = 0, 1
c = lambda i: i + 1                       # c(1) = 2, ..., c(12) = 13
types = [frozenset({a, b, c(1)}), frozenset(c(i) for i in range(1, 13)), frozenset({a, b, c(2)}),
         frozenset(c(i) for i in range(2, 13)), frozenset(c(i) for i in range(3, 13))]
w = [Fr(2), Fr(6), Fr(2), Fr(5), Fr(9)]
m, k = 14, 12; n = sum(w); q = n / k
assert n == 24 and q == 2
fmt = lambda S: '{' + ','.join(names[x] for x in sorted(S)) + '}'
sup = lambda x: frozenset(j for j, A in enumerate(types) if x in A)

# (1) sequential Phragmen, exact
print('(1) sequential Phragmen')
load = [Fr(0)] * len(types); W = []
for step in range(k):
    ts = {}
    for x in range(m):
        if x in W: continue
        N = sup(x)
        ts[x] = (1 + sum(w[j] * load[j] for j in N)) / sum(w[j] for j in N)
    t = min(ts.values()); tied = [x for x in ts if ts[x] == t]
    assert all(sup(x) == sup(tied[0]) for x in tied), 'tie between non-clones'
    e = tied[0]; W.append(e)
    for j in sup(e): load[j] = t
    print('   step %2d: elect %-3s at t = %s (%.5f); tied clones: %d' % (step + 1, names[e], t, float(t), len(tied) - 1))
assert set(W) == set(range(2, 14))
print('   committee', fmt(W))

# (2) EJR
group = [0, 2]
assert sum(w[j] for j in group) == 2 * q and len(types[0] & types[2]) == 2
assert all(len(types[j] & set(W)) == 1 for j in group)
print('(2) the 4 voters approving {a,b,c1} or {a,b,c2} have weight 4 = 2q, approve {a,b} jointly and have one '
      'winner each: EJR fails')

# (3) price system for W' = {a, c2, ..., c12} at r = 5/3
print("(3) price system for W' = {a, c2, ..., c12} at r = 5/3")
Wp = {a} | set(range(c(2), c(12) + 1)); r = Fr(5, 3)
y = {(0, a): Fr(1, 2), (2, a): Fr(1, 3), (2, c(2)): Fr(1, 3)}
for j in (1, 3):
    for x in range(c(2), c(12) + 1): y[(j, x)] = Fr(1, 11)
for x in range(c(3), c(12) + 1): y[(4, x)] = Fr(2, 27)
ok, why = verify(types, w, Wp, m, k, r, y)
assert ok, why
spend = {j: sum(v for (jj, x), v in y.items() if jj == j) for j in range(len(types))}
lo = {j: 1 - spend[j] for j in spend}
M = {j: max([lo[j]] + [v for (jj, x), v in y.items() if jj == j]) for j in spend}
print('   spending per voter of the five types:', [str(spend[j]) for j in range(5)])
for d in sorted(set(range(m)) - Wp):
    N = sup(d)
    sl = sum(w[j] * lo[j] for j in N); sm = sum(w[j] * M[j] for j in N)
    assert sl <= r and sm <= r < q
    print('   loser %-2s: sum of w*leftover = %s <= r, sum of w*M = %s <= r = 5/3 < q = 2' % (names[d], sl, sm))

# (4) core of W'
assert core_block(types, w, m, k, Wp) is None
print("(4) W' is core-stable (enumeration of all T with |T| <= 12)")

# (5) all committees of size 12
print('(5) exact LP for every committee of size 12')
good = []
for Wc in itertools.combinations(range(m), k):
    eps, cert = qstable_exact(types, w, Wc, m, k)
    if eps is not None and eps > 0: good.append((eps, Wc))
eps_ph, cert_ph = qstable_exact(types, w, W, m, k)
print('   committees: %d; q-stably PS-priceable: %d' % (len(list(itertools.combinations(range(m), k))), len(good)))
for eps, Wc in sorted(good, key=lambda t: (-t[0], t[1])):
    print('     ', fmt(Wc), 'best margin q - max_d sum_{N_d} w M =', eps)
print("   Phragmen's committee: best margin", eps_ph, '(not positive)')
assert eps_ph <= 0
print('all checks passed')
