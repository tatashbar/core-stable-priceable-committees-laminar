# Exact checks of the small examples of the note (all arithmetic in Fractions; LPs with exactlp.py).
#
# Usage (from the repository root): python3 -I -B code/examples_check.py
#   1. The example after Corollary 4.6: n = 1, k = 2.
#   2. Example 7.2 and Proposition 7.3: 6 voters, k = 4, committee {a, b, c, d}.
#   3. Remark 5.7 (why the lowest price): two parties of weight 1, k = 2.
#   4. Phragmen's own payments with one voter type approving three candidates, k = 2 (Section 8, open problem 3).
#   5. The family of sets affordable at price 1 is not a matroid (Section 8).
# Every claim is an assertion; the program prints the values it checks and ends with 'all checks passed'.
import itertools, os, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from fractions import Fraction as Fr
from exactlp import lp_max
from corecheck import core_block


def price_lp(types, w, W, m, k, objective):
    """Exact LP over price systems (r, y) for W with equal payments within a voter type.
    objective 'maxr': the largest price r of a price system ((B), (E), (PS));
    objective 'minstar': the least value of max over approved losers d of sum_{N_d} w M.
    Returns (status, value)."""
    W = sorted(W); idx = {}
    for j, A in enumerate(types):
        for c in W:
            if c in A: idx[(j, c)] = len(idx)
    ny = len(idx); R = ny; M0 = ny + 1; Zv = M0 + len(types); nv = Zv + 1
    Aub, bub, Aeq, beq = [], [], [], []
    def row(): return [Fr(0)] * nv
    for j, A in enumerate(types):
        rr = row()
        for c in W:
            if c in A: rr[idx[(j, c)]] = Fr(1)
        Aub.append(rr); bub.append(Fr(1))                      # (B)
        rr = row(); rr[M0 + j] = Fr(-1)
        for c in W:
            if c in A: rr[idx[(j, c)]] = Fr(-1)
        Aub.append(rr); bub.append(Fr(-1))                     # M_j >= leftover
        for c in W:
            if c in A:
                rr = row(); rr[idx[(j, c)]] = Fr(1); rr[M0 + j] = Fr(-1); Aub.append(rr); bub.append(Fr(0))
    for c in W:
        rr = row(); rr[R] = Fr(-1)
        for j, A in enumerate(types):
            if c in A: rr[idx[(j, c)]] = w[j]
        Aeq.append(rr); beq.append(Fr(0))                      # (E)
    for d in range(m):
        if d in W: continue
        N = [j for j, A in enumerate(types) if d in A]
        if not N: continue
        rr = row(); rr[R] = Fr(-1); const = Fr(0)
        for j in N:
            const += w[j]
            for c in W:
                if c in types[j]: rr[idx[(j, c)]] -= w[j]
        Aub.append(rr); bub.append(-const)                     # (PS)
        rr = row(); rr[Zv] = Fr(-1)
        for j in N: rr[M0 + j] = w[j]
        Aub.append(rr); bub.append(Fr(0))                      # sum_{N_d} w M <= z
    obj = row()
    if objective == 'maxr': obj[R] = Fr(1)
    else: obj[Zv] = Fr(-1)
    rr = row(); rr[R] = Fr(-1); Aub.append(rr); bub.append(Fr(0))
    st, val, x = lp_max(obj, Aub, bub, Aeq, beq)
    if st != 'opt': return st, None
    return st, (val if objective == 'maxr' else -val)


def check_price_system(types, w, W, m, r, y):
    """(B), (E), (PS) for payments y[(j, c)] per unit of weight; returns {loser: (sum w l, sum w M)}."""
    W = set(W); out = {}
    l, M = [], []
    for j, A in enumerate(types):
        ps = [y.get((j, c), Fr(0)) for c in sorted(W & A)]
        assert all(p >= 0 for p in ps) and sum(ps) <= 1, ('B', j)
        assert all(c in A and c in W for (jj, c) in y if jj == j)
        l.append(1 - sum(ps)); M.append(max([1 - sum(ps)] + ps))
    for c in W:
        assert sum(w[j] * y.get((j, c), Fr(0)) for j, A in enumerate(types) if c in A) == r, ('E', c)
    for d in range(m):
        if d in W: continue
        N = [j for j, A in enumerate(types) if d in A]
        if not N: continue
        sl = sum(w[j] * l[j] for j in N); sm = sum(w[j] * M[j] for j in N)
        assert sl <= r, ('PS', d)
        out[d] = (sl, sm)
    return out


def mes_exact(types, w, m, r):
    """MES at price r, budget 1 per unit of weight; ties in the equal-share level towards lower index."""
    b = [Fr(1)] * len(types); W = []; pay = {}
    while True:
        best = None
        for c in range(m):
            if c in W: continue
            S = [j for j, A in enumerate(types) if c in A]
            if not S or sum(w[j] * b[j] for j in S) < r: continue
            S.sort(key=lambda j: b[j]); paid = Fr(0); rem = sum(w[j] for j in S); rho = None
            for j in S:
                cr = (r - paid) / rem
                if cr <= b[j]: rho = cr; break
                paid += w[j] * b[j]; rem -= w[j]
            if best is None or rho < best[0]: best = (rho, c)
        if best is None: return W, pay, b
        rho, c = best; W.append(c)
        for j, A in enumerate(types):
            if c in A:
                p = min(b[j], rho); pay[(j, c)] = p; b[j] -= p


# ------------------------------------------------------------------ 1. n = 1, k = 2
print('1. Example after Corollary 4.6: n = 1, k = 2, q = 1/2')
a, b, d = 0, 1, 2
types = [frozenset({a, b}), frozenset({d})]; w = [Fr(51, 100), Fr(49, 100)]; m, k = 3, 2; q = sum(w) / k
H = [c for c in range(m) if sum(w[j] for j, A in enumerate(types) if c in A) >= q]
assert H == [a, b]
st, val = price_lp(types, w, [a, b], m, k, 'maxr')
assert st == 'infeasible'
print('   H =', H, '; {a,b} has no price system (exact LP status: %s)' % st)
y = {(0, a): Fr(3, 10) / w[0], (1, d): Fr(3, 10) / w[1]}
out = check_price_system(types, w, [a, d], m, Fr(3, 10), y)
assert out[b][1] == Fr(3, 10) and Fr(3, 10) < q
print('   {a,d} at r = 3/10: (B), (E), (PS) hold; sum over N_b of w M =', out[b][1], '< q')

# ------------------------------------------------------------------ 2. separating example
print('2. Example 7.2: candidates a, b, c, d, x; k = 4; voters {x} x1, {a,b,c,d,x} x3, {a,b,c,d} x2')
a, b, c, d, x = range(5)
types = [frozenset({x}), frozenset({a, b, c, d, x}), frozenset({a, b, c, d})]
w = [Fr(1), Fr(3), Fr(2)]; m, k = 5, 4; n = sum(w); q = n / k
W = [a, b, c, d]
assert n == 6 and q == Fr(3, 2)
sup = [sum(w[j] for j, A in enumerate(types) if cc in A) for cc in range(m)]
print('   n =', n, ' q =', q, ' supports (a,b,c,d,x) =', [str(s) for s in sup])
blk = core_block(types, w, m, k, W)
assert blk is None
print('   core: no blocking set T (enumeration of all T with |T| <= k)')
y = {(j, cc): Fr(1, 4) for j in (1, 2) for cc in W}
out = check_price_system(types, w, W, m, Fr(5, 4), y)
print('   price system at r = 5/4 (each of the five voters pays 1/4 to each winner): (B), (E), (PS) hold;'
      ' sum over N_x of w*leftover =', out[x][0])
st, rmax = price_lp(types, w, W, m, k, 'maxr')
assert st == 'opt' and rmax == Fr(5, 4)
print('   largest price of a price system for W (exact LP):', rmax)
lb = sum(w[j] * Fr(1, len(A & set(W)) + 1) for j, A in enumerate(types) if x in A)
assert lb == Fr(8, 5) and lb > q
st, zmin = price_lp(types, w, W, m, k, 'minstar')
assert st == 'opt' and zmin == Fr(17, 10) and zmin > q
print('   hand bound: sum over N_x of M >= 1 + 3/5 =', lb, '> q; exact minimum over all price systems:', zmin)
for r in (Fr(6, 5), Fr(5, 4)):
    Wm, pay, bud = mes_exact(types, w, m, r)
    assert sorted(Wm) == W
    print('   MES at r =', r, 'elects', sorted(Wm))
Wm, pay, bud = mes_exact(types, w, m, Fr(20, 17))
assert len(Wm) == 5
print('   MES at r = 20/17 elects all 5 candidates')
Wm, pay, bud = mes_exact(types, w, m, Fr(5, 4) + Fr(1, 1000))
assert sorted(Wm) == [a, b, c, x]
print('   MES at r = 5/4 + 1/1000 elects', ''.join('abcdx'[cc] for cc in sorted(Wm)), '(not W)')
Wm, pay, bud = mes_exact(types, w, m, Fr(5, 4))
assert all(v == Fr(1, 4) for v in pay.values())
print('   MES at r = 5/4 pays 1/4 per voter and winner, i.e. exactly the price system above')
print('   other committees of size 4 (exact best margin q - max_d sum_{N_d} w M, or no price system):')
for Wc in itertools.combinations(range(m), k):
    st, z = price_lp(types, w, list(Wc), m, k, 'minstar')
    print('     ', ''.join('abcdx'[cc] for cc in Wc), 'no price system' if st != 'opt' else 'margin %s' % (q - z))
st, z = price_lp(types, w, [a, b, c, x], m, k, 'minstar')
assert st == 'opt' and z < q

# ------------------------------------------------------------------ 3. remark on the lowest price
print('3. Remark 5.7: two parties of weight 1 with lists of length 2, k = 2 (n = 2, q = 1)')
types = [frozenset({0, 1}), frozenset({2, 3})]; w = [Fr(1), Fr(1)]; m, k = 4, 2; q = Fr(1)
for r in (Fr(1), Fr(1, 2)):
    y = {(0, 0): r, (1, 2): r}
    out = check_price_system(types, w, [0, 2], m, r, y)
    print('   r =', r, ': max over losers of sum w M =', max(v[1] for v in out.values()))
    if r == 1: assert max(v[1] for v in out.values()) == q
    else: assert max(v[1] for v in out.values()) == Fr(1, 2)

# ------------------------------------------------------------------ 4. Phragmen's own payments
print("4. Open problem 3: one voter type of weight 1 approving {a,b,c}, k = 2: Phragmen's own payments")
# Phragmen elects a at t = 1 and b at t = 2 (ties among clones); the money spent on each is 1, so at
# price 1/t_k = 1/2 the payments per unit of weight are 1/2 and 1/2 and the leftover is 0.
types = [frozenset({0, 1, 2})]; w = [Fr(1)]; m, k = 3, 2; q = Fr(1, 2)
out = check_price_system(types, w, [0, 1], m, Fr(1, 2), {(0, 0): Fr(1, 2), (0, 1): Fr(1, 2)})
assert out[2][1] == q
print('   sum over N_c of w M =', out[2][1], '= q, so (*) fails with equality')
st, z = price_lp(types, w, [0, 1], m, k, 'minstar')
assert z == Fr(1, 3)
print('   with other payments the least value is', z, '< q')

# ------------------------------------------------------------------ 5. not a matroid
print('5. Section 8: four voters of weight 1/2 approving {x,a}, {x,c}, {a}, {c}; X affordable at price 1 iff '
      '|Y| <= w(union of N_c, c in Y) for all Y in X')
x, a, c = 0, 1, 2
types = [frozenset({x, a}), frozenset({x, c}), frozenset({a}), frozenset({c})]; w = [Fr(1, 2)] * 4
def affordable(X):
    for s in range(1, len(X) + 1):
        for Y in itertools.combinations(X, s):
            if len(Y) > sum(w[j] for j, A in enumerate(types) if A & set(Y)): return False
    return True
assert affordable([x]) and not affordable([x, a]) and not affordable([x, c]) and affordable([a, c])
print('   {x} is affordable and maximal ({x,a}, {x,c} are not affordable); {a,c} is affordable')
print('all checks passed')
