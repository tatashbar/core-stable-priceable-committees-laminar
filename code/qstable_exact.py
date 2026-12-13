# Module (not a program): exact test of q-stable PS-priceability for weighted voter types.
#
# A profile is given by voter types: types[j] is a set of approved candidates (0..m-1) and w[j] > 0 its
# weight; n = sum(w), q = n/k. A committee W is q-stably PS-priceable (Definition 4.1 of the note) iff there
# are r > 0 and payments y_jc >= 0 per unit of weight (j a type, c in W and approved by j) with
#   (B)   sum_c y_jc <= 1, leftover l_j = 1 - sum_c y_jc,
#   (E)   sum_j w_j y_jc = r for every c in W,
#   (PS)  sum_{j in N_d} w_j l_j <= r for every loser d with N_d non-empty,
#   (*)   sum_{j in N_d} w_j max(l_j, max_c y_jc) < q for every such loser d.
# Equal payments within a type are without loss of generality (the conditions are convex).
# qstable_exact maximizes the margin eps in sum_{N_d} w M + eps <= q (capped at eps <= 1) with the exact
# simplex of exactlp.py; if eps > 0 it extracts a certificate and checks it with verify(), a separate
# routine that recomputes (B), (E), (PS) and (*) from the payments alone.
from fractions import Fraction as Fr
from exactlp import lp_max
import itertools


def build(types, w, W, m, k, eps_lb=None, obj='eps'):
    n = sum(w); q = n / k; W = set(W)
    idx = {}
    for j, A in enumerate(types):
        for c in sorted(W & A): idx[(j, c)] = len(idx)
    nt = len(types); ny = len(idx); R = ny; Mo = ny + 1; E = ny + 1 + nt; nv = E + 1
    # variable E stores e = eps + 1 >= 0 ; eps <= 1 enforced by e <= 2
    Aub = []; bub = []; Aeq = []; beq = []
    Z = lambda: [Fr(0)] * nv
    for j, A in enumerate(types):
        row = Z()
        for c in W & A: row[idx[(j, c)]] = Fr(1)
        Aub.append(row); bub.append(Fr(1))
        row = Z(); row[Mo + j] = Fr(-1)
        for c in W & A: row[idx[(j, c)]] -= 1
        Aub.append(row); bub.append(Fr(-1))           # M_j >= 1 - sum y
        for c in W & A:
            row = Z(); row[idx[(j, c)]] = Fr(1); row[Mo + j] = Fr(-1); Aub.append(row); bub.append(Fr(0))
        row = Z(); row[Mo + j] = Fr(1); Aub.append(row); bub.append(Fr(1))
    for c in W:
        row = Z(); row[R] = Fr(-1)
        for j, A in enumerate(types):
            if c in A: row[idx[(j, c)]] = w[j]
        Aeq.append(row); beq.append(Fr(0))
    for d in range(m):
        if d in W: continue
        N = [j for j, A in enumerate(types) if d in A]
        if not N: continue
        row = Z(); row[R] = Fr(-1); const = Fr(0)
        for j in N:
            const += w[j]
            for c in W & types[j]: row[idx[(j, c)]] -= w[j]
        Aub.append(row); bub.append(-const)
        row = Z(); row[E] = Fr(1)
        for j in N: row[Mo + j] = w[j]
        Aub.append(row); bub.append(q + 1)            # sum w M + (e-1) <= q
    row = Z(); row[E] = Fr(1); Aub.append(row); bub.append(Fr(2))
    if eps_lb is not None:
        row = Z(); row[E] = Fr(-1); Aub.append(row); bub.append(-(eps_lb + 1))
    c = Z()
    if obj == 'eps': c[E] = Fr(1)
    else: c[R] = Fr(1)
    return c, Aub, bub, Aeq, beq, idx, R, Mo, E


def verify(types, w, W, m, k, r, y):
    """Separate exact check of a certificate (r, y); returns (ok, reason)."""
    n = sum(w); q = n / k; W = set(W)
    if r <= 0: return False, 'r<=0'
    l = []
    Mx = []
    for j, A in enumerate(types):
        s = sum(y.get((j, c), Fr(0)) for c in W & A)
        if any(y.get((j, c), 0) < 0 for c in W & A) or s > 1: return False, 'budget'
        l.append(1 - s); Mx.append(max([1 - s] + [y.get((j, c), Fr(0)) for c in W & A]))
    for c in W:
        if sum(w[j] * y.get((j, c), Fr(0)) for j, A in enumerate(types) if c in A) != r: return False, 'price'
    for d in set(range(m)) - W:
        N = [j for j, A in enumerate(types) if d in A]
        if not N: continue
        if sum(w[j] * l[j] for j in N) > r: return False, ('PS', d)
        if sum(w[j] * Mx[j] for j in N) >= q: return False, ('star', d)
    return True, 'ok'


def qstable_exact(types, w, W, m, k):
    """Returns (eps, certificate) with eps the exact best margin (capped at 1; None if no price system);
    the certificate (r, y) is returned only when eps > 0 and has passed verify()."""
    w = [Fr(x) for x in w]; types = [frozenset(A) for A in types]
    c, Aub, bub, Aeq, beq, idx, R, Mo, E = build(types, w, W, m, k)
    st, val, x = lp_max(c, Aub, bub, Aeq, beq)
    if st != 'opt': return None, None
    eps = val - 1
    if eps <= 0: return eps, None
    c, Aub, bub, Aeq, beq, idx, R, Mo, E = build(types, w, W, m, k, eps_lb=eps / 2, obj='r')
    st, val, x = lp_max(c, Aub, bub, Aeq, beq)
    if st != 'opt' or val <= 0: return Fr(-1), None
    y = {key: x[i] for key, i in idx.items()}
    ok, why = verify(types, w, W, m, k, x[R], y)
    assert ok, why
    return eps, (x[R], y)


def best_committee(types, w, m, k):
    """First committee (in lexicographic order) with an exact certificate, or (None, None, None)."""
    for W in itertools.combinations(range(m), k):
        e, cert = qstable_exact(types, w, W, m, k)
        if e is not None and e > 0:
            return W, e, cert
    return None, None, None
