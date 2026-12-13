# Module (not a program): floating-point test of q-stable PS-priceability (search only).
#
# Same linear program as qstable_exact.py (variables: payments y_jc per type, price r, values M_j, margin eps),
# solved in floating point with HiGHS through scipy.optimize.linprog. qstable_margin returns the best margin
# eps in sum_{N_d} w M + eps <= q (capped at 1), or None if the committee has no price system, or -1.0 if the
# margin is positive but no price r > 1e-9 attains half of it. The result is NOT exact: the search programs
# treat a margin above 1e-9 as a pass without an exact recheck, and re-solve every apparent failure exactly
# with qstable_exact.py.
import numpy as np
from scipy.optimize import linprog


def qstable_margin(types, w, W, m, k):
    n = sum(w); q = n / k; W = set(W); idx = {}
    for j, A in enumerate(types):
        for c in W & A: idx[(j, c)] = len(idx)
    nt = len(types); ny = len(idx); R = ny; Mo = ny + 1; E = ny + 1 + nt; nv = E + 1
    Aub = []; bub = []; Aeq = []; beq = []
    for j, A in enumerate(types):
        row = np.zeros(nv)
        for c in W & A: row[idx[(j, c)]] = 1
        Aub.append(row); bub.append(1)                     # sum_c y_jc <= 1
        row = np.zeros(nv); row[Mo + j] = -1
        for c in W & A: row[idx[(j, c)]] -= 1
        Aub.append(row); bub.append(-1)                    # M_j >= 1 - sum y
        for c in W & A:
            row = np.zeros(nv); row[idx[(j, c)]] = 1; row[Mo + j] = -1; Aub.append(row); bub.append(0)
    for c in W:
        row = np.zeros(nv); row[R] = -1
        for j, A in enumerate(types):
            if c in A: row[idx[(j, c)]] = w[j]
        Aeq.append(row); beq.append(0)
    for d in range(m):
        if d in W: continue
        N = [j for j, A in enumerate(types) if d in A]
        if not N: continue
        row = np.zeros(nv); row[R] = -1; const = 0
        for j in N:
            const += w[j]
            for c in W & types[j]: row[idx[(j, c)]] -= w[j]
        Aub.append(row); bub.append(-const)                # PS: leftover <= r
        row = np.zeros(nv); row[E] = 1
        for j in N: row[Mo + j] = w[j]
        Aub.append(row); bub.append(q)                     # sum w M + eps <= q
    obj = np.zeros(nv); obj[E] = -1
    bnd = [(0, 1)] * ny + [(0, None)] + [(0, 1)] * nt + [(None, 1)]
    r = linprog(obj, A_ub=np.array(Aub), b_ub=bub, A_eq=np.array(Aeq) if Aeq else None,
                b_eq=beq if Aeq else None, bounds=bnd, method='highs')
    if r.status != 0: return None
    eps = -r.fun
    if eps <= 1e-9: return eps
    row = np.zeros(nv); row[E] = -1; Aub.append(row); bub.append(-eps / 2)
    obj = np.zeros(nv); obj[R] = -1
    r2 = linprog(obj, A_ub=np.array(Aub), b_ub=bub, A_eq=np.array(Aeq) if Aeq else None,
                 b_eq=beq if Aeq else None, bounds=bnd, method='highs')
    if r2.status != 0 or r2.x[R] <= 1e-9: return -1.0
    return eps
