# Module (not a program): exact rational linear programming.
# Two-phase dense simplex with Bland's rule, in Python Fractions; meant for small instances only.
# lp_max(c, A_ub, b_ub, A_eq, b_eq) maximizes c.x subject to A_ub x <= b_ub, A_eq x = b_eq, x >= 0
# and returns (status, value, x) with status 'opt', 'infeasible' or 'unbounded'.
from fractions import Fraction as Fr

def lp_max(c, A_ub, b_ub, A_eq, b_eq):
    n = len(c)
    rows = []  # (coeffs over original + slack, rhs, kind)
    m_ub, m_eq = len(A_ub), len(A_eq)
    ns = m_ub
    # build constraint rows with slacks; make rhs >= 0
    T = []
    basis = []
    nart = 0
    raw = []
    for i in range(m_ub):
        row = [Fr(v) for v in A_ub[i]] + [Fr(0)] * ns
        row[n + i] = Fr(1)
        raw.append((row, Fr(b_ub[i])))
    for i in range(m_eq):
        row = [Fr(v) for v in A_eq[i]] + [Fr(0)] * ns
        raw.append((row, Fr(b_eq[i])))
    M = len(raw)
    nv = n + ns
    # artificials for every row (simple; slack rows with rhs>=0 could use slack, keep simple)
    art_start = nv
    for i, (row, rhs) in enumerate(raw):
        if rhs < 0:
            row = [-v for v in row]; rhs = -rhs
        r = row + [Fr(0)] * M
        r[art_start + i] = Fr(1)
        T.append(r + [rhs])
        basis.append(art_start + i)
    NV = nv + M

    def pivot(pr, pc):
        piv = T[pr][pc]
        T[pr] = [v / piv for v in T[pr]]
        for r in range(M):
            if r != pr and T[r][pc] != 0:
                f = T[r][pc]
                Tr = T[r]; Tp = T[pr]
                T[r] = [a - f * b for a, b in zip(Tr, Tp)]
        basis[pr] = pc

    def simplex(obj, allowed):
        # obj: list over NV (maximize). reduced costs computed each iteration.
        while True:
            # reduced cost d_j = obj_j - sum_r obj_{basis r} T[r][j]
            cb = [obj[b] for b in basis]
            enter = None
            for j in range(NV):
                if not allowed(j) or j in basis:
                    continue
                d = obj[j] - sum(cb[r] * T[r][j] for r in range(M) if T[r][j] != 0)
                if d > 0:
                    enter = j; break
            if enter is None:
                return 'opt'
            best = None; pr = None
            for r in range(M):
                if T[r][enter] > 0:
                    ratio = T[r][-1] / T[r][enter]
                    if best is None or ratio < best or (ratio == best and basis[r] < basis[pr]):
                        best = ratio; pr = r
            if pr is None:
                return 'unbounded'
            pivot(pr, enter)

    obj1 = [Fr(0)] * NV
    for i in range(M):
        obj1[art_start + i] = Fr(-1)
    simplex(obj1, lambda j: True)
    val1 = sum(-T[r][-1] for r in range(M) if basis[r] >= art_start)
    if val1 < 0:
        return 'infeasible', None, None
    # drive artificials out of basis where possible
    for r in range(M):
        if basis[r] >= art_start:
            for j in range(nv):
                if T[r][j] != 0:
                    pivot(r, j); break
    obj2 = [Fr(v) for v in c] + [Fr(0)] * (NV - n)
    st = simplex(obj2, lambda j: j < nv)
    if st == 'unbounded':
        return 'unbounded', None, None
    x = [Fr(0)] * NV
    for r in range(M):
        x[basis[r]] = T[r][-1]
    val = sum(Fr(c[j]) * x[j] for j in range(n))
    return 'opt', val, x[:n]
