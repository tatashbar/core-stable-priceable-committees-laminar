# Module (not a program): floating-point versions of the rules used by the search programs.
#   phragmen(types, w, m, k)        sequential Phragmen (lowest candidate index wins ties up to 1e-12)
#   mes_price(types, w, m, r, kmax) MES at price r with budget 1 per unit of weight (stops after kmax+1 buys)
#   mes_rstar(types, w, m, k, which) MES at the largest ('max') or smallest ('min') price r = q*i/400,
#                                   i = 1..400, at which it elects exactly k candidates (None if none)
#   mes_run(types, w, m, r, kmax)   as mes_price, also returning leftover budgets and payments
#   star_margin(...)                min over losers of (q - sum_{N_d} w M)/q for MES's own payments
#   ejr_check(types, w, m, k, W)    EJR by enumeration of the commonly approved sets
#   core_block_f(types, w, m, k, W) a blocking set T (float weights, tolerance 1e-12) or None
# A profile is a list of voter types (sets of candidates 0..m-1) with weights w (floats).
import itertools


def phragmen(types, w, m, k):
    load = [0.0] * len(types); W = []
    for _ in range(k):
        best = None
        for c in range(m):
            if c in W: continue
            N = [j for j, A in enumerate(types) if c in A]; s = sum(w[j] for j in N)
            if s <= 0: continue
            t = (1 + sum(w[j] * load[j] for j in N)) / s
            if best is None or t < best[0] - 1e-12: best = (t, c)
        if best is None: return None
        t, c = best; W.append(c)
        for j, A in enumerate(types):
            if c in A: load[j] = t
    return W


def mes_run(types, w, m, r, kmax):
    b = [1.0] * len(types); W = []; pay = {}
    while len(W) < kmax + 1:
        best = None
        for c in range(m):
            if c in W: continue
            N = [j for j, A in enumerate(types) if c in A]
            if not N or sum(w[j] * b[j] for j in N) < r - 1e-12: continue
            N.sort(key=lambda j: b[j]); rem = r; tw = sum(w[j] for j in N); rho = None
            for j in N:
                if b[j] * tw >= rem - 1e-15: rho = rem / tw; break
                rem -= w[j] * b[j]; tw -= w[j]
            if rho is None: continue
            if best is None or rho < best[0] - 1e-12: best = (rho, c)
        if best is None: break
        rho, c = best; W.append(c)
        for j, A in enumerate(types):
            if c in A:
                p = min(b[j], rho); pay[(j, c)] = p; b[j] = max(0.0, b[j] - p)
    return W, b, pay


def mes_price(types, w, m, r, kmax):
    return mes_run(types, w, m, r, kmax)[0]


def mes_rstar(types, w, m, k, which='max', grid=400):
    n = sum(w); q = n / k
    good = []
    for i in range(1, grid + 1):
        r = q * i / grid
        W = mes_price(types, w, m, r, k)
        if len(W) == k: good.append((r, W))
    if not good: return None
    return good[-1][1] if which == 'max' else good[0][1]


def star_margin(types, w, m, k, W, b, pay):
    n = sum(w); q = n / k; worst = 9
    for d in range(m):
        if d in W: continue
        N = [j for j, A in enumerate(types) if d in A]
        if not N: continue
        s = sum(w[j] * max([b[j]] + [pay.get((j, c), 0) for c in W]) for j in N)
        worst = min(worst, (q - s) / q)
    return worst


def ejr_check(types, w, m, k, W):
    n = sum(w); W = set(W)
    for ell in range(1, k + 1):
        for T in itertools.combinations(range(m), ell):
            T = set(T)
            if sum(w[j] for j, A in enumerate(types) if T <= A and len(A & W) < ell) * k >= ell * n - 1e-12:
                return False
    return True


def core_block_f(types, w, m, k, W, tol=1e-12):
    n = sum(w); W = set(W)
    for s in range(1, k + 1):
        for T in itertools.combinations(range(m), s):
            T = set(T); S = sum(w[j] for j, A in enumerate(types) if len(A & T) > len(A & W))
            if S * k >= s * n - tol: return sorted(T)
    return None
