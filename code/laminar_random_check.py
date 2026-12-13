# Exact check of Theorem 5.4 (laminar supporter sets; Construction 5.3, Lemma 5.2) on random laminar profiles.
#
# Usage (from the repository root): python3 -I -B code/laminar_random_check.py S0 S1
#   (the saved output uses S0 = 0, S1 = 20000; one profile per seed s in [S0, S1)).
# Each seed builds a random forest of 1..8 candidate nodes (1..3 clones per node), voter mass at the nodes
# and abstainers, with integer, 'tiny' (including 1/10^6) or rational weights; a node whose subtree has zero
# mass carries only unapproved candidates; k is drawn from 1..(number of approved candidates + 1), and seeds
# with fewer than k approved candidates are skipped ('degenerate/skipped'). The program computes r* from the
# closed form of the construction (the set B of break points and the size function K), the tight nodes,
# a set Z and the committee W with MES's own payments r*/n(u), all in Fractions, and asserts:
# (B), (E), (PS), sum_{N_d} w M <= r* < q for every loser, r*(k+1) <= n, |W| = k; when more than k
# candidates are approved it also runs MES at r* directly (ties broken towards smaller depth) and asserts
# that it buys s_u(r*) clones at every node; when at most 9 candidates are approved it asserts core
# stability by enumerating all sets T. Any failed assertion stops the program.
import random, itertools, sys
from fractions import Fraction as Fr

def build(seed):
    rnd = random.Random(seed)
    N = rnd.randint(1, 8)
    parent = [None] + [rnd.choice([None] + list(range(u))) for u in range(1, N)]
    L = [rnd.randint(1, 3) for _ in range(N)]
    regime = rnd.choice(['int', 'tiny', 'rat'])
    def wt():
        if regime == 'int': return Fr(rnd.randint(0, 4))
        if regime == 'tiny': return rnd.choice([Fr(0), Fr(1, 10**6), Fr(1), Fr(rnd.randint(1, 5))])
        return Fr(rnd.randint(0, 50), rnd.randint(1, 13))
    mass = [wt() for _ in range(N)]
    abst = wt()
    return N, parent, L, mass, abst, rnd

def path(u, parent):
    p = []
    while u is not None: p.append(u); u = parent[u]
    return p[::-1]

def check(seed, k_choices=None):
    N, parent, L, mass, abst, rnd = build(seed)
    sub = [Fr(0)] * N
    for v in range(N):
        for a in path(v, parent): sub[a] += mass[v]
    # drop nodes with zero subtree mass (their candidates are unapproved); their descendants also have zero mass
    live = [u for u in range(N) if sub[u] > 0]
    n = sum(mass) + abst
    if n == 0: return None
    napp = sum(L[u] for u in live)
    k = rnd.randint(1, max(1, napp + 1))
    if napp < k: return 'degenerate'
    q = n / k
    # candidates: list of (node, idx); voter types: one per node with positive mass (+abstainers)
    cands = [(u, j) for u in live for j in range(L[u])]
    D = {}
    for u in live:
        D[u] = sum(Fr(L[a]) / sub[a] for a in path(u, parent))
    def Dpar(u):
        return D[parent[u]] if parent[u] is not None else Fr(0)
    def filled(u, r): return r * D[u] <= 1
    def wvec(r):
        res = {}
        for u in live:
            anc = path(u, parent)[:-1]
            if all(filled(a, r) for a in anc):
                f = sub[u] / r - sub[u] * Dpar(u)
                res[u] = min(L[u], f.numerator // f.denominator)
            else: res[u] = 0
        return res
    K = lambda r: sum(wvec(r).values())
    if napp == k:
        # exactly k approved candidates: r* = min(min_u 1/D(u), n/(k+1)) as in the construction
        rr = min(min(1 / D[u] for u in live), n / (k + 1))
        W = {u: L[u] for u in live}; tight = []; rstar = rr
    else:
        bps = sorted({sub[u] / (m + sub[u] * Dpar(u)) for u in live for m in range(1, L[u] + 1)})
        cand = [b for b in bps if K(b) >= k + 1]
        rstar = max(cand)
        wl = wvec(rstar)
        later = [b for b in bps if b > rstar]
        probe = (rstar + later[0]) / 2 if later else rstar * 2 + n
        wr = wvec(probe)
        assert K(probe) <= k
        drops = {u: wl[u] - wr[u] for u in live}
        assert all(d in (0, 1) for d in drops.values()), drops
        tight = [u for u in live if drops[u] == 1]
        assert sum(drops.values()) == K(rstar) - K(probe)
        Z = tight[: k - K(probe)]
        W = {u: wr[u] + (1 if u in Z else 0) for u in live}
        assert rstar * (k + 1) <= n
        # direct exact MES at r*: candidates ordered by depth (ancestor-first ties)
        depth = {u: len(path(u, parent)) for u in live}
        order = sorted(cands, key=lambda c: depth[c[0]])
        budget = {v: Fr(1) for v in range(N) if mass[v] > 0}
        bought = []
        def supp(u): return [v for v in budget if u in path(v, parent)]
        while True:
            best = None
            for c in order:
                if c in bought: continue
                S = supp(c[0])
                tot = sum(mass[v] * budget[v] for v in S)
                if tot < rstar: continue
                # minimal rho with sum mass*min(b,rho) = r
                bs = sorted(S, key=lambda v: budget[v]); paid = Fr(0); rem = sum(mass[v] for v in S); rho = None
                for v in bs:
                    cand_rho = (rstar - paid) / rem
                    if cand_rho <= budget[v]: rho = cand_rho; break
                    paid += mass[v] * budget[v]; rem -= mass[v]
                if rho is None: rho = budget[bs[-1]]
                if best is None or rho < best[0]: best = (rho, c)
            if best is None: break
            rho, c = best; bought.append(c)
            for v in supp(c[0]): budget[v] -= min(budget[v], rho)
        mes_cnt = {u: sum(1 for c in bought if c[0] == u) for u in live}
        assert mes_cnt == wl, (mes_cnt, wl)
    r = rstar
    assert r * (k + 1) <= n
    assert sum(W.values()) == k
    # payments per unit weight: voter at node v pays r/sub[a] for each winner at a in path(v)
    types = []
    for v in range(N):
        if mass[v] > 0: types.append((v, mass[v]))
    win = {(u, j) for u in live for j in range(W[u])}
    def approves(v, c): return c[0] in path(v, parent)
    pay = {}
    for v, mv in types:
        for c in win:
            if approves(v, c): pay[(v, c)] = r / sub[c[0]]
    # (B)
    for v, mv in types:
        assert sum(p for (vv, c), p in pay.items() if vv == v) <= 1
    # (E)
    for c in win:
        assert sum(mv * pay[(v, c)] for v, mv in types if approves(v, c)) == r
    # (PS) and (*) with sum M <= r
    worst = Fr(-1)
    for c in cands:
        if c in win: continue
        S = [(v, mv) for v, mv in types if approves(v, c)]
        lsum = Fr(0); Msum = Fr(0)
        for v, mv in S:
            ps = [p for (vv, cc), p in pay.items() if vv == v]
            l = 1 - sum(ps); lsum += mv * l; Msum += mv * max([l] + ps)
        assert lsum <= r, 'PS'
        assert Msum <= r < q, 'star'
        worst = max(worst, Msum / q)
    # core by enumeration for small instances
    allc = cands
    if len(allc) <= 9:
        voters = [(set(c for c in allc if approves(v, c)), mv) for v, mv in types]
        for s in range(1, k + 1):
            for T in itertools.combinations(allc, s):
                T = set(T)
                S = sum(mv for A, mv in voters if len(A & T) > len(A & win))
                assert S < s * q, ('core', T)
    return ('ok', len(tight), len(allc) <= 9, napp > k)

if __name__ == '__main__':
    s0, s1 = int(sys.argv[1]), int(sys.argv[2])
    ok = deg = multi = corec = nonex = 0
    for s in range(s0, s1):
        res = check(s)
        if res is None or res == 'degenerate': deg += 1; continue
        ok += 1; multi += res[1] >= 2; corec += res[2]; nonex += res[3]
    print('all assertions passed; seeds', s0, s1, 'certified', ok, 'degenerate/skipped', deg, 'with >=2 tight nodes', multi, 'core-enumerated', corec, 'with more than k approved', nonex)
