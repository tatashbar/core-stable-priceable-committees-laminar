# Floating-point test of the two-phase rule of Lemma 6.1 (Section 6) on random high-laminar profiles.
#
# Usage (from the repository root): python3 -I -B code/twophase_float.py SEED COUNT
#   (the saved outputs use SEED = 1 and 2, COUNT = 2000).
# Profiles: a random forest of 2..7 nodes with 0..2 clones per node (supporter sets laminar), plus 1..5 extra
# candidates approved at random (probability 0.3 per node); one voter type per node with Dirichlet weights
# (every weight >= 1e-3); k = 2..7; profiles with at most k approved candidates are skipped; profiles whose
# high-support candidates do not have laminar supporter sets are counted as 'nonlam' and skipped.
# For each remaining profile ('prof') the program scans r = q*i/2000 (i = 1..1999) for the first price at
# which the two-phase rule buys exactly k candidates ('exact', else 'noexact') and checks (PS) and (*) for the
# rule's own payments there in floating point ('starfail' counts failures). 'Hge2': profiles with at least two
# high-support candidates; 'Lused': profiles in which Phase 2 bought a candidate.
import sys, random, numpy as np
def mes_phase(types, w, cands, r, b, pay, W):
    while True:
        best = None
        for c in cands:
            if c in W: continue
            N = [j for j, A in enumerate(types) if c in A]
            if not N or sum(w[j] * b[j] for j in N) < r - 1e-12: continue
            N.sort(key=lambda j: b[j]); rem = r; tw = sum(w[j] for j in N); rho = None
            for j in N:
                if b[j] * tw >= rem - 1e-15: rho = rem / tw; break
                rem -= w[j] * b[j]; tw -= w[j]
            if rho is None: continue
            if best is None or rho < best[0] - 1e-12: best = (rho, c)
        if best is None: return
        rho, c = best; W.append(c)
        for j, A in enumerate(types):
            if c in A: p = min(b[j], rho); pay[(j, c)] = p; b[j] = max(0.0, b[j] - p)
def check(types, w, m, k, W, b, pay, r):
    q = sum(w) / k; worst = 9
    for d in range(m):
        if d in W: continue
        N = [j for j, A in enumerate(types) if d in A]
        if not N: continue
        if sum(w[j] * b[j] for j in N) > r + 1e-9: return -1
        s = sum(w[j] * max([b[j]] + [pay.get((j, c), 0) for c in W]) for j in N)
        worst = min(worst, (q - s) / q)
    return worst
def laminar(sets):
    for X in sets:
        for Y in sets:
            if X & Y and not (X <= Y or Y <= X): return False
    return True
seed = int(sys.argv[1]); cnt = int(sys.argv[2]); random.seed(seed); np.random.seed(seed)
st = dict(prof=0, nonlam=0, exact=0, noexact=0, starfail=0, Hge2=0, Lused=0)
for _ in range(cnt):
    N = random.randint(2, 7); par = [None] + [random.randrange(i) for i in range(1, N)]
    own = []; c = 0
    for v in range(N):
        L = random.choice([0, 1, 1, 2]); own.append(list(range(c, c + L))); c += L
    def anc(v):
        out = [v]
        while par[v] is not None: v = par[v]; out.append(v)
        return out
    sets = [set(x for u in anc(v) for x in own[u]) for v in range(N)]
    extra = random.randint(1, 5)
    for e in range(extra):
        for v in range(N):
            if random.random() < .3: sets[v].add(c)
        c += 1
    m = c; types = [frozenset(S) for S in sets]
    k = random.randint(2, 7)
    if len(set().union(*types)) < k + 1: continue
    w = list(np.random.dirichlet(np.ones(N) * random.choice([0.5, 1, 3])))
    if min(w) < 1e-3: continue
    q = 1.0 / k
    sup = [sum(w[j] for j, A in enumerate(types) if x in A) for x in range(m)]
    H = [x for x in range(m) if sup[x] >= q]; Lc = [x for x in range(m) if sup[x] < q]
    if not laminar([frozenset(j for j, A in enumerate(types) if x in A) for x in H]): st['nonlam'] += 1; continue
    st['prof'] += 1; st['Hge2'] += len(H) >= 2
    found = False
    for i in range(1, 2000):
        r = q * i / 2000; b = [1.0] * N; pay = {}; W = []
        Hs = sorted(H, key=lambda x: -sup[x])          # ancestor-first tie order
        mes_phase(types, w, Hs, r, b, pay, W); n1 = len(W)
        mes_phase(types, w, Lc, r, b, pay, W)
        if len(W) == k:
            found = True; mg = check(types, w, m, k, W, b, pay, r)
            if mg <= 1e-9: st['starfail'] += 1; print('FAIL', [sorted(A) for A in types], w, k, r, W, mg, flush=True)
            if len(W) > n1: st['Lused'] += 1
            break
    st['exact' if found else 'noexact'] += 1
print(st)
