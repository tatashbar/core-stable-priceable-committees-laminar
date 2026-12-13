# Exact check of Lemma 6.1 (two-phase MES, Section 6) on random high-laminar profiles.
#
# Usage (from the repository root): python3 -I -B code/twophase_exact.py SEED COUNT
#   (the saved output uses SEED = 1, COUNT = 1000).
# Profiles: a random forest of 2..6 nodes with 0..2 clones per node (supporter sets laminar), plus 1..4 extra
# candidates approved at random (probability 0.3 per node); one voter type per node with an exact rational
# weight from {1, 2, 3, 5, 1000} / {1, 7, 1000}; k = 2..6; profiles with at most k approved candidates are
# skipped, and so are profiles whose high-support candidates (support >= q) do not have laminar supporter
# sets. For every grid price r = q*i/400 (i = 1..399) at which the two-phase rule (Phase 1: MES at price r on
# the high-support candidates, larger support first; Phase 2: MES at price r on the others, from the residual
# budgets) buys exactly k candidates, its own payments are checked in exact arithmetic with verify() of
# qstable_exact.py ((B), (E), (PS), (*)). 'ok' and 'fail' count (profile, price) pairs; 'noexact' counts the
# profiles without an exact-k grid price.
import os, sys, random
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from fractions import Fraction as Fr
from qstable_exact import verify
def mes_phase(types, w, cands, r, b, pay, W):
    while True:
        best = None
        for c in cands:
            if c in W: continue
            N = [j for j, A in enumerate(types) if c in A]
            if not N or sum(w[j] * b[j] for j in N) < r: continue
            N.sort(key=lambda j: b[j]); rem = r; tw = sum(w[j] for j in N); rho = None
            for j in N:
                if b[j] * tw >= rem: rho = rem / tw; break
                rem -= w[j] * b[j]; tw -= w[j]
            if best is None or rho < best[0]: best = (rho, c)
        if best is None: return
        rho, c = best; W.append(c)
        for j, A in enumerate(types):
            if c in A: p = min(b[j], rho); pay[(j, c)] = p; b[j] -= p
def laminar(sets):
    return all(not (X & Y) or X <= Y or Y <= X for X in sets for Y in sets)
seed = int(sys.argv[1]); cnt = int(sys.argv[2]); rng = random.Random(seed)
st = dict(prof=0, ok=0, fail=0, noexact=0)
for _ in range(cnt):
    N = rng.randint(2, 6); par = [None] + [rng.randrange(i) for i in range(1, N)]
    own = []; c = 0
    for v in range(N):
        L = rng.choice([0, 1, 1, 2]); own.append(list(range(c, c + L))); c += L
    def anc(v):
        out = [v]
        while par[v] is not None: v = par[v]; out.append(v)
        return out
    sets = [set(x for u in anc(v) for x in own[u]) for v in range(N)]
    for e in range(rng.randint(1, 4)):
        for v in range(N):
            if rng.random() < .3: sets[v].add(c)
        c += 1
    m = c; types = [frozenset(S) for S in sets]
    w = [Fr(rng.choice([1, 1, 2, 3, 5, 1000]), rng.choice([1, 1, 7, 1000])) for _ in range(N)]
    k = rng.randint(2, 6)
    if len(set().union(*types)) < k + 1: continue
    n = sum(w); q = n / k
    sup = [sum((w[j] for j, A in enumerate(types) if x in A), Fr(0)) for x in range(m)]
    H = sorted([x for x in range(m) if sup[x] >= q], key=lambda x: -sup[x]); Lc = [x for x in range(m) if sup[x] < q]
    if not laminar([frozenset(j for j, A in enumerate(types) if x in A) for x in H]): continue
    st['prof'] += 1; got = False
    for i in range(1, 400):
        r = q * i / 400; b = [Fr(1)] * N; pay = {}; W = []
        mes_phase(types, w, H, r, b, pay, W); mes_phase(types, w, Lc, r, b, pay, W)
        if len(W) != k: continue
        got = True
        y = {(j, cc): p for (j, cc), p in pay.items()}
        ok, why = verify(types, w, set(W), m, k, r, y)
        st['ok' if ok else 'fail'] += 1
        if not ok: print('FAIL', why, [sorted(A) for A in types], [str(x) for x in w], k, r, W, flush=True)
    if not got: st['noexact'] += 1
print(st)
