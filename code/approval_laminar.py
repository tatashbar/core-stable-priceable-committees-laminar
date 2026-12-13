# Floating-point test on approval-laminar profiles (approval sets laminar), Section 8.
#
# Usage (from the repository root): python3 -I -B code/approval_laminar.py SEED COUNT
#   (the saved output uses SEED = 5, COUNT = 2000).
# Profiles: a random rooted tree of 2..7 nodes with 0..3 own candidates per node; the voter type of node v
# approves the own candidates of v and of all its descendants (so the approval sets form a laminar family);
# Dirichlet weights (parameter 0.5, 1 or 3), every weight >= 1e-3; k = 2..6, at least k approved candidates.
# COUNT profiles are tested. For each profile: Phragmen's committee is tested with the floating-point LP
# (best payments); a margin <= 1e-9 counts in 'phC' (no such case is re-checked exactly; none occurred in the
# saved output). MES is run at r = q*i/2000, i = 1..2000; 'mes_none' counts profiles without an exact-k grid
# price; 'mesown_fail_lowest' counts profiles where MES's OWN payments at the lowest exact-k grid price give
# min over losers of (q - sum_{N_d} w M)/q <= 1e-9, 'mesown_fail_any' those where this happens at some
# exact-k grid price; 'mes_notcore' counts profiles where the committee at the lowest exact-k grid price is
# blocked (float core check, tolerance 1e-12).
import os, random, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np
from qstable_float import qstable_margin
from rules import phragmen, mes_run, star_margin, core_block_f


def gen():
    N = random.randint(2, 7); par = [None] + [random.randrange(i) for i in range(1, N)]
    own = []; c = 0
    for v in range(N):
        L = random.choice([0, 1, 1, 2, 3]); own.append(list(range(c, c + L))); c += L
    m = c
    def anc(v):
        out = [v]
        while par[v] is not None: v = par[v]; out.append(v)
        return out
    types = []
    for v in range(N):
        nodes = [u for u in range(N) if v in anc(u)]
        A = frozenset(x for u in nodes for x in own[u])
        if A: types.append(A)
    return types, m


seed = int(sys.argv[1]); count = int(sys.argv[2]); random.seed(seed); np.random.seed(seed)
st = dict(prof=0, phC=0, mesown_fail_lowest=0, mesown_fail_any=0, mes_none=0, mes_notcore=0)
while st['prof'] < count:
    types, m = gen()
    if not types: continue
    k = random.randint(2, 6)
    if len(set().union(*types)) < k: continue
    w = list(np.random.dirichlet(np.ones(len(types)) * random.choice([0.5, 1, 3])))
    if min(w) < 1e-3: continue
    st['prof'] += 1
    W = phragmen(types, w, m, k)
    e = qstable_margin(types, w, W, m, k)
    if e is None or e <= 1e-9: st['phC'] += 1; print('Phragmen float fail', k, [sorted(A) for A in types], w, W, flush=True)
    q = sum(w) / k; res = []
    for i in range(1, 2001):
        r = q * i / 2000; Wm, b, pay = mes_run(types, w, m, r, k)
        if len(Wm) == k: res.append((r, Wm, star_margin(types, w, m, k, Wm, b, pay)))
    if not res: st['mes_none'] += 1; continue
    if res[0][2] <= 1e-9: st['mesown_fail_lowest'] += 1
    if min(x[2] for x in res) <= 1e-9: st['mesown_fail_any'] += 1
    if core_block_f(types, w, m, k, res[0][1]) is not None: st['mes_notcore'] += 1
print('seed', seed, st, flush=True)
