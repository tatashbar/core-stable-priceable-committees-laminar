# Module (not a program): a second exact checker of Theorem 5.4 (laminar supporter sets), written separately
# from laminar_random_check.py, from the text of Construction 5.3 and of Lemma 5.2 (the size function).
# Used by laminar_exhaustive.py. All arithmetic in Fractions.
#   Forest(types, m)        the forest of distinct non-empty supporter sets, with L_u, n(u), D(u), s_u(r), K(r), B
#   construction(F, k)      the committee(s) of the construction, one per choice of Z (at most 12, sampled)
#   mes(types, m, r, rng)   MES at price r run directly, ties broken at random
#   check_price_system(...) (B), (E), (PS), sum_{N_d} w M <= r <= n/(k+1), (*) for the construction's payments
#   core_violations(...)    brute force over all T with the maximal coalition
import itertools, random, sys
from fractions import Fraction as Fr

# ---------------------------------------------------------------- profile
# A profile: list of voter types (weight Fraction > 0, frozenset of approved candidates), m candidates.

def supporter_sets(types, m):
    return [frozenset(t for t, (w, A) in enumerate(types) if c in A and w > 0) for c in range(m)]

def is_laminar(sets):
    S = list(set(s for s in sets if s))
    for a, b in itertools.combinations(S, 2):
        if (a & b) and not (a <= b or b <= a):
            return False
    return True

class Forest:
    def __init__(self, types, m):
        self.types, self.m = types, m
        self.Nc = supporter_sets(types, m)
        self.n = sum(w for w, A in types)
        nodes = sorted(set(s for s in self.Nc if s), key=lambda s: -len(s))
        self.nodes = nodes
        self.idx = {s: j for j, s in enumerate(nodes)}
        self.clones = {j: [c for c in range(m) if self.Nc[c] == s] for j, s in enumerate(nodes)}
        self.L = {j: len(self.clones[j]) for j in self.clones}
        self.nw = {j: sum(types[t][0] for t in s) for j, s in enumerate(nodes)}
        self.par = {}
        for j, s in enumerate(nodes):
            sup = [i for i, x in enumerate(nodes) if s < x]
            self.par[j] = min(sup, key=lambda i: len(nodes[i])) if sup else None
        # path root..u
        self.path = {}
        for j in range(len(nodes)):
            p, x = [], j
            while x is not None:
                p.append(x); x = self.par[x]
            self.path[j] = p[::-1]
        self.D = {j: sum(Fr(self.L[a]) / self.nw[a] for a in self.path[j]) for j in self.path}
        self.Dpar = {j: (self.D[self.par[j]] if self.par[j] is not None else Fr(0)) for j in self.path}

    def filled(self, j, r):
        return r * self.D[j] <= 1

    def s(self, j, r):
        if not all(self.filled(a, r) for a in self.path[j][:-1]):
            return 0
        f = self.nw[j] / r - self.nw[j] * self.Dpar[j]
        assert f >= 0
        return min(self.L[j], f.numerator // f.denominator)

    def K(self, r):
        return sum(self.s(j, r) for j in self.path)

    def Bset(self):
        B = set()
        for j in self.path:
            for mm in range(1, self.L[j] + 1):
                B.add(self.nw[j] / (mm + self.nw[j] * self.Dpar[j]))
        return sorted(B)

def construction(F, k, Zchoice=None):
    """Return list of (W, r*, payments dict (type,c)->y, info) for all (or one) choices of Z."""
    napp = sum(F.L.values())
    assert napp >= k
    out = []
    if napp == k:
        W = [c for j in F.clones for c in F.clones[j]]
        r = min(min(1 / F.D[j] for j in F.D), F.n / (k + 1))
        out.append((W, r, {'case': 'exact'}))
    else:
        B = F.Bset()
        cand = [b for b in B if F.K(b) >= k + 1]
        r = max(cand)
        bi = B.index(r)
        rp = (r + B[bi + 1]) / 2 if bi + 1 < len(B) else r + 1
        s0 = {j: F.s(j, r) for j in F.path}
        s1 = {j: F.s(j, rp) for j in F.path}
        tight = [j for j in F.path if s0[j] - s1[j] == 1]
        assert all(s0[j] - s1[j] in (0, 1) for j in F.path), 'drop>1'
        K0, K1 = sum(s0.values()), sum(s1.values())
        assert K0 >= k + 1 and K1 <= k and K0 - K1 == len(tight)
        need = k - K1
        Zs = list(itertools.combinations(tight, need))
        if Zchoice == 'one':
            Zs = [random.choice(Zs)]
        elif len(Zs) > 12:
            Zs = random.sample(Zs, 12)
        for Z in Zs:
            W = []
            for j in F.path:
                cnt = s1[j] + (1 if j in Z else 0)
                W += F.clones[j][:cnt]
            out.append((W, r, {'case': 'crit', 'tight': len(tight), 'Z': Z, 's0': s0, 's1': s1, 'rp': rp}))
    res = []
    for W, r, info in out:
        Ws = set(W)
        y = {}
        for t, (w, A) in enumerate(F.types):
            if w == 0: continue
            for c in A:
                if c in Ws:
                    j = F.idx[F.Nc[c]]
                    y[(t, c)] = r / F.nw[j]
        res.append((W, r, y, info))
    return res

# ---------------------------------------------------------------- direct MES (random tie-breaking)
def mes(types, m, r, rng):
    b = [Fr(1) for _ in types]
    bought = []
    un = set(range(m))
    while True:
        best, bt = [], None
        for c in un:
            sup = [t for t, (w, A) in enumerate(types) if c in A and w > 0]
            tot = sum(types[t][0] * b[t] for t in sup)
            if not sup or tot < r: continue
            # least tau with sum w min(b,tau) = r
            sup.sort(key=lambda t: b[t])
            rem, wrem = r, sum(types[t][0] for t in sup)
            tau = None
            for t in sup:
                if b[t] * wrem >= rem:
                    tau = rem / wrem; break
                rem -= types[t][0] * b[t]; wrem -= types[t][0]
            assert tau is not None
            if bt is None or tau < bt:
                best, bt = [c], tau
            elif tau == bt:
                best.append(c)
        if not best: break
        c = rng.choice(best)
        un.discard(c); bought.append(c)
        for t, (w, A) in enumerate(types):
            if c in A and w > 0:
                b[t] -= min(b[t], bt)
    return bought

# ---------------------------------------------------------------- checks
def check_price_system(types, m, k, W, r, y):
    """(B),(E),(PS), M, (*) values. Returns dict."""
    n = sum(w for w, A in types)
    Ws = set(W)
    errs = []
    if len(W) != k or len(Ws) != k: errs.append('size')
    spent = [sum(y.get((t, c), Fr(0)) for c in A if c in Ws) for t, (w, A) in enumerate(types)]
    for t, (w, A) in enumerate(types):
        if w > 0 and spent[t] > 1: errs.append('B')
        for (tt, c), v in y.items():
            if tt == t and (c not in A or c not in Ws or v < 0): errs.append('pay-domain')
    for c in W:
        if sum(types[t][0] * y.get((t, c), Fr(0)) for t in range(len(types))) != r: errs.append('E')
    lo = [1 - spent[t] for t in range(len(types))]
    M = [max([lo[t]] + [y.get((t, c), Fr(0)) for c in types[t][1] if c in Ws]) for t in range(len(types))]
    maxPS, maxM = Fr(0), Fr(0)
    for d in range(m):
        if d in Ws: continue
        ps = sum(w * lo[t] for t, (w, A) in enumerate(types) if d in A)
        sm = sum(w * M[t] for t, (w, A) in enumerate(types) if d in A)
        maxPS, maxM = max(maxPS, ps), max(maxM, sm)
        if ps > r: errs.append('PS')
    q = n / k
    if not (maxM <= r): errs.append('main<=r')
    if not (r <= n / (k + 1)): errs.append('r<=n/(k+1)')
    if not (maxM < q): errs.append('star')
    return errs, maxM, M

def core_violations(types, m, k, W, quota, strict=False):
    """Brute force over all T; maximal coalition S = {i : u_i(T) > u_i(W)}.
    Returns a blocking (T, wS) or None. strict: block iff w(S) > |T| quota."""
    Wm = 0
    for c in W: Wm |= 1 << c
    Am = []
    for w, A in types:
        a = 0
        for c in A: a |= 1 << c
        Am.append(a)
    uW = [bin(a & Wm).count('1') for a in Am]
    for T in range(1, 1 << m):
        if T & ~Wm == 0: continue
        sz = bin(T).count('1')
        wS = sum(types[t][0] for t in range(len(types)) if bin(Am[t] & T).count('1') > uW[t])
        if (wS > sz * quota) if strict else (wS >= sz * quota):
            if wS > 0:
                return (T, wS)
    return None

# ---------------------------------------------------------------- generators
def gen_from_forest(parent, L, own, abst, extra_unapproved=0, split=None):
    """parent: list (parent index or -1), L: clones per node, own: list of lists of weights of
    voter types whose smallest node is that node, abst: weight of abstainers (0 = none)."""
    cands, c = {}, 0
    for j in range(len(parent)):
        cands[j] = list(range(c, c + L[j])); c += L[j]
    m = c + extra_unapproved
    def pathc(j):
        out = []
        while j != -1:
            out += cands[j]; j = parent[j]
        return frozenset(out)
    types = []
    for j in range(len(parent)):
        for w in own[j]:
            if w is not None:
                types.append((Fr(w), pathc(j)))
    if abst:
        types.append((Fr(abst), frozenset()))
    return types, m
