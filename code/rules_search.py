# Committees of three rules tested for q-stable PS-priceability on random profiles (Section 8).
#
# Usage (from the repository root): python3 -I -B code/rules_search.py SEED COUNT KLIST
#   e.g. python3 -I -B code/rules_search.py 11 20000 4,5,6
# Rules (floating point, rules.py): sequential Phragmen ('phragmen'); MES at the largest ('mesr_max') and at
# the smallest ('mesr_min') grid price r = q*i/400 at which MES elects exactly k candidates.
# Profiles: k drawn from KLIST, m = k+1..k+3, 2..8 random voter types (as in conjecture_search.py),
# Dirichlet weights, every weight >= 1e-3, at least k approved candidates; COUNT profiles are drawn.
# For each rule and profile (if the rule returns k distinct candidates) the committee is tested with the
# floating-point LP (best payments, not the rule's own); a margin > 1e-9 is a pass (not re-checked exactly).
# Otherwise the exact LP decides, with the float weights at their exact binary value; a committee without
# exact certificate is a FAIL, and for each FAIL the program also runs the exact core check (corecheck.py).
# EJR of every committee is checked in floating point (tolerance 1e-12).
import os, random, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np
from fractions import Fraction as Fr
from qstable_float import qstable_margin
from qstable_exact import qstable_exact
from corecheck import core_block
from rules import phragmen, mes_rstar, ejr_check

R = {"phragmen": phragmen,
     "mesr_max": lambda t, w, m, k: mes_rstar(t, w, m, k, 'max'),
     "mesr_min": lambda t, w, m, k: mes_rstar(t, w, m, k, 'min')}
seed = int(sys.argv[1]); count = int(sys.argv[2]); K = [int(x) for x in sys.argv[3].split(',')]
names = list(R)
random.seed(seed); np.random.seed(seed)
st = {r: {'tested': 0, 'fail': 0, 'fail_not_core': 0, 'ejr_fail': 0} for r in names}
byk = {r: {k: [0, 0] for k in K} for r in names}
prof = 0
while prof < count:
    k = random.choice(K); m = random.randint(k + 1, k + 3); nt = random.randint(2, 8)
    types = list({frozenset(c for c in range(m) if random.random() < random.choice([.25, .4, .6])) for _ in range(nt)} - {frozenset()})
    if not types or len(set().union(*types)) < k: continue
    w = list(np.random.dirichlet(np.ones(len(types)) * random.choice([0.3, 1, 3])))
    if min(w) < 1e-3: continue
    prof += 1
    for nm in names:
        W = R[nm](types, w, m, k)
        if W is None or len(set(W)) < k: continue
        st[nm]['tested'] += 1; byk[nm][k][0] += 1
        if not ejr_check(types, w, m, k, W): st[nm]['ejr_fail'] += 1
        e = qstable_margin(types, w, W, m, k)
        if e is None or e <= 1e-9:
            ee, cert = qstable_exact([set(A) for A in types], [Fr(x) for x in w], W, m, k)
            if cert is None:
                st[nm]['fail'] += 1; byk[nm][k][1] += 1
                blk = core_block(types, w, m, k, W)
                if blk is not None: st[nm]['fail_not_core'] += 1
                print('FAIL', nm, 'k', k, 'm', m, [sorted(A) for A in types], [float(x) for x in w], 'W', sorted(W),
                      'exact best margin', None if ee is None else float(ee), 'core-blocking T', blk, flush=True)
print('seed', seed, 'K', K, 'profiles', prof, flush=True)
for nm in names:
    print('FINAL', nm, st[nm], 'by k (tested, fail):', byk[nm], flush=True)
