# Random search for a counterexample to Conjecture 4.2 (every profile with at least k approved candidates has a
# q-stably PS-priceable committee, Definition 4.1); Section 8.
#
# Usage (from the repository root): python3 -I -B code/conjecture_search.py SEED COUNT
# Profiles: m = 4..8 candidates, 2..8 random voter types (each candidate approved with probability
# 0.25, 0.4 or 0.6, empty and repeated types removed), weights drawn from a Dirichlet distribution
# (parameter 0.3, 1 or 3), k = 2..min(5, m-1), at least k approved candidates. COUNT profiles are tested.
# For each profile the committees of size k are tried in lexicographic order with the floating-point LP
# (qstable_float.py) until one has margin > 1e-9 (a pass, NOT re-checked exactly). If none passes, the
# profile is re-solved with the exact LP (qstable_exact.py), with the float weights taken at their exact
# binary value: ARTIFACT if the exact LP finds a certified committee, REALFAIL otherwise.
import itertools, os, random, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np
from fractions import Fraction as Fr
from qstable_float import qstable_margin
from qstable_exact import best_committee

seed = int(sys.argv[1]); count = int(sys.argv[2]); mmax = 8
random.seed(seed); np.random.seed(seed); n = 0; flt = 0; real = 0
while n < count:
    m = random.randint(4, mmax); nt = random.randint(2, 8)
    types = list({frozenset(c for c in range(m) if random.random() < random.choice([.25, .4, .6])) for _ in range(nt)} - {frozenset()})
    if not types: continue
    app = set().union(*types); k = random.randint(2, min(5, m - 1))
    if len(app) < k: continue
    w = list(np.random.dirichlet(np.ones(len(types)) * random.choice([0.3, 1, 3])))
    best = -9
    for W in itertools.combinations(range(m), k):
        e = qstable_margin(types, w, W, m, k)
        if e is not None and e > best: best = e
        if best > 1e-9: break
    n += 1
    if best <= 1e-9:
        flt += 1
        wf = [Fr(x) for x in w]
        W, e, cert = best_committee([set(A) for A in types], wf, m, k)
        tag = "ARTIFACT" if W is not None else "REALFAIL"
        if W is None: real += 1
        print(tag, 'm', m, 'k', k, [sorted(A) for A in types], [float(x) for x in w], 'smallest weight %.3e' % min(w),
              'exact committee', W, 'eps', None if e is None else float(e),
              'r', None if cert is None else float(cert[0]), flush=True)
print("seed", seed, "profiles", n, "float-fail", flt, "real-fail", real, flush=True)
