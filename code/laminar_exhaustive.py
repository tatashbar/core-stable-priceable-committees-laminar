# Exhaustive and random exact checks of Theorem 5.4 (laminar supporter sets) with the checker lamcheck.py.
#
# Usage (from the repository root):
#   python3 -I -B code/laminar_exhaustive.py exh 3 3 1,2,3   all forests on 3 nodes (and fewer: see below),
#                                                            1..3 clones per node, own weight per node in
#                                                            {none, 1, 2, 3}, abstainers of weight 0 or 1
#   python3 -I -B code/laminar_exhaustive.py exh 4 2 1,2     all forests on 4 nodes, 1..2 clones, own weight
#                                                            in {none, 1, 2}, abstainers 0 or 1
#   python3 -I -B code/laminar_exhaustive.py rand 16 700     16 x 700 random laminar profiles
# A forest on N nodes is a parent array; 'own weight none' means that no voter has this node as its smallest
# node, so the node merges with a child (clones) or, if it is a leaf, carries unapproved candidates; hence the
# runs with N nodes also cover smaller forests. Every k from 1 to the number of approved candidates is used.
# The random profiles have 1..8 nodes, depths up to 8, 1..3 clones, 1..2 voter types per node, integer,
# rational, small (1/1000) or equal weights, abstainers and 0..2 unapproved candidates.
# For every profile and k, and every choice of Z in the construction (at most 12, sampled), the program checks:
# |W| = k; (B), (E), (PS) for the construction's payments; sum_{N_d} w M <= r* <= n/(k+1) < q; a direct MES
# run at r* and at a point just above r*, with random tie-breaking, buys s_u(r*) resp. s_u(r*+) clones at
# every node; core stability by brute force over all T at q = n/k; and that no T has w(S) > |T| n/(k+1)
# (core at every quota in (n/(k+1), n/k]). Runs use 8 worker processes; results do not depend on their order.
import sys, os, random, itertools, time, zlib
from fractions import Fraction as Fr
from multiprocessing import Pool
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from lamcheck import *


def node_counts(F, bought):
    cnt = {j: 0 for j in F.path}
    for c in bought:
        cnt[F.idx[F.Nc[c]]] += 1
    return cnt


def run_instance(types, m, k, seed):
    random.seed(seed)                      # used by construction() to sample Z when there are > 12 choices
    rng = random.Random(seed + 1)          # tie-breaking of the direct MES runs
    stats = {'runs': 0, 'multi_tight': 0, 'fail': [], 'core_checked': 0}
    Nc = supporter_sets(types, m)
    assert is_laminar(Nc)
    F = Forest(types, m)
    n = F.n
    for W, r, y, info in construction(F, k):
        stats['runs'] += 1
        errs, maxM, M = check_price_system(types, m, k, W, r, y)
        if info['case'] == 'crit':
            if info['tight'] >= 2: stats['multi_tight'] += 1
            b0 = mes(types, m, r, rng)
            b1 = mes(types, m, info['rp'], rng)
            if node_counts(F, b0) != info['s0']: errs.append('MES(r*)!=s(r*)')
            if node_counts(F, b1) != info['s1']: errs.append('MES(r*+)!=s(r*+)')
        if m <= 13:
            stats['core_checked'] += 1
            if core_violations(types, m, k, W, n / k): errs.append('core')
            if core_violations(types, m, k, W, n / (k + 1), strict=True): errs.append('core_allq')
        if errs:
            stats['fail'].append((errs, types, m, k, W, r, info.get('Z')))
    return stats


def merge(a, b):
    for key in ('runs', 'multi_tight', 'core_checked'):
        a[key] += b[key]
    a['fail'] += b['fail']


def parent_arrays(N):
    return itertools.product(*[[-1] + list(range(j)) for j in range(N)])


def exh_job(args):
    N, parent, Lmax, wset = args
    tot = {'runs': 0, 'multi_tight': 0, 'fail': [], 'core_checked': 0, 'profiles': 0}
    for L in itertools.product(range(1, Lmax + 1), repeat=N):
        for own in itertools.product([None] + wset, repeat=N):
            for abst in (0, 1):
                types, m = gen_from_forest(list(parent), list(L), [[w] for w in own], abst)
                if not types: continue
                F = Forest(types, m)
                napp = sum(F.L.values())
                for k in range(1, napp + 1):
                    tot['profiles'] += 1
                    seed = zlib.crc32(repr((parent, L, own, abst, k)).encode())
                    merge(tot, run_instance(types, m, k, seed))
    return tot


def exhaustive(N, Lmax, wset, procs=8):
    jobs = [(N, p, Lmax, wset) for p in parent_arrays(N)]
    tot = {'runs': 0, 'multi_tight': 0, 'fail': [], 'core_checked': 0, 'profiles': 0}
    with Pool(procs) as pool:
        for st in pool.imap_unordered(exh_job, jobs):
            merge(tot, st); tot['profiles'] += st['profiles']
    return tot


def rand_profile(rng, depth_target):
    N = rng.randint(1, 8)
    parent = []
    for j in range(N):
        if j == 0: parent.append(-1); continue
        mode = rng.random()
        if mode < 0.15: parent.append(-1)
        elif depth_target >= 4 and mode < 0.7: parent.append(j - 1)  # chains give depth
        else: parent.append(rng.randrange(j))
    L = [rng.choice([1, 1, 1, 2, 2, 3]) for _ in range(N)]
    wkind = rng.choice(['int', 'int', 'rat', 'tiny', 'equal'])
    def w():
        if wkind == 'int': return Fr(rng.randint(1, 4))
        if wkind == 'equal': return Fr(1)
        if wkind == 'rat': return Fr(rng.randint(1, 30), rng.randint(1, 12))
        return Fr(rng.choice([1, 1, 1000, 3, 7]), 1000)
    own = []
    for j in range(N):
        r = rng.random()
        if r < 0.2: own.append([None])
        elif r < 0.75: own.append([w()])
        else: own.append([w(), w()])
    abst = w() if rng.random() < 0.3 else 0
    extra = rng.choice([0, 0, 0, 1, 2])
    types, m = gen_from_forest(parent, L, own, abst, extra_unapproved=extra)
    return types, m


def rand_job(args):
    seed, count = args
    rng = random.Random(seed)
    tot = {'runs': 0, 'multi_tight': 0, 'fail': [], 'core_checked': 0, 'profiles': 0}
    done = 0
    while done < count:
        types, m = rand_profile(rng, rng.choice([1, 2, 3, 4, 5, 6]))
        if not types or m > 13: continue
        F = Forest(types, m)
        napp = sum(F.L.values())
        if napp == 0: continue
        k = rng.randint(1, napp)
        done += 1; tot['profiles'] += 1
        merge(tot, run_instance(types, m, k, rng.randrange(1 << 30)))
    return tot


def random_tests(nseeds, per, procs=8):
    tot = {'runs': 0, 'multi_tight': 0, 'fail': [], 'core_checked': 0, 'profiles': 0}
    with Pool(procs) as pool:
        for st in pool.imap_unordered(rand_job, [(1000 + s, per) for s in range(nseeds)]):
            merge(tot, st); tot['profiles'] += st['profiles']
    return tot


def report(name, tot, t0):
    print('%s: profiles (profile, k) = %d, constructions (choices of Z) = %d, with >= 2 tight nodes = %d, '
          'core-checked = %d, failures = %d' % (name, tot['profiles'], tot['runs'], tot['multi_tight'],
                                                 tot['core_checked'], len(tot['fail'])))
    for f in tot['fail'][:10]:
        print('   FAIL', f)
    sys.stdout.flush()


if __name__ == '__main__':
    what = sys.argv[1]
    t0 = time.time()
    if what == 'exh':
        N = int(sys.argv[2]); Lmax = int(sys.argv[3]); ws = [int(x) for x in sys.argv[4].split(',')]
        report('exhaustive N=%d Lmax=%d own weights %s' % (N, Lmax, ws), exhaustive(N, Lmax, ws), t0)
    elif what == 'rand':
        report('random %s x %s' % (sys.argv[2], sys.argv[3]), random_tests(int(sys.argv[2]), int(sys.argv[3])), t0)
