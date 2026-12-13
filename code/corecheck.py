# Module (not a program): exact core check for weighted voter types.
# core_block(types, w, m, k, W) returns a sorted blocking set T, or None if W is core-stable.
# For every T with |T| <= k (a larger T cannot be afforded) the coalition S is taken maximal,
# S = {voters with |A & T| > |A & W|}, and (S, T) blocks iff w(S) >= |T| n/k. Weights are converted to
# Fractions, so float weights are used at their exact binary value.
import itertools
from fractions import Fraction as Fr


def core_block(types, w, m, k, W):
    w = [Fr(x) for x in w]; n = sum(w); W = set(W)
    for s in range(1, k + 1):
        for T in itertools.combinations(range(m), s):
            T = set(T); S = sum(w[j] for j, A in enumerate(types) if len(set(A) & T) > len(set(A) & W))
            if S * k >= s * n: return sorted(T)
    return None
