"""Graph-free, capacity-constrained Test Cover via explicit greedy Set Cover.

Project extension, not the chapter's GPDA/OCBGRP implementation. All subsets
of size 1..T are allowed. No compatibility or unresolved-pair graph is built.
The guarantee is relative to the explicitly supplied candidate family. With
all bounded-size subsets, it is relative to the unrestricted-mixing model.
"""
from itertools import combinations
from math import comb


def requirements(n):
    if n < 0:
        raise ValueError('nonnegative specimen count required')
    return [('present', v) for v in range(n)] + [('separate', a, b) for a, b in combinations(range(n), 2)]


def mask_for(pool, universe):
    pool = set(pool)
    return sum(1 << i for i, r in enumerate(universe)
               if (r[1] in pool if r[0] == 'present' else (r[1] in pool) != (r[2] in pool)))


def validate(n, pools, capacity):
    if n < 0 or capacity < 1:
        raise ValueError('invalid parameters')
    if any(not p or len(p) > capacity or any(v not in range(n) for v in p) for p in pools):
        raise ValueError('invalid pool')
    sig = [tuple(i for i, p in enumerate(pools) if v in p) for v in range(n)]
    if any(not s for s in sig) or len(set(sig)) != n:
        raise ValueError('distinct nonzero signatures required')
    return sig


def lower_bound(n, capacity):
    """Information and coverage lower bounds for unrestricted mixing."""
    if n < 0 or capacity < 1:
        raise ValueError('invalid parameters')
    return max(n.bit_length(), (n + capacity - 1) // capacity) if n else 0


def greedy_test_cover(n, capacity, candidates=None, max_candidates=200000):
    """Choose the pool covering the most uncovered requirements at every step.

    H_|U| <= 1+ln(|U|) approximation when the candidate family covers U.
    Runtime is polynomial in the explicit family size; enumeration is O(n^T)
    for fixed T and exponential in general. A cap raises rather than silently
    sampling candidates or claiming an invalid full-family guarantee.
    """
    if n < 0 or capacity < 1:
        raise ValueError('invalid parameters')
    if candidates is None:
        count = sum(comb(n, k) for k in range(1, min(n, capacity) + 1))
        if count > max_candidates:
            raise ValueError(f'{count} candidate pools exceed enumeration cap {max_candidates}')
        candidates = [frozenset(c) for k in range(1, min(n, capacity) + 1) for c in combinations(range(n), k)]
    else:
        candidates = [frozenset(c) for c in candidates]
    candidates = sorted(set(candidates), key=lambda p: (len(p), tuple(sorted(p))))
    if any(not p or len(p) > capacity or any(v not in range(n) for v in p) for p in candidates):
        raise ValueError('invalid candidate pool')
    universe = requirements(n)
    masks = [mask_for(p, universe) for p in candidates]
    uncovered = (1 << len(universe)) - 1
    result, trace = [], []
    while uncovered:
        gains = [(m & uncovered).bit_count() for m in masks]
        best = max(range(len(gains)), key=lambda i: gains[i], default=None)
        if best is None or gains[best] == 0:
            raise ValueError('candidate family cannot cover all requirements')
        uncovered &= ~masks[best]
        result.append(candidates[best])
        trace.append({'pool': sorted(candidates[best]), 'gain': gains[best], 'remaining': uncovered.bit_count()})
    validate(n, result, capacity)
    return result, {'candidate_count': len(candidates), 'requirement_count': len(universe),
                    'harmonic_bound': sum(1 / k for k in range(1, len(universe) + 1)), 'trace': trace}
