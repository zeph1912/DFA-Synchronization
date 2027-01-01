"""Use one representative of each first-letter conjugacy class.

Run the full reference with every ordered second letter. The independent
decision oracle enumerates reachable subsets, with no linear pruning.
"""
from collections import Counter
from itertools import permutations, product
from random import Random

from dfa.reference import decide


def by_subsets(letters):
    start = frozenset(range(len(letters[0])))
    todo = [start]
    seen = {start}
    for S in todo:
        if len(S) == 1:
            return True
        for letter in letters:
            R = frozenset(letter[x] for x in S)
            if R not in seen:
                todo.append(R)
                seen.add(R)
    return False


def rep5():
    n = 5
    states = range(n)
    labels = list(permutations(states))
    columns = list(product(states, repeat=n))
    used = set()
    stats, count = Counter(), Counter()
    rng = Random(920116)
    for a in columns:
        if a in used:
            continue
        orbit = set()
        for p in labels:
            col = [-1] * n
            for x in states:
                col[p[x]] = p[a[x]]
            orbit.add(tuple(col))
        assert not orbit & used
        used.update(orbit)
        count['first_column_orbits'] += 1
        for i, b in enumerate(columns):
            truth = by_subsets((a, b))
            result = decide((a, b), rng, stats, high=(i % 2 == 0), diagnostic=True)
            assert result == truth, (a, b, result, truth)
            count['direct_comparisons'] += 1
            count['yes' if truth else 'no'] += 1
            count['weighted_yes' if truth else 'weighted_no'] += len(orbit)
        if len(used) == n**n:
            break
    assert len(used) == n**n
    assert count['weighted_yes'] + count['weighted_no'] == n**(2*n)
    print('Five states, two letters. No mismatches.')
    print(dict(count))
    print(dict(stats))


if __name__ == '__main__':
    rep5()
