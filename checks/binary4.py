"""Exhaust all four-state binary tables against the exact pair oracle."""
from collections import Counter
from itertools import product
from random import Random

from dfa.reference import decide, pair_truth


def main():
    rng = Random(26381)
    stats = Counter()
    letters = product(range(4), repeat=4)
    for i, table in enumerate(product(letters, repeat=2)):
        truth = pair_truth(table)
        result = decide(table, rng, stats, high=(i % 2 == 0), diagnostic=True)
        assert truth == result, (i, table, truth, result)
        stats['yes' if result else 'no'] += 1
    assert i + 1 == 65536
    print('All four-state binary tables', i + 1, dict(stats))


if __name__ == '__main__':
    main()
