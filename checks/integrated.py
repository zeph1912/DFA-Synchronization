"""Differential checks against the ordered-pair decision oracle."""
from collections import Counter
from itertools import product
from random import Random

from dfa.reference import decide, pair_truth


def examples(rng):
    for n in range(1, 4):
        yield from product(product(range(n), repeat=n), repeat=2)
    for n in range(4, 18):
        for _ in range(95):
            yield tuple(tuple(rng.choices(range(n), k=n)) for _ in range(rng.randrange(2, 5)))
    for n in list(range(4, 21)) + [24, 28, 32, 36, 40]:
        cycle = tuple((i + 1) % n for i in range(n))
        for d in range(1, min(6, n)):
            yield cycle, tuple(d if i == 0 else i for i in range(n))
        if n % 2 == 0:
            yield cycle, tuple(i - 1 if i in {1, n // 2 + 1} else i for i in range(n))
        yield cycle, tuple(range(n))
        yield cycle, (0,) * n

    # The first letter projects all layers onto a cyclic core. Entering a
    # layer, then reading the last letter, exposes a hidden singular map.
    for r in [4, 6, 8, 10, 12, 16, 20, 22, 24, 32]:
        projection = tuple(range(r)) * 3
        cycle = tuple((i + 1) % r for i in projection)
        b1 = tuple(i + r for i in projection)
        b2 = tuple(i + 2 * r for i in projection)
        for i in range(6):
            if i < 4:
                first = tuple(x % (r // 2) for x in range(r))
            else:
                first = tuple(x if x != r - 1 else 0 for x in range(r))
            second = tuple(x if x != i % r else (x + 1) % r for x in range(r))
            yield projection, cycle, b1, b2, tuple(range(r)) + first + second


def main():
    rng = Random(29341)
    stats = Counter()
    for i, table in enumerate(examples(Random(3404))):
        truth = pair_truth(table)
        verdict = decide(table, rng, stats, high=i % 2 == 0, diagnostic=True)
        assert truth == verdict, (i, table, truth, verdict)
        stats['yes' if verdict else 'no'] += 1
    print('End-to-end comparisons', i + 1, dict(stats))


if __name__ == '__main__':
    main()
