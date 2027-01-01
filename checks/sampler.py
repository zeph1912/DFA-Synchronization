"""Exhaust normalized point transporters at sizes three and four.

Integer weights count the subsets reached by all products of a given length.
This preserves all dependencies between the images of different points.
"""
from collections import Counter
from fractions import Fraction
from itertools import combinations, permutations, product


def inv(p):
    return tuple(p.index(i) for i in range(len(p)))


def comp(p, q):
    return tuple(q[x] for x in p)


def solve():
    checks = sample_classes = 0
    worst = Fraction(1 << 30)
    for m in (3, 4):
        states = tuple(range(m))
        choices = [[p for p in permutations(states) if p[0] == i] for i in states]
        choices[0] = [states]
        for tables in product(*choices):
            sample_classes += 1
            factors = Counter(comp(inv(p), q) for p in tables for q in tables)
            for r in range(2, m):
                R = Fraction(m, r)
                steps = 6 * m * (1 + next(i for i in range(30) if 1 << i >= R))
                subsets = [frozenset(s) for s in combinations(states, r)]
                trans = {s: Counter() for s in subsets}
                for s in subsets:
                    for h, k in factors.items():
                        trans[s][frozenset(h[x] for x in s)] += k
                for T in subsets:
                    freq = {T: 1}
                    for _ in range(steps):
                        after = Counter()
                        for s, value in freq.items():
                            for u, c in trans[s].items():
                                after[u] += c * value
                        freq = after
                    total = sum(freq.values())
                    assert total == m ** (2 * steps)
                    for mask in range(1 << m):
                        B = frozenset(i for i in states if (mask >> i) & 1)
                        if abs(len(B) - R) < Fraction(1, 2) or len(B) > 3 * R:
                            continue
                        low = len(B) < R
                        succ = sum(cnt for U, cnt in freq.items()
                                   if (B.isdisjoint(U) if low else len(B & U) >= 2))
                        checks += 1
                        lower = 1 / (4 * R) if low else 1 / (12 * R * R)
                        ratio = Fraction(succ, total) / lower
                        worst = min(worst, ratio)
                        assert ratio >= 1
    print('Exact subset-walk distributions: normalized transporter systems', sample_classes,
          'probability checks', checks, 'smallest success/lower bound', round(float(worst), 6))


if __name__ == '__main__':
    solve()
