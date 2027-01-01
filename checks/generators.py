"""Test the orbit reduction used to build point transporters.

The test keeps explicit subproduct words. It checks transitivity by a
separate forward traversal of the output action.
"""
from collections import Counter
from itertools import permutations, product
from random import Random


def then(p, q):
    return tuple(q[x] for x in p)


def parts(gs, n):
    unseen = set(range(n))
    answer = []
    while unseen:
        queue = [min(unseen)]
        unseen.remove(queue[0])
        for x in queue:
            for g in gs:
                v = g[x]
                if v in unseen:
                    unseen.remove(v)
                    queue.append(v)
        orbit = frozenset(queue)
        assert all(g[x] in orbit for g in gs for x in queue)
        answer.append(orbit)
    return answer


def moved(p, C):
    return any(p[x] not in C for x in C)


def test(gs, stats):
    n = len(gs[0])
    # Construct a spanning tree on points, retaining generator labels.
    todo, seen, tree = [0], {0}, []
    for x in todo:
        for j, p in enumerate(gs):
            y = p[x]
            if y in seen:
                continue
            todo.append(y)
            seen.add(y)
            tree.append((x, y, j))
    if len(seen) < n:
        assert len(parts(gs, n)) > 1
        stats['intransitive'] += 1
        return
    stats['transitive'] += 1
    new = []
    identity = tuple(range(n))
    orbits = parts(new, n)
    while len(orbits) > 1:
        t = len(orbits)
        # Project the original tree onto the new orbits.
        label = {x: i for i, C in enumerate(orbits) for x in C}
        visited, labels = {label[0]}, []
        for x, y, j in tree:
            assert label[x] in visited
            if label[y] not in visited:
                visited.add(label[y])
                if j not in labels:
                    labels.append(j)
        assert len(visited) == t and 0 < len(labels) <= min(len(gs), t - 1)
        assigned = {j: [] for j in labels}
        for C in orbits:
            first = next(j for j in labels if moved(gs[j], C))
            assigned[first].append(C)

        # For each label compare the two candidate suffix products.
        P, word = identity, []
        for j in reversed(labels):
            Q = then(gs[j], P)
            bucket = assigned[j]
            assert all(moved(P, C) or moved(Q, C) for C in bucket)
            if sum(moved(Q, C) for C in bucket) > sum(moved(P, C) for C in bucket):
                P = Q
                word.insert(0, j)
        reconstructed = identity
        for j in word:
            reconstructed = then(reconstructed, gs[j])
        assert P == reconstructed
        assert 2 * sum(moved(P, C) for C in orbits) >= t
        new.append(P)
        orbits = parts(new, n)
        assert 4 * len(orbits) <= 3 * t
        stats['rounds'] += 1
    stats['max_rounds'] = max(stats['max_rounds'], len(new))

    # Independent check via point images in the output semigroup.
    seen = {0}
    for _ in range(n):
        nxt = seen | {g[x] for g in new for x in seen}
        if seen == nxt:
            break
        seen = nxt
    assert len(seen) == n


def main():
    stats = Counter()
    for n in range(2, 6):
        for gs in product(permutations(range(n)), repeat=2):
            test(gs, stats)
    total = stats['transitive'] + stats['intransitive']
    print('All ordered permutation pairs on 2..5 states', total, dict(stats))
    rng, stats = Random(503412), Counter()
    for n in (8, 17, 32, 64, 127, 256):
        # Adjacent transpositions and transpositions along a star.
        for root in (False, True):
            gs = []
            for i in range(n - 1):
                x = 0 if root else i
                p = list(range(n))
                p[x], p[i + 1] = p[i + 1], p[x]
                gs.append(tuple(p))
            for _ in range(5):
                rng.shuffle(gs)
                test(gs, stats)
        for _ in range(40):
            gs = [tuple((i + 1) % n for i in range(n))]
            for _ in range(rng.randrange(2, 16)):
                p = list(range(n))
                rng.shuffle(p)
                gs.append(tuple(p))
            rng.shuffle(gs)
            test(gs, stats)
    print('Generated transitive systems on 8..256 states', dict(stats))


if __name__ == '__main__':
    main()
