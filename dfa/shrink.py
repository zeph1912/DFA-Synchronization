"""Reference tests for matching and sparse conjugates on a transitive carrier.

Run with Python 3.9+ and assertions enabled. The reference uses full transport
tables throughout. It tests the two star routines, the pointer recurrence for
translated sparse lists, and the reverse scan against direct function
composition. It does not model packed RAM costs.
"""

from collections import Counter, deque
from random import Random


def compose(a, b):
    """Right action, a first."""
    return tuple(b[x] for x in a)


def inverse(p):
    out = [None] * len(p)
    for i, j in enumerate(p):
        assert out[j] is None
        out[j] = i
    return tuple(out)


def omega(a):
    n = len(a)
    deg = [0] * n
    pred = [0] * n
    for y in a:
        deg[y] += 1
    order = [x for x in range(n) if not deg[x]]
    for x in order:
        deg[a[x]] -= 1
        if not deg[a[x]]:
            order.append(a[x])
    for x, d in enumerate(deg):
        if d:
            pred[a[x]] = x
    out = list(range(n))
    for x in reversed(order):
        out[x] = pred[out[a[x]]]
    out = tuple(out)
    assert compose(out, out) == out
    assert compose(out, a) == compose(a, out)
    return out


def transporters(gens):
    """Full path tables of a spanning tree with root 0."""
    n = len(gens[0])
    root = tuple(range(n))
    paths = [None] * n
    paths[0] = root
    queue = deque([0])
    labels = gens + [inverse(p) for p in gens]
    while queue:
        x = queue.popleft()
        for p in labels:
            y = p[x]
            if paths[y] is None:
                paths[y] = compose(paths[x], p)
                queue.append(y)
    assert all(p is not None and p[0] == x for x, p in enumerate(paths))
    return paths


def star_matching(paths, p, q, rng, counts):
    """Return pointer history and indices of matched edges.

    Each history item stores a parent, a one-step transport and an unordered
    edge. In tested examples, paths[v] maps the root to v.
    """
    n = len(paths)
    size = n // 10
    identity = tuple(range(n))
    history = [(None, identity, (p, q))]
    star = [(q, 0)]
    x = p
    for _ in range(300):
        d = len(star)
        maps = [compose(inverse(paths[x]), b) for b in paths]
        assert all(t[x] == v for v, t in enumerate(maps))
        matched = set()
        chosen = []
        for v, t in enumerate(maps):
            if v in matched:
                continue
            options = (star if rng is None else
                       (rng.choice(star) for _ in range(4 * n.bit_length())))
            for u, parent in options:
                y = t[u]
                if y not in matched:
                    matched.update((v, y))
                    chosen.append((parent, t, (v, y)))
                    break
            if len(chosen) == size:
                assert len(matched) == 2 * size
                idx = list(range(len(history), len(history) + size))
                history.extend(chosen)
                return history, idx

        if rng is None:
            incoming = Counter(t[u] for t in maps for u, _ in star)
            center = max(incoming, key=incoming.get)
            assert incoming[center] > 4 * d
        else:
            center = rng.choice(maps)[rng.choice(star)[0]]

        leaf_parent = dict(star)
        candidates = []
        for v, t in enumerate(maps):
            u = inverse(t)[center]
            if u in leaf_parent:
                candidates.append((leaf_parent[u], t, (center, v)))
        if 2 * len(candidates) < 3 * d:
            assert rng is not None
            counts['retries'] += 1
            continue
        counts['growth'] += 1
        x = center
        star = []
        for record in candidates:
            star.append((record[2][1], len(history)))
            history.append(record)
        assert len(dict(star)) == len(star)
    raise AssertionError("too many retries")


def check(h, paths, rng, counts):
    n = len(h)
    e = omega(h)
    points = [(i, j) for i, j in enumerate(e) if i != j]
    p, q = points[0]
    history, matched = star_matching(paths, p, q, rng, counts)
    perm = []
    pairs = []
    dense = []
    for parent, t, edge in history:
        b = t if parent is None else compose(perm[parent], t)
        perm.append(b)
        sparse = points if parent is None else [(t[x], t[y]) for x, y in pairs[parent]]
        pairs.append(sparse)
        assert {b[p], b[q]} == set(edge)
        direct = compose(compose(inverse(b), e), b)
        dense.append(direct)
        assert {x: y for x, y in sparse} == {x: y for x, y in enumerate(direct) if x != y}
        assert direct[edge[0]] == direct[edge[1]]
        counts['history'] += 1

    identity = tuple(range(n))
    product = identity
    live = set(identity)
    incident = {}
    for i in matched:
        for x in history[i][2]:
            assert x not in incident
            incident[x] = i
    eligible = set(matched)
    order = []
    while len(live) > n - len(matched):
        assert eligible
        i = min(eligible)  # reference tie-breaking only
        order.append(i)
        before = set(live)
        for x, y in pairs[i]:
            if x not in live:
                continue
            live.remove(x)
            live.add(y)
            for z in (x, y):
                if z in incident:
                    j = incident[z]
                    if all(w in live for w in history[j][2]):
                        eligible.add(j)
                    else:
                        eligible.discard(j)
        counts['reintroduced'] += len(live - before)
        product = compose(product, dense[i])
        assert set(product) == live
        assert len(live) < len(before)
        assert eligible == {j for j in matched if all(w in live for w in history[j][2])}
    assert len(order) <= len(matched)
    counts['applications'] += len(order)
    rev = list(identity)
    for i in reversed(order):
        for x, y in pairs[i]:
            rev[x] = rev[y]
    assert tuple(rev) == product
    final = omega(product)
    assert len(set(final)) <= n - n // 10
    counts['checks'] += 1


def swap(n, i):
    p = list(range(n))
    p[0], p[i] = p[i], p[0]
    return tuple(p)


def main():
    assert __debug__, "run without -O"
    cases = Random(121829)
    matcher = Random(94413)
    det, rand = Counter(), Counter()
    count = 0
    for n in (20, 21, 29, 30, 36, 48, 64, 97, 128):
        base = tuple(range(n))
        cycle = tuple((i + 1) % n for i in base)
        random_permutation = tuple(cases.sample(base, n))
        for gens in ([cycle], [cycle, random_permutation],
                     [swap(n, i) for i in range(1, n)]):
            paths = transporters(gens)
            # Under the cycle action, the second translate can restore
            # point 0 after the first map removed it.
            h = (1, 1, n - 2) + base[3:]
            for mode, counter in ((None, det), (matcher, rand)):
                check(h, paths, mode, counter)
            count += 1
            for d in (1, 2, 3, n // 10, n // 3, n // 2, n - 2, n - 1):
                holes = {0, *cases.sample(base[2:], d - 1)}
                survivors = [i for i in base if i not in holes]
                h = tuple(1 if i == 0 else cases.choice(survivors) if i in holes else i
                          for i in base)
                assert len(set(h)) == n - d
                for mode, counter in ((None, det), (matcher, rand)):
                    check(h, paths, mode, counter)
                count += 1
            for _ in range(6):
                h = tuple(cases.randrange(n) for _ in base)
                if len(set(h)) == n:
                    continue
                for mode, counter in ((None, det), (matcher, rand)):
                    check(h, paths, mode, counter)
                count += 1
    assert min(det['growth'], rand['growth'], det['reintroduced'], rand['reintroduced']) > 0
    print("test runs per routine (cases may repeat):", count)
    for name, counter in (("deterministic", det), ("randomized", rand)):
        print(name, dict(sorted(counter.items())))
    print("PASS")


if __name__ == '__main__':
    main()
