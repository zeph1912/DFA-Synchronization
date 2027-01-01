"""A small-instance implementation of the randomized decision procedure.

A letter is a tuple of targets indexed by source. A map on an image may be
a dictionary, because the surviving states need not be consecutive. All
maps act on the right. The optional diagnostic in find_word is used only
by the test suite. See README.md for the finite budgets and simplifications.
"""
from collections import deque
from itertools import product
from math import ceil, log

from .pool import linear_depth, push, source, trial
from .root import apply_word, direct_power, tree
from .shrink import compose, inverse, omega, star_matching, transporters


def chain(a, b):
    """Compose two dictionaries, acting by a and then b."""
    return {i: b[x] for i, x in a.items()}


def invert(a):
    return {x: i for i, x in a.items()}


def pair_truth(letters):
    """Exact decision by reverse search from the diagonal of the pair graph."""
    n = len(letters[0])
    edges = {(x, y): [] for x in range(n) for y in range(n)}
    for x, y in edges:
        for a in letters:
            edges[a[x], a[y]].append((x, y))
    marked = {(x, x) for x in range(n)}
    queue = deque(marked)
    while queue:
        for z in edges[queue.popleft()]:
            if z not in marked:
                marked.add(z)
                queue.append(z)
    return len(marked) == n * n


def sole_sink(letters):
    """Restrict to states reachable from every state, or detect two sinks."""
    rows = [{x} for x in range(len(letters[0]))]
    for x, reachable in enumerate(rows):
        queue = deque([x])
        while queue:
            u = queue.popleft()
            for a in letters:
                if a[u] not in reachable:
                    reachable.add(a[u])
                    queue.append(a[u])
    states = sorted(set.intersection(*rows))
    if not states:
        return None
    loc = {v: i for i, v in enumerate(states)}
    return tuple(tuple(loc[a[x]] for x in states) for a in letters)


def paths(states, generators):
    """Store one permutation from the root to each state on this carrier."""
    ordered = sorted(states)
    pos = {v: i for i, v in enumerate(ordered)}
    maps = transporters([tuple(pos[g[x]] for x in ordered) for g in generators])
    return {x: {u: ordered[p[i]] for i, u in enumerate(ordered)}
            for x, p in zip(ordered, maps)}


def closure(letters, f, old, stats, h=1):
    """Keep the least image state fixed until every local test is invertible."""
    states = sorted(set(f))
    q = states[0]
    if old is None:
        incoming, marked, _ = tree(q, letters, True, h)
        outgoing, _, _ = tree(q, letters, False, h)
        words = [w for j in range(1, h + 1)
                 for w in product(range(len(letters)), repeat=j)]
        words.extend(outgoing[d] for d in sorted(marked))
        raw = [{x: apply_word(x, w, letters) for x in states} for w in words]

        def back(t):
            return {x: apply_word(x, incoming[t], letters) for x in states}
    else:
        raw = [chain(invert(old[q]), old[v]) for v in states]

        def back(t):
            return chain(invert(old[t]), old[q])

    while True:
        tests = [{x: f[a[x]] for x in states} for a in raw]
        bad = next((a for a in tests if len(set(a.values())) < len(states)), None)
        if bad is None:
            return f, paths(states, tests)

        # The first power may displace q. Move its image t back to q and
        # take a new power. This returns a strict subimage containing q.
        F = direct_power(bad)
        t = F[q]
        J = chain(F, back(t))
        K = direct_power({x: f[J[x]] for x in states})
        assert K[q] == q
        f = tuple(K[y] for y in f)
        assert len(set(f)) < len(states) and f[q] == q and compose(f, f) == f
        stats['root-corrections'] += int(t != q)
        stats['initial contractions' if old is None else 'later contractions'] += 1
        states = sorted(set(f))


def find_word(letters, f, pool, T, rng, stats, diagnostic):
    """Find a source S and a word w for which the bins of Swf are uneven."""
    n = len(f)
    extended = tuple(tuple(a) + tuple(range(n, n + n.bit_length())) for a in letters)
    for _, S, _ in pool:
        if len(S) % len(T):
            stats['nondivisibility'] += 1
            return S, ()
    pool.append((source(n, T), T, ()))
    for _ in range(6):
        hit = trial(rng, pool, extended, f, T, (n + 1) * 4, stats)
        if hit:
            i, suffix, _ = hit
            row, S, word = pool[i]
            for a in suffix:
                row = push(row, extended[a])
                word += (a,)
                pool.append((row, S, word))
            stats['old hits' if S != T else 'fresh hits'] += 1
            return S, word
    # For fixed test seeds we also check for missed witnesses. Never use the
    # diagnostic to supply a word or correct an answer in the solver.
    if diagnostic:
        assert linear_depth(pool, extended, f, T) is None
    stats['timeouts'] += 1
    return None


def sampler(T, maps, F, rng, stats):
    """Translate the current image T inside S to obtain a singular return."""
    S = sorted(maps)
    m, r = len(S), len(T)
    bins = {j: [] for j in T}
    for i in S:
        bins[F[i]].append(i)
    j = max(T, key=lambda j: abs(r * len(bins[j]) - m))
    assert 2 * abs(r * len(bins[j]) - m) >= r
    if r == m:
        return F

    # Test a small part of the chosen bin using inverse factors. A missed
    # whole bin or two hits in a single bin certify that the return is singular.
    bucket = bins[j][: (2 * m + r - 1) // r]
    steps = ceil(m * log(64 * (m / r) ** 2))
    rev = {i: invert(maps[i]) for i in S}
    for _ in range(10_000):
        stats['sampler trials'] += 1
        seq = [(rng.choice(S), rng.choice(S)) for _ in range(steps)]
        zs = bucket[:]
        for i, j in reversed(seq):
            zs = [maps[i][rev[j][x]] for x in zs]
        z = len(set(zs).intersection(T))
        if z >= 2 or (z == 0 and r * len(bucket) < 2 * m):
            curr = {x: x for x in T}
            for i, j in seq:
                curr = {x: maps[j][rev[i][y]] for x, y in curr.items()}
            assert z == len(set(curr.values()).intersection(bucket))
            result = chain(curr, F)
            assert len(set(result.values())) < r
            stats['sampler successes'] += 1
            return result
    stats['sampler timeouts'] += 1
    return None


def shrink(f, maps, h, stats):
    """Use a matching of translated collision pairs when the rank is large."""
    T = sorted(maps)
    pos = {t: i for i, t in enumerate(T)}
    r = len(T)
    e = omega(tuple(pos[h[x]] for x in T))
    assert len(set(e)) < r
    if r >= 20:
        p = next(i for i in range(r) if i != e[i])
        pp = [tuple(pos[maps[t][x]] for x in T) for t in T]
        hist, match = star_matching(pp, p, e[p], None, stats)
        perms = []
        for parent, t, _ in hist:
            perms.append(t if parent is None else compose(perms[parent], t))
        y = tuple(range(r))
        while len(set(y)) > r - r // 10:
            U = set(y)
            b = perms[next(i for i in match if set(hist[i][2]) <= U)]
            y = compose(y, compose(compose(inverse(b), e), b))
            stats['matched maps'] += 1
        e = omega(y)
    nf = tuple(T[e[pos[v]]] for v in f)
    assert 20 * len(set(nf)) <= 19 * r and compose(nf, nf) == nf
    return nf


def decide(letters, rng, stats, high=False, *, diagnostic=False):
    """Test a nonempty alphabet. A timeout counts as a negative decision.

    With high=True, discard history above half the sink size. This exposes
    both restart policies at the sizes used in the differential checks.
    """
    letters = sole_sink(letters)
    if letters is None:
        return False
    n = len(letters[0])
    f = tuple(range(n))
    old, pool, groups = None, [], {}
    while True:
        f, transport = closure(letters, f, old, stats)
        T = tuple(sorted(set(f)))
        if len(T) == 1:
            return True
        restart = high and 2 * len(T) > n
        if restart:
            pool.clear()
            groups.clear()
        groups[T] = transport
        hit = find_word(letters, f, pool, T, rng, stats, diagnostic)
        if hit is None:
            return False
        S, word = hit
        F = {x: f[apply_word(x, word, letters)] for x in S}
        h = sampler(T, groups[S], F, rng, stats)
        if h is None:
            return False
        f = shrink(f, transport, h, stats)
        old = None if restart else transport
        if restart:
            pool.clear()
            groups.clear()
