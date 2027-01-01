"""Small reference checks for the adaptive row-pool test, Python 3, no packages.

This tests the linear module only.  Each case supplies a DFA, nested image sets
and retractions.  Retractions round forward to the next point of an equally
spaced set on a cycle.  On the shrinking examples a unit forward collapse and
a cycle generate these retractions.  The cycle powers act transitively on each
such image.  A cycle-only example tests rejection at rank n.

Use ordinary lists, dense random mixtures in the source span, and Gaussian
elimination to check the invariants.  This is not the packed implementation.
Run python3 -m dfa.pool with assertions enabled.
"""
from collections import Counter, deque
from itertools import product
from random import Random

SEED = 908172


def gf_product(x, y):
    """GF(32) in the polynomial basis modulo t^5 + t^2 + 1."""
    answer = 0
    while y:
        if y & 1:
            answer ^= x
        y >>= 1
        x <<= 1
        if x & 32:
            x ^= 0b100101
    return answer


MUL = [[gf_product(i, j) for j in range(32)] for i in range(32)]
INV = [0] + [MUL[i].index(1) for i in range(1, 32)]


def addmul(x, k, y):
    table = MUL[k]
    return tuple(u ^ table[v] for u, v in zip(x, y))


def dot(x, y):
    result = 0
    for u, v in zip(x, y):
        result ^= MUL[u][v]
    return result


def push(x, a):
    y = [0] * len(x)
    for i, j in enumerate(a):
        y[j] ^= x[i]
    return tuple(y)


def pull(y, a):
    return tuple(y[j] for j in a)


def valuation(m):
    assert m > 0
    return (m & -m).bit_length() - 1


def source(n, S):
    return (tuple(int(j in S) for j in range(n)) +
            tuple(int(j == valuation(len(S))) for j in range(n.bit_length())))


def insert(basis, x):
    """Insert x in a row-echelon basis, returning whether the rank grew."""
    for j, p in basis.items():
        if x[j]:
            x = addmul(x, x[j], p)
    for j, a in enumerate(x):
        if a:
            basis[j] = tuple(MUL[INV[a]][b] for b in x)
            return True
    return False


def rank(rows):
    basis = {}
    for x in rows:
        insert(basis, x)
    return len(basis)


def violation(x, f, T):
    bins = push(x, f)  # f has n entries, so only the first n columns are used.
    return any(bins[j] != x[len(f) + valuation(len(T))] for j in T)


def linear_depth(pool, letters, f, T):
    """Exact shortest nonzero suffix length by increasing reachable spans."""
    seen = {}
    frontier = [x for x, _, _ in pool if insert(seen, x)]
    depth = 0
    while frontier:
        if any(violation(x, f, T) for x in frontier):
            return depth
        new = []
        for x, a in product(frontier, letters):
            y = push(x, a)
            if insert(seen, y):
                new.append(y)
        frontier = new
        depth += 1
    return None


def explicit_depth(pool, letters, f, T):
    """Independent BFS over deterministic rows, with no linear pruning."""
    seen = {x for x, _, _ in pool}
    queue = deque((x, 0) for x in seen)
    while queue:
        x, depth = queue.popleft()
        if violation(x, f, T):
            return depth
        for a in letters:
            y = push(x, a)
            if y not in seen:
                seen.add(y)
                queue.append((y, depth + 1))
    return None


def exact_counts(S, word, letters, f):
    bins = [0] * len(f)
    for start in S:
        x = start
        for a in word:
            x = letters[a][x]
        bins[f[x]] += 1
    return bins


def trial(rng, pool, letters, f, T, budget, stats):
    n = len(f)
    N = n + n.bit_length()
    # The last block implements the variable bin baseline in characteristic two.
    projection = [rng.randrange(32) for _ in range(n)]
    y = list(pull(projection, f)) + [0] * n.bit_length()
    for j in T:
        y[n + valuation(len(T))] ^= projection[j]
    initial_column = tuple(y)
    z = (0,) * N
    weights = [rng.randrange(32) for _ in pool]
    for (x, _, _), k in zip(pool, weights):
        z = addmul(z, k, x)
    rows = [z, z]
    coeffs = [None, None]
    for step in range(budget + 1):
        if dot(rows[-1], y):
            break
        if step == budget:
            return None
        c = [rng.randrange(32) for _ in letters]
        new = rows[-2]
        for k, a in zip(c, letters):
            new = addmul(new, k, push(rows[-1], a))
        rows.append(new)
        coeffs.append(c)
    i = len(rows) - 1
    backward = []
    while i >= 2:
        if dot(rows[i - 2], y):
            stats['skip_backsteps'] += 1
            i -= 2
            continue
        for a, letter in enumerate(letters):
            col = pull(y, letter)
            if coeffs[i][a] and dot(rows[i - 1], col):
                backward.append(a)
                y = col
                i -= 1
                break
        else:
            raise AssertionError('Nonzero recurrence has no contributing term')
    assert dot(z, y)
    index = next(j for j, (x, _, _) in enumerate(pool) if weights[j] and dot(x, y))
    return index, tuple(reversed(backward)), initial_column


def next_size(m):
    p = next(d for d in range(2, m+1) if m % d == 0)
    return m // p


def cycle_case(n, rng, stats, extras, only_cycle=False):
    """Cyclic permutation and an adjacent unit collapse, plus optional letters."""
    offset = rng.randrange(n)
    cycle = tuple((i+1) % n for i in range(n))
    raw = [cycle]
    if not only_cycle:
        collapse = rng.randrange(n)
        raw.append(tuple((i+1) % n if i == collapse else i for i in range(n)))
        for _ in range(extras):
            a = list(range(n))
            rng.shuffle(a)
            if rng.randrange(2):
                a[rng.randrange(n)] = rng.randrange(n)
            raw.append(tuple(a))
    N = n + n.bit_length()
    letters = [a + tuple(range(n, N)) for a in raw]
    pool = []  # Each entry contains a row, its original state set and its word.
    total_depth = 0
    r = n
    while r > 1:
        gap = n // r
        T = tuple(sorted((offset + gap*i) % n for i in range(r)))
        f = tuple((i + ((offset-i) % gap)) % n for i in range(n))
        assert set(f) == set(T) and all(f[x] == x for x in T)
        assert all(set(T) <= set(S) and len(S) % r == 0 for _, S, _ in pool)
        pool.append((source(n, T), T, ()))
        depth = linear_depth(pool, letters, f, T)
        if n <= 12:
            assert depth == explicit_depth(pool, letters, f, T)
            stats['explicit_bfs_checks'] += 1
        if depth is None:
            assert only_cycle and r == n
            assert trial(rng, pool, letters, f, T, 8*N, stats) is None
            stats['no_witness'] += 1
            return
        assert not only_cycle
        total_depth += depth
        assert total_depth <= N
        stats['max_depth'] = max(stats['max_depth'], depth)
        stats['depth_sum'] += depth
        # For these tests use four dense-mixture trials per doubling budget.
        budget = 1
        result = None
        while not result and budget <= 64*N:
            for _ in range(4):
                result = trial(rng, pool, letters, f, T, budget, stats)
                if result:
                    break
            budget *= 2
        assert result
        index, suffix, column = result
        x, S, prefix = pool[index]
        stats['successful'] += 1
        stats['historical_sets'] += int(S != T)
        stats['reused_nonempty_prefixes'] += int(bool(prefix))
        stats['even_quotient'] += int((len(S)//r) % 2 == 0)
        stats['odd_historical_quotient'] += int(S != T and (len(S)//r) % 2 == 1)
        assert depth <= len(suffix)
        old_rank = rank(x0 for x0, _, _ in pool)
        word = prefix
        for a in suffix:
            word += (a,)
            x = push(x, letters[a])
            pool.append((x, S, word))
        assert dot(x, column) and violation(x, f, T)
        counts = exact_counts(S, word, letters, f)
        assert any((counts[j] - len(S)//r) % 2 for j in T)
        assert sum(counts) == len(S)
        expected = source(n, S)
        for a in word:
            expected = push(expected, letters[a])
        assert expected == x
        new_rank = rank(x0 for x0, _, _ in pool)
        assert new_rank >= old_rank + depth
        stats['rank_gain'] += new_rank - old_rank
        assert total_depth <= new_rank
        r = next_size(r)
    stats['completed_chains'] += 1


def cancellation_checks(stats):
    # A reset collapses every state.  An older source of size 2r therefore
    # gives an all-even bin discrepancy, invisible to the field at rank r.
    # The current source detects the missing bin at every r > 1.
    for r in range(2, 17):
        n = 2*r
        T = tuple(range(r))
        S = tuple(range(n))
        f = tuple(i % r for i in S)
        reset = (0,)*n + tuple(range(n, n+n.bit_length()))
        old = source(n, S)
        now = source(n, T)
        assert not violation(old, f, T)
        after = push(old, reset)
        assert not violation(after, f, T)
        counts = exact_counts(S, (0,), [reset], f)
        assert counts[1] == 0 and all((counts[j]-2) % 2 == 0 for j in T)
        assert violation(push(now, reset), f, T)
        pool = [(old, S, ()), (after, S, (0,)), (now, T, ())]
        assert linear_depth(pool, [reset], f, T) == 1
        assert explicit_depth(pool, [reset], f, T) == 1
        stats['cancellations'] += 1


def main():
    if not __debug__:
        raise RuntimeError('Run with Python assertions enabled')
    rng = Random(SEED)
    stats = Counter()
    for n in [4, 6, 8, 9, 12, 16, 18, 24, 27, 32]:
        cycle_case(n, rng, stats, 0, only_cycle=True)
        for i in range(40):
            cycle_case(n, rng, stats, 0 if i < 20 else 1 + i % 2)
    cancellation_checks(stats)
    assert stats['historical_sets'] and stats['reused_nonempty_prefixes']
    assert stats['even_quotient'] and stats['odd_historical_quotient']
    print('seed', SEED)
    for name in sorted(stats):
        print(name, stats[name])


if __name__ == '__main__':
    main()
