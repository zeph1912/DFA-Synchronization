"""Small-instance differential checks for the rooted closure.

Run with Python 3.10+ and assertions enabled, for example
    python3 -m dfa.root --seed 20261229 --cases 400

Use actual path words, union-find blocks, changing incoming bags, checkpoint
buckets and lazy inverse lists. Compare against direct transition tables and
an orbit-by-orbit power calculation. We deliberately use ordinary sets,
unpacked bit vectors and small checkpoint spacings. This checks identities
and bookkeeping, not the packed data structures, speedup or full decision
algorithm. Every trial starts in a strongly connected automaton.
"""
import argparse
from collections import Counter, deque
from random import Random


def apply_word(x, word, letters):
    for a in word:
        x = letters[a][x]
    return x


def direct_power(mapping):
    """The eventual power at exponents divisible by every period."""
    result = {}
    for x in mapping:
        path, index, z = [], {}, x
        while z not in index:
            index[z] = len(path)
            path.append(z)
            z = mapping[z]
        tail, period = index[z], len(path) - index[z]
        result[x] = path[tail + (-tail) % period]
    return result


def inverse_table(mapping):
    bags = {x: set() for x in mapping}
    for x, y in mapping.items():
        bags[y].add(x)
    return bags


def tree(q, letters, inward, h):
    adjacency = [[] for _ in letters[0]]
    for a, col in enumerate(letters):
        for x, y in enumerate(col):
            u, v = (y, x) if inward else (x, y)
            adjacency[u].append((v, a))
    parent, paths, queue = {}, {q: ()}, deque([q])
    while queue:
        x = queue.popleft()
        for y, a in adjacency[x]:
            if y in paths:
                continue
            parent[y] = x
            paths[y] = ((a,) + paths[x] if inward else paths[x] + (a,))
            queue.append(y)
    assert len(paths) == len(adjacency)
    counts = Counter(len(w) % h for w in paths.values())
    residue = min(range(h), key=lambda i: counts[i])
    marked = {x for x, w in paths.items() if len(w) % h == residue} | {q}
    parts = {}
    for x, w in paths.items():
        z = x
        while z not in marked:
            z = parent[z]
        short = w[:len(w) - len(paths[z])] if inward else w[len(paths[z]):]
        assert len(short) <= h
        assert w == (short + paths[z] if inward else paths[z] + short)
        parts[x] = (z, short)
    return paths, marked, parts


class Blocks:
    """Union by size, with active labels independent of forest roots."""
    def __init__(self, projection):
        self.parent = list(range(len(projection)))
        self.size = [1] * len(projection)
        self.label = self.parent.copy()
        for x, y in enumerate(projection):
            if x != y:
                self.merge(x, y)

    def find(self, x):
        while self.parent[x] != x:
            self.parent[x] = self.parent[self.parent[x]]
            x = self.parent[x]
        return x

    def project(self, x):
        return self.label[self.find(x)]

    def merge(self, x, y):
        i, j = self.find(x), self.find(y)
        assert i != j and self.label[i] == x and self.label[j] == y
        if self.size[i] < self.size[j]:
            i, j = j, i
        self.parent[j] = i
        self.size[i] += self.size[j]
        self.label[i] = y


class Test:
    def __init__(self, raw, states, blocks):
        self.raw = raw
        self.bags = inverse_table({x: blocks.project(raw[x]) for x in states})
        self.empty = {y for y, bag in self.bags.items() if not bag}

    def commit(self, removed, power, blocks):
        for x in removed:
            y = blocks.project(self.raw[x])
            self.bags[y].remove(x)
            if not self.bags[y]:
                self.empty.add(y)
        for x in removed:
            y = power[x]
            self.empty.discard(x)
            self.bags[y].update(self.bags.pop(x))
            if self.bags[y]:
                self.empty.discard(y)


def peel(states, forward, load_bag, candidates):
    """Compute an idempotent power by lazily pulling mutable incoming bags."""
    cache = {}

    def bag(y):
        if y not in cache:
            cache[y] = set(load_bag(y))
        return cache[y]

    holes = {y for y in candidates if not bag(y)}
    queue, order = deque(sorted(holes)), []
    while queue:
        x = queue.popleft()
        order.append(x)
        y = forward(x)
        bag(y).remove(x)
        if not bag(y):
            queue.append(y)
    transient = set(order)
    assert len(transient) == len(order)
    # As in the proof, cache predecessor walks separately by entry point.
    depth, entry, walks = {}, {}, {}
    power = {y: y for y in states - transient}
    for x in reversed(order):
        y = forward(x)
        d, c = depth.get(y, 0) + 1, entry.get(y, y)
        depth[x], entry[x] = d, c
        walk = walks.setdefault(c, [c])
        while len(walk) <= d:
            incoming = bag(walk[-1])
            assert len(incoming) == 1
            walk.append(next(iter(incoming)))
        power[x] = walk[d]
    assert sum(len(w) - 1 for w in walks.values()) <= len(order)
    return power, holes, transient, len(cache)


class Epoch:
    def __init__(self, states, proj, letters, paths, parts, short, counts):
        self.initial = states.copy()
        self.parts, self.short = parts, short
        self.suffix, self.order, self.interval, self.sources = {}, {}, {}, {}
        self.support, self.holes = {}, {}
        n = len(proj)
        for u in {u for z, u in parts.values()}:
            lists = [[] for _ in range(n)]
            for x in states:
                lists[short[u][x]].append(x)
            self.sources[u] = lists
        for z in {z for z, u in parts.values()}:
            column = [proj[apply_word(p, paths[z], letters)] for p in range(n)]
            self.suffix[z] = column
            buckets = {y: [] for y in states}
            for p, y in enumerate(column):
                buckets[y].append(p)
            order, intervals = [], {}
            for y, bucket in buckets.items():
                intervals[y] = (len(order), len(order) + len(bucket))
                order.extend(bucket)
            self.order[z], self.interval[z] = order, intervals
        for t, (z, u) in parts.items():
            # Unpacked version of one row of the batched transpose.
            hits = [bool(self.sources[u][p]) for p in self.order[z]]
            self.support[t] = hits
            self.holes[t] = {y for y, (lo, hi) in self.interval[z].items()
                             if not any(hits[lo:hi])}
            actual = {x: proj[apply_word(x, paths[t], letters)] for x in states}
            assert all(self.forward(t, x) == y for x, y in actual.items())
            for y, bag in inverse_table(actual).items():
                assert self.inverse(t, y) == bag
                assert (y in self.holes[t]) == (not bag)
                counts['epoch_inverse_bins'] += 1
        counts['epochs'] += 1

    def forward(self, t, x):
        z, u = self.parts[t]
        return self.suffix[z][self.short[u][x]]

    def inverse(self, t, y):
        z, u = self.parts[t]
        lo, hi = self.interval[z][y]
        result = set()
        for i in range(lo, hi):
            if self.support[t][i]:
                p = self.order[z][i]
                result.update(self.sources[u][p])
        return result


def correct_and_peel(epoch, t, f, tail, states, blocks, path, letters, counts):
    deleted = epoch.initial - states
    affected = deleted | tail
    proj = {z: blocks.project(z) for z in deleted}
    joined = {y: [] for y in states}
    for z in deleted:
        joined[proj[z]].append(z)

    def base(x):
        return epoch.forward(t, x)

    def forward(x):
        y = base(f[x])
        return proj.get(y, y)

    extra = {y: set() for y in states}
    for x in tail:
        extra[forward(x)].add(x)
    candidates = (epoch.holes[t] | {base(x) for x in affected}) & states
    direct = {x: blocks.project(apply_word(f[x], path, letters)) for x in states}
    reference = inverse_table(direct)
    assert all(forward(x) == direct[x] for x in states)
    old_seen = set()

    def load_bag(y):
        old = epoch.inverse(t, y)
        for z in joined[y]:
            old.update(epoch.inverse(t, z))
        assert not (old_seen & old)
        old_seen.update(old)
        result = (old - affected) | extra[y]
        assert result == reference[y]
        return result

    k, holes, removed, requests = peel(states, forward, load_bag, candidates)
    assert holes == {y for y in states if not reference[y]}
    assert k == direct_power(direct)
    assert removed == states - set(k.values())
    a = len(removed)
    assert len(tail) <= a
    # Section 5.5. The old table has rank at least that of the new projection.
    assert len(epoch.holes[t]) <= len(deleted) + a
    assert requests <= len(candidates) + 2 * a
    assert len(old_seen) <= requests + len(affected) + a
    counts['lazy_incoming_bags'] += requests
    counts['corrections_with_epoch_deletions'] += bool(deleted)
    counts['extra_deletions_beyond_F'] += a - len(tail)
    counts['restored_old_holes'] += len((epoch.holes[t] & states) - holes)
    counts['new_holes'] += len(holes - epoch.holes[t])
    counts['nonempty_deleted_target_redirects'] += sum(
        bool(epoch.inverse(t, z) - affected) for z in deleted)
    return k, removed


def run_one(letters, initial, q, h, threshold, rng, counts):
    n = len(initial)
    states, proj = set(initial), initial.copy()
    blocks = Blocks(proj)
    paths, marks, parts = tree(q, letters, True, h)
    out, out_marks, out_parts = tree(q, letters, False, h)
    short = {(): list(range(n))}
    frontier = [()]
    for _ in range(h):
        layer = []
        for u in frontier:
            for a, col in enumerate(letters):
                v = u + (a,)
                short[v] = [col[x] for x in short[u]]
                layer.append(v)
        frontier = layer
    words = dict(short)
    for d in sorted(marks):
        z, u = out_parts[d]
        assert z in out_marks
        words[out[d]] = [short[u][apply_word(x, out[z], letters)] for x in range(n)]
    tests = [Test(raw, states, blocks) for raw in words.values()]
    epoch = None
    while True:
        assert q in states and set(proj) == states
        assert all(proj[x] == x for x in states)
        assert all(proj[initial[x]] == proj[x] == blocks.project(x) for x in range(n))
        singular = []
        for test in tests:
            actual = {x: proj[test.raw[x]] for x in states}
            assert test.bags == inverse_table(actual)
            assert test.empty == states - set(actual.values())
            if test.empty:
                singular.append(test)
        if not singular:
            break
        if epoch is None or len(epoch.initial - states) >= threshold:
            epoch = Epoch(states, proj, letters, paths, parts, short, counts)
        # Prefer a root-moving example some of the time to stress J.
        if rng.random() < 0.7:
            rng.shuffle(singular)
            test = next((g for g in singular if q in g.empty), singular[0])
        else:
            test = rng.choice(singular)

        def forward(x):
            return blocks.project(test.raw[x])

        f, holes, tail, _ = peel(states, forward, test.bags.__getitem__, test.empty)
        assert holes == test.empty and tail
        assert f == direct_power({x: proj[test.raw[x]] for x in states})
        t = f[q]
        if t != q:
            counts['nontrivial_returns'] += 1
            counts['returns_across_checkpoints'] += parts[t][0] != q
            counts['returns_with_both_segments'] += parts[t][0] != q and bool(parts[t][1])
            k, removed = correct_and_peel(
                epoch, t, f, tail, states, blocks, paths[t], letters, counts)
        else:
            counts['root_already_fixed'] += 1
            k, removed = f, tail
        assert k[q] == q and q not in removed
        assert all(k[k[x]] == k[x] for x in states)
        for test in tests:
            test.commit(removed, k, blocks)
        for x in removed:
            blocks.merge(x, k[x])
        states -= removed
        proj = [k[x] for x in proj]
        counts['contractions'] += 1

    orbit, queue = {q}, deque([q])
    while queue:
        x = queue.popleft()
        for test in tests:
            y = proj[test.raw[x]]
            if y not in orbit:
                orbit.add(y)
                queue.append(y)
    assert orbit == states
    counts['final_nontrivial_orbits'] += len(states) > 1
    counts['cases'] += 1


def random_case(rng, index):
    n = rng.randrange(7, 53)
    order = list(range(n))
    rng.shuffle(order)
    cycle = [None] * n
    for i, x in enumerate(order):
        cycle[x] = order[(i + 1) % n]
    letters = [cycle]
    mode = index % 7
    for _ in range(1 + (index % 7 == 0)):
        col = list(range(n))
        if mode == 0:
            rng.shuffle(col)
        elif mode == 1:
            col = [rng.randrange(n) for _ in range(n)]
        elif mode == 2:
            rng.shuffle(col)
            col[0] = col[1]
        elif mode == 3:
            # A local idempotent gives long tree paths and small rank losses.
            x = rng.randrange(n)
            col[x] = cycle[x]
        elif mode == 4:
            # Long cycle plus a defect-one transposition perturbation.
            i, j, p = rng.sample(range(n), 3)
            col[i], col[j], col[p] = j, i, i
        else:
            # At even n this preserves the two classes of positions mod 2.
            x = rng.randrange(n)
            col[x] = cycle[cycle[x]]
        letters.append(col)
    if mode == 6:
        # Balanced random digraphs need no transitive letter. With indegree
        # equal to outdegree everywhere, reachability from one state suffices
        # for strong connectivity.
        edges = list(range(n)) * 2
        while True:
            rng.shuffle(edges)
            letters = [edges[:n], edges[n:]]
            seen, queue = {0}, deque([0])
            while queue:
                x = queue.popleft()
                for col in letters:
                    y = col[x]
                    if y not in seen:
                        seen.add(y)
                        queue.append(y)
            if len(seen) == n:
                break
    initial = list(range(n))
    if index % 4 == 1:
        word = tuple(rng.randrange(len(letters)) for _ in range(rng.randrange(1, 6)))
        power = direct_power({x: apply_word(x, word, letters) for x in range(n)})
        initial = [power[x] for x in range(n)]
    q = rng.choice(sorted(set(initial)))
    h = rng.randrange(2, 5)
    threshold = max(1, n // rng.choice([2, 3, 5, 9]))
    return letters, initial, q, h, threshold


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--seed', type=int, default=20261229)
    parser.add_argument('--cases', type=int, default=400)
    args = parser.parse_args()
    if not __debug__:
        parser.error('assertions must be enabled')
    rng, counts = Random(args.seed), Counter()
    for i in range(args.cases):
        case = random_case(rng, i)
        counts['cases_without_permutation_letters'] += all(
            len(set(col)) < len(col) for col in case[0])
        counts['proper_initial_retractions'] += len(set(case[1])) < len(case[1])
        try:
            run_one(*case, rng, counts)
        except Exception:
            print('failure at zero-based case', i, 'seed', args.seed, 'input', case)
            raise
    print('All checks passed for seed', args.seed)
    for name, count in sorted(counts.items()):
        print(f'{name} = {count}')


if __name__ == '__main__':
    main()
