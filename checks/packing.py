"""Checks of grouped Beneš routing and tensor coding using direct transposes."""
from collections import Counter
from itertools import permutations, product
from random import Random


def inverse(p):
    inv = [-1] * len(p)
    for i, v in enumerate(p):
        inv[v] = i
    assert min(inv) >= 0
    return inv


def benes(p):
    """Route input position i to output position p[i], with bit 0 first."""
    n = len(p)
    if n == 2:
        return [list(p)]
    h = n // 2
    pinv = inverse(p)
    colors = [-1] * n
    for x in range(n):
        if colors[x] >= 0:
            continue
        colors[x] = 0
        queue = [x]
        for i in queue:
            # Alternate colors across an input pair and across an output pair.
            for k in (i ^ 1, pinv[p[i] ^ 1]):
                if colors[k] < 0:
                    colors[k] = 1 - colors[i]
                    queue.append(k)
                assert colors[k] != colors[i]
    ins = [(i & ~1) | colors[i] for i in range(n)]
    outs = [(i & ~1) | colors[pinv[i]] for i in range(n)]
    inner = [[-1] * h for _ in range(2)]
    for x, y in enumerate(p):
        inner[colors[x]][x // 2] = y // 2
    layers = zip(*(benes(pi) for pi in inner))
    middle = [[2 * pair[i % 2][i // 2] + (i % 2) for i in range(n)] for pair in layers]
    return [ins] + middle + [outs]


def layouts(p, b, stats):
    stages = benes(p)
    N = len(p)
    d = N.bit_length() - 1
    W = 1 << b
    assert 2**d == N and d > 2 * b
    groups = [list(range(i, min(i + b, d))) for i in range(0, d, b)]
    slots = groups + groups[-2::-1]
    sizes = [len(g) for g in slots]
    mid = len(groups) - 1
    sizes[mid] = 2 * sizes[mid] - 1
    slots[mid] = slots[mid] + list(range(b - len(slots[mid])))
    if d % b:
        stats['borrowed layouts'] += 1

    # Position labels travel with data. Encode group indices low bit first.
    layout = {i: list(range(i, i + W)) for i in range(0, N, W)}
    j, prev = 0, None

    def offsets(G):
        return [sum(1 << z for u, z in enumerate(G) if (i >> u) & 1) for i in range(W)]

    for g, s in zip(slots, sizes):
        ix = offsets(g)
        mask = sum(1 << z for z in g)
        if prev is not None:
            assert not set(g) & set(prev)
            old = offsets(prev)
            combined = mask | sum(1 << z for z in prev)
            new = {}
            for fixed in range(N):
                if fixed & combined:
                    continue
                rows = [layout[fixed | v] for v in ix]
                for v, col in zip(old, zip(*rows)):
                    new[fixed | v] = list(col)
                stats['square transposes'] += 1
            layout = new
        for fixed in layout:
            perm = []
            for v in ix:
                x = fixed | v
                for layer in stages[j:j + s]:
                    x = layer[x]
                assert x & ~mask == fixed
                perm.append(ix.index(x & mask))
            layout[fixed] = [layout[fixed][u] for u in inverse(perm)]
        j += s
        prev = g
    assert j == len(stages)
    assert [t for i in sorted(layout) for t in layout[i]] == inverse(p)
    stats['routed'] += 1


def mul(a, b):
    """Polynomial multiplication modulo t^5 + t^2 + 1 in characteristic two."""
    p = 0
    for j in range(5):
        if b & (1 << j):
            p ^= a << j
    for j in range(8, 4, -1):
        if (p >> j) & 1:
            p ^= 0b100101 << (j - 5)
    return p


def tensor(rng, stats):
    # A concrete [8,2] code using affine polynomials evaluated at eight points.
    table = [[mul(i, j) for j in range(32)] for i in range(8)]

    def enc(x, y):
        return [x ^ line[y] for line in table]

    weights = (sum(t != 0 for t in enc(i, j))
               for i, j in product(range(32), repeat=2) if i | j)
    assert min(weights) == 7
    for case in range(64):
        src = [rng.randrange(32) if case >= 16 else int(j == case) for j in range(16)]
        v = src[:]
        for axis in range(4):
            stride = 8**axis
            out = [0] * (len(v) * 4)
            for start in range(0, len(v), 2 * stride):
                for i in range(stride):
                    line = enc(v[start + i], v[start + i + stride])
                    base = 4 * start + i
                    out[base:base + stride * 8:stride] = line
            v = out
        assert len(v) == 4096
        assert sum(i != 0 for i in v) >= 7**4
        for _ in range(32):
            z = rng.randrange(len(v))
            # Independent evaluation of the multilinear form.
            val = 0
            for j, x in enumerate(src):
                for a in range(4):
                    if (j >> a) & 1:
                        x = mul(x, (z >> (a * 3)) & 7)
                val ^= x
            assert val == v[z]
            stats['tensor evaluations'] += 1
        stats['tensor messages'] += 1


if __name__ == '__main__':
    rng, stats = Random(152733), Counter()
    for p in permutations(range(8)):
        layouts(p, 1, stats)
    for d, b in ((5, 2), (6, 2), (7, 2), (7, 3), (8, 3), (9, 3), (10, 4)):
        for _ in range(32):
            p = list(range(1 << d))
            rng.shuffle(p)
            layouts(p, b, stats)
    tensor(rng, stats)
    print('Routing and small tensor checks passed', dict(stats))
