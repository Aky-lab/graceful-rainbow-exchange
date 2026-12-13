"""Direct rank, exchange and witness checks for paper.tex."""
from collections import Counter, deque
from itertools import combinations
from math import ceil, log2
from random import Random


def edge(x, y):
    assert x != y
    return (x, y) if x < y else (y, x)


def length(e):
    return e[1]-e[0]


class Partition:
    def __init__(self, n):
        self.p = list(range(n))
        self.rank = 0

    def root(self, x):
        while self.p[x] != x:
            self.p[x] = self.p[self.p[x]]
            x = self.p[x]
        return x

    def join(self, x, y):
        a, b = self.root(x), self.root(y)
        if a != b:
            self.p[b] = a
            self.rank += 1
            return True
        return False


def check(n, forest, holes=()):
    ds = set()
    comp = Partition(n)
    for x, y in forest:
        assert 0 <= x < y < n and x not in holes and y not in holes
        assert y-x not in ds and comp.join(x, y)
        ds.add(y-x)
    return ds


def rank_tests(bound):
    count = 0
    for n in range(2, bound+1):
        for b in range(min(n-1, 3)+1):
            for holes in combinations(range(1, n), b):
                edges = {d: [(x, x+d) for x in range(n-d)
                             if x not in holes and x+d not in holes]
                         for d in range(1, n)}
                for bits in range(1, 1 << (n-1)):
                    A = [d for d in edges if bits >> (d-1) & 1]
                    a, d = len(A), min(A)
                    comp = Partition(n)
                    for c in A:
                        for e in edges[c]:
                            comp.join(*e)
                    r = comp.rank
                    assert r >= n-d-2*b
                    if 2*d >= n:
                        assert r >= n-d+a-2*b-1
                    else:
                        assert 2*r >= n+a-5*b-2
                    if r < n-b-1:
                        assert 2*a <= n-1+4*b
                    count += 1
    print("rank tests", count)


def augment(n, F, X, D, pins):
    """Breadth first search in the original forest. Return a shortest repair."""
    old = {length(e): e for e in F}
    assert set(old) <= D and pins <= F
    parent = {d: None for d in D-set(old)}
    prev = {v: None for v in range(n) if v not in X}
    adj = {v: [] for v in prev}
    for x, y in F:
        adj[x].append(y)
        adj[y].append(x)
    depth, comp = {}, {}
    for start in prev:
        if start in depth:
            continue
        stack = [start]
        depth[start] = 0
        while stack:
            u = stack.pop()
            comp[u] = start
            for v in adj[u]:
                if v not in depth:
                    depth[v] = depth[u]+1
                    prev[v] = u
                    stack.append(v)
    # Contract an edge once its color has been reached (or is pinned).
    # Climbing a path in the contracted forest scans exactly its fresh edges.
    skip = {i: i for i in prev}

    def top(i):
        while i != skip[i]:
            skip[i] = skip[skip[i]]
            i = skip[i]
        return i

    queue = deque(parent)
    while queue:
        d = queue.popleft()
        for x in range(n-d):
            y = x+d
            if x in X or y in X:
                continue
            if comp[x] != comp[y]:
                G = F | {(x, y)}
                q = 0
                while parent[d] is not None:
                    G.remove(old[d])
                    d, pair = parent[d]
                    G.add(pair)
                    q += 1
                assert len(F-G) == q and pins <= G
                assert check(n, G, X) == set(old) | {d}
                return G, q
            v, w = top(y), top(x)
            while v != w:
                if depth[v] < depth[w]:
                    v, w = w, v
                u = prev[v]
                c = abs(u-v)
                if c not in parent and old[c] not in pins:
                    parent[c] = (d, (x, y))
                    queue.append(c)
                skip[v] = top(u)
                v = skip[v]
    raise AssertionError("no augmenting path")


def lower_example(n, k):
    assert n >= 40*k
    w = [i//2 if i%2 == 0 else n-1-i//2 for i in range(n)]
    # Original Walecki edge j is gone for j < k.
    E = {j: (j, j+1) for j in range(k, n-1)}
    cuts = list(range(3*k+5, n-6*k, 6))
    skipped = {j+1 for j in cuts}
    assert len(cuts) >= k
    for i, j in enumerate(cuts):
        leaf = i if i < k else cuts[i-k]+1
        Y = 2*j+1-leaf
        extra = int(Y in skipped)
        assert Y+2*extra not in skipped
        E[j+extra] = (leaf, Y+2*extra)
        E[j+1-extra] = (j-2, j+5-2*extra)
    F = {j: edge(w[x], w[y]) for j, (x, y) in E.items()}
    assert all(n-1-length(e) == j for j, e in F.items())
    assert check(n, set(F.values())) == set(range(1, n-k))
    assert set(w) == set(range(n))
    assert set(range(n))-{v for e in F.values() for v in e} == {w[j+1] for j in cuts[-k:]}
    # Independently check the spans by scanning all candidate endpoint indices.
    comp = Partition(n)
    prev = k-1
    bands = 0
    while 2*prev+24*k <= n-2:
        end = 2*prev+24*k
        for j in range(k if not bands else prev+1, end+1):
            comp.join(*F[j])
        assert all(comp.root(w[i]) == comp.root(w[0]) for i in range(2*prev+2))
        assert comp.rank == end+1-k
        bands += 1
        prev = end
    return set(F.values()), bands


def lower_tests():
    cases = replayed = 0
    for k in (1, 2, 3, 5, 11, 24):
        for n in [40*k+i for i in range(12)] + [k*(1 << r)+1 for r in range(6, 14)]:
            F, bands = lower_example(n, k)
            assert bands >= log2(n/k)-6
            cases += 1
            if n <= 520:
                old = F
                for j in range(k, 0, -1):
                    F, q = augment(n, F, set(), set(range(1, n)), set())
                    assert q <= (n//j).bit_length()-1
                assert len(old-F) >= k*bands
                replayed += 1
    print("lower constructions", cases, "completed", replayed)


def attach(n, H, parents, pins):
    # Old names are the original ranks. New name m+i has parent parents[i].
    b = len(parents)
    m, s = n-b, b+len(pins)
    assert 0 < 54*s <= m and pins <= H
    deg = Counter(x for e in H for x in e)
    assert check(m, H) == set(range(1, m))
    banned = set(parents) | {x for e in pins for x in e}
    taken = {length(e) for e in pins}
    labels = list(range(n))
    X, reserved = set(), set()
    for i, u in enumerate(parents):
        assert u < m+i
        for t in range(m):
            if not m-8*s <= 4*t <= 3*m+8*s or t in X or t in banned or deg[t] > 2:
                continue
            d = abs(t-labels[u])
            if d in taken:
                continue
            X.add(t)
            labels[t], labels[m+i] = m+i, t
            taken.add(d)
            reserved.add(d)
            break
        else:
            raise AssertionError("no rank")
    D = set(range(1, m))-reserved
    F = {e for e in H if X.isdisjoint(e) and length(e) in D}
    touched = H-F
    used = check(m, F, X)
    assert pins <= F and len(D-used) <= 2*b
    assert all(4*(m-d) >= m-8*s for d in D-used)
    rounds = []
    while len(F) < len(D):
        old = F
        F, q = augment(m, F, X, D, pins)
        touched.update((old-F) & H)
        rounds.append(q)
        assert q <= 3
    assert pins.isdisjoint(touched) and len(touched) <= 9*b
    assert all(any(v in e for e in touched) for v in X)
    on_core = F | {edge(labels[m+i], labels[u]) for i, u in enumerate(parents)}
    assert check(m, on_core) == set(range(1, m))
    F.update((0, t) for t in range(m, n))
    inverse = {x: i for i, x in enumerate(labels)}
    out = {edge(inverse[x], inverse[y]) for x, y in F}
    assert pins <= out and len(H-out) <= 9*b
    added = {edge(m+i, v) for i, v in enumerate(parents)}
    full = out | added
    assert all(x < m and y < m for x, y in out)
    assert len(full) == n-1 and len(inverse) == n
    assert check(n, {edge(labels[x], labels[y]) for x, y in full}) == set(range(1, n))
    assert H-out <= touched
    return H-out, rounds, touched, X


def attach_tests():
    rng = Random(92213)
    counts, depths = Counter(), Counter()
    for m in [54, 55, 90, 91, 137, 180, 277, 540, 1000]:
        for b in range(1, min(m//54, 6)+1):
            n = m+b
            for kind in range(3):
                w = [i//2 if i%2 == 0 else m-1-i//2 for i in range(m)]
                if kind == 0:
                    H = {edge(x, y) for x, y in zip(w, w[1:])}
                if kind == 1:
                    H = {(0, y) for y in range(1, m)}
                if kind == 2:
                    # Each new maximum can go next to zero. Complement at will.
                    G = []
                    for i in range(1, m):
                        G.append((0, i))
                        if rng.randrange(2):
                            G = [(i-y, i-x) for x, y in G]
                    H = set(G)
                for case in range(8):
                    parents = [rng.randrange(m+i) for i in range(b)]
                    if case == 0:
                        parents = list(range(m-1, n-1))
                    if case == 1:
                        parents = [m//2]*b
                    pins = set(rng.sample(sorted(H), m//54-b if case%2 else 0))
                    lost, q, _, _ = attach(n, H, parents, pins)
                    counts[len(lost)] += 1
                    depths.update(q)
    m = 8100
    w = [i//2 if i%2 == 0 else m-1-i//2 for i in range(m)]
    H = {edge(x, y) for x, y in zip(w, w[1:])}
    for b in (1, 2, 4):
        pins, moved = set(), set()
        r = 1+(m//54-b)//(9*b)
        for _ in range(r):
            _, _, touched, X = attach(m+b, H, list(range(m-1, m+b-1)), pins)
            assert not (pins & touched or moved & X)
            pins.update(touched)
            moved.update(X)
        print("disjoint runs", b, r, len(pins), len(moved))
    print("prescribed extensions", sum(counts.values()), "lost", dict(counts), "depths", dict(depths))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions for verification.")
    rank_tests(11)
    lower_tests()
    attach_tests()
