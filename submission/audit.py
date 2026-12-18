"""Alternate edge generation and small torus column/row cross-checks."""

from collections import Counter
from fractions import Fraction as Q
from itertools import product
from pathlib import Path
import runpy

verify = runpy.run_path(str(Path(__file__).with_name("verify.py")))


def masks(n):
    return [
        x for x in range(1 << n) if not x & (x << 1) and not (x % 2 and x >> (n - 1))
    ]


def alternate():
    # Enumerate all disjoint ordered row pairs. Use literal word extensions
    # and telescoping quotients rather than the weight lookup table.
    n = 12
    rows = masks(n)
    miss = {
        x: sum(
            1 << i
            for i in range(n)
            if not (x >> i) & 1
            and (i % 6 == 0 or all(not (x >> ((i + d) % n)) & 1 for d in (-1, 1)))
        )
        for x in rows
    }
    ix = {x: [y for y in rows if x & y == 0] for x in rows}
    states, adj = verify["graph"]()
    where = {s: i for i, s in enumerate(states)}
    assert len(where) == len(states)
    words = [(), (0,), (1,), (2,), (2, 0), (0, 2)]

    def cost(seq):
        if not seq:
            return Q(1)
        if len(seq) == 1:
            return (Q(1, 2), Q(1, 4), Q(17, 8))[seq[0]]
        if 1 in seq or any(a == b for a, b in zip(seq, seq[1:])):
            return Q(0)
        return Q(4, 7) ** (len(seq) - sum(seq))

    def extend(f, k):
        w = words[f]
        if k == 3:
            return 0, cost(w) if len(w) == 1 else Q(1)
        u = w + (k,)
        if len(u) == 1:
            return words.index(u), Q(1)
        if not cost(u):
            return None
        return words.index(u[-2:]), cost(u) / (cost(w) if len(w) == 2 else Q(1))

    steps = {(f, k): extend(f, k) for f in range(6) for k in range(4)}
    cache = {}
    for i, (x, r, h, j) in enumerate(states):
        if (x, r) not in cache:
            candidates = []
            for y in ix[x]:
                missing = r & ~y
                if missing & ~65:
                    continue
                v = miss[y] & ~x
                z = v & ~65
                if z & (z << 1):
                    continue
                a, b = [
                    (
                        sum((x >> ((c + d) % n)) & 1 for d in (-1, 1))
                        if missing >> c & 1
                        else 3
                    )
                    for c in (0, 6)
                ]
                candidates.append((y, v, a, b))
            cache[x, r] = candidates
        out = []
        for y, v, a, b in cache[x, r]:
            l = steps[h, a]
            m = steps[j, b]
            if l and m:
                q = 3136 * l[1] * m[1]
                assert q.denominator == 1
                out.append((where[y, v, l[0], m[0]], int(q)))
        assert sorted(out) == sorted(adj[i])
    print("alternate transfers matched", len(states), sum(map(len, adj)))


def trace(mats):
    total = 0
    for start in range(len(mats[0])):
        d = {start: 1}
        for mat in mats:
            f = Counter()
            for i, t in d.items():
                for j, w in mat[i]:
                    f[j] += w * t
            d = f
        total += d.get(start, 0)
    return total


def column(height, width):
    rows = masks(height)
    ix = {(a, b): 0 for a in rows for b in rows if not a & b}
    ix = {s: i for i, s in enumerate(ix)}
    plain = []
    special = []
    for a, b in ix:
        m = [
            not any(b >> ((i + d) % height) & 1 for d in (-1, 0, 1))
            for i in range(height)
        ]
        plain.append([])
        special.append([])
        for c in rows:
            if c & b:
                continue
            j = ix[b, c]
            if all(not t or (a | c) >> i & 1 for i, t in enumerate(m)):
                plain[-1].append((j, 1))
            w = Q(1)
            for i, t in enumerate(m):
                if not t:
                    continue
                x, y = a >> i & 1, c >> i & 1
                before = m[i - 1]
                after = m[(i + 1) % height]
                if before or after:
                    if x != y or (before and x == (a >> ((i - 1) % height) & 1)):
                        w = 0
                        break
                    w *= Q(7, 4) if x else Q(4, 7)
                else:
                    w *= (Q(1, 2), Q(1, 4), Q(17, 8))[x + y]
            if w:
                special[-1].append((j, w))
    return trace(([special] + [plain] * (width // 2 - 1)) * 2)


def small():
    for n, L in [(4, 4), (4, 6), (6, 4), (6, 6)]:
        _, edges = verify["graph"](n)
        result = Q(trace([edges] * L), 3136**L)
        assert result == column(L, n)
        print("matching seam trace", n, L, result)
        for old, new in ((119, 118), (32, 31), (98, 97)):
            fun = verify["graph"]
            base = fun.__globals__["finish"]

            def broken(f, k):
                pair = base(f, k)
                if pair and pair[1] == old:
                    return pair[0], new
                return pair

            fun.__globals__["finish"] = broken
            try:
                _, bad = fun(n)
            finally:
                fun.__globals__["finish"] = base
            if old == 119 or L == 6:
                assert Q(trace([bad] * L), 3136**L) != result
    print("damaged seam weights detected")


if __name__ == "__main__":
    alternate()
    small()
