"""Exact upper bound by reflection at two columns. No external dependencies."""

from fractions import Fraction as Q
from functools import lru_cache
from math import lcm

if not __debug__:
    raise RuntimeError("enable assertions")
D = 56**2
R = Q(14941, 1000)


def finish(flag, k):
    """Emit 56 times the weight; k=-1 outside vertically missing runs."""
    if k < 0:
        # pending singleton, an ended run or no preceding gap
        return 0, (56, 28, 14, 119, 56, 56)[flag]
    if flag == 0:
        return 1 + k, 56
    # continuation requires 00,11 alternating
    if flag == 2 or k == 1 or (k == 0) != (flag in (3, 5)):
        return None
    # first two cancel; thereafter 4/7 or 7/4
    return 4 + k // 2, 56 if flag <= 3 else (32 if k == 0 else 98)


def graph(n=12):
    assert n >= 4 and n % 2 == 0
    mask = (1 << n) - 1
    seams = (1, 1 << (n // 2))
    both = sum(seams)

    def rot(x):
        return ((x << 1) & mask) | (x >> (n - 1))

    def back(x):
        return (x >> 1) | ((x & 1) << (n - 1))

    def halo(x):
        return x | rot(x) | back(x)

    @lru_cache(None)
    def independent(s):
        if s == 0:
            return (0,)
        b = s & -s
        return independent(s - b) + tuple(b | t for t in independent(s & ~halo(b)))

    # Candidates requiring a check against the previous and next rows.
    need = {x: ((mask ^ halo(x)) | both) & ~x for x in independent(mask)}
    states = [
        (x, u | z, 0, 0)
        for x in need
        for u in independent(need[x] & ~both)
        for z in (0, *seams, both)
        if z & ~need[x] == 0
    ]
    ix = {s: i for i, s in enumerate(states)}
    adj = []
    i = 0
    while i < len(states):
        x, u, h, l = states[i]
        i += 1
        a = []
        r = u & ~both
        for w in independent(mask & ~(x | halo(r))):
            y = w | r
            v = need[y] & ~x
            if (v & ~both) & rot(v & ~both):
                continue
            flags = []
            weight = 1
            for bit, flag in zip(seams, (h, l)):
                k = (
                    int(bool(rot(x) & bit)) + int(bool(back(x) & bit))
                    if u & bit & ~y
                    else -1
                )
                step = finish(flag, k)
                if step is None:
                    break
                f, c = step
                flags.append(f)
                weight *= c
            else:
                s = (y, v, *flags)
                if s not in ix:
                    ix[s] = len(states)
                    states.append(s)
                a.append((ix[s], weight))
        adj.append(a)
    return states, adj


def compare(r, tau4):
    # Clear log denominators: H=(2-6r)log5/4 + (5r-1)log(1/tau4)/8.
    a, b = (2 - 6 * r) / 4, (5 * r - 1) / 8
    scale = lcm(a.denominator, b.denominator, 12)
    assert 5 ** int(scale * a) > tau4 ** int(scale * b) * R ** (scale // 12)
    print("strict comparison", r, "fourth power cap", tau4, "scale", scale)


def main():
    states, adj = graph()
    n, e = len(adj), sum(map(len, adj))
    print("states", n, "arcs", e, "scale", D)
    assert (n, e) == (16288, 230051)
    f = [1] * n

    def apply(v):
        return [sum(c * v[j] for j, c in a) for a in adj]

    for _ in range(24):
        f = apply(f)
    g = apply(f)
    assert max(f) > 0
    assert all(1000 * y <= 14941 * D * x for x, y in zip(f, g))
    print("zero rows of power 24", f.count(0))
    print(
        "maximum ratio times 10^8, rounded up",
        max(-(-(10**8) * y // (D * x)) for x, y in zip(f, g) if x),
    )
    assert 14941 * 20 < 317 * 1000
    # The extra negative eigenvalue used by Qian: two-function test.
    d = Q(3, 20)
    det = (Q(1, 2) + d) * (Q(1, 20) + d / 7) - (Q(5, 28) + d / 4) ** 2
    assert det < 0
    print("negative eigenvalue test determinant", det)
    compare(Q(302, 1000), Q(2, 21))
    compare(Q(121, 400), Q(2, 21) - d**4)
    assert 14941**10000 < 1000**10000 * 2**39013
    print("entropy per site below 0.32511 bits")


if __name__ == "__main__":
    main()
