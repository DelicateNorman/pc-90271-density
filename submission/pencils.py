"""Exact diagnostics over F2. Coordinate pairs encode a+b*w as a+2*b."""
from functools import lru_cache
from itertools import combinations
from random import Random

rng = Random(90271)
MUL = ((0, 0, 0, 0), (0, 1, 2, 3), (0, 2, 3, 1), (0, 3, 1, 2))
conj = (0, 1, 3, 2)


def omega(x):
    low = 0x55555555
    return ((x & low) << 1) ^ (((x >> 1) & low) * 3)


def bits(x):
    while x:
        yield (x & -x).bit_length() - 1
        x &= x - 1


def rank(rows):
    pivots = {}
    for x in rows:
        while x:
            j = x.bit_length() - 1
            if j not in pivots:
                pivots[j] = x
                break
            x ^= pivots[j]
    return len(pivots)


def apply(rows, v):
    return sum(((r & v).bit_count() & 1) << i for i, r in enumerate(rows))


def sample(m, kind):
    """Generate the full binary tensor on basis triples using (6)."""
    a = m - 1
    sigma = {ijk: rng.randrange(4) for ijk in combinations(range(m), 3)}
    A = {}
    if kind == "six":
        sigma[0, 1, 2] = 1
    elif kind != "pure":
        c = rng.randrange(1, 4)
        for i in range(a):
            for j in range(i + 1, a):
                A[i, j, a] = rng.randrange(4)
            A[i, a, a] = rng.randrange(4)
            A[i, a, i] = MUL[c][rng.randrange(2)] if i else 0
            for j in range(i):
                h = rng.randrange(4)
                A[i, a, j] = MUL[c][h]
                A[j, a, i] = MUL[c][conj[h]]
        if kind == "diagonal":
            A.clear()  # The example in Section 8 has no outer barred terms.
            for i in range(a):
                for j in range(a):
                    A[i, a, j] = int(i == j)
        if kind == "free":
            # Break (9), but retain e_1 in Z.
            for i in range(a):
                for j in range(a):
                    if i or j:
                        A[i, a, j] = rng.randrange(4)

    n = 2 * m
    contractions = [[0] * n for _ in range(n)]
    for p, q, r in combinations(range(n), 3):
        i, j, k = p // 2, q // 2, r // 2
        s, t, u = (1 + (b % 2) for b in (p, q, r))
        value = MUL[sigma.get((i, j, k), 0)][MUL[s][MUL[t][u]]]
        for key, x, y, z in (
            ((i, j, k), s, t, u),
            ((i, k, j), s, u, t),
            ((j, k, i), t, u, s),
        ):
            value ^= MUL[A.get(key, 0)][MUL[MUL[x][y]][conj[z]]]
        if value >= 2:  # trace
            for x, y, z in ((p, q, r), (q, r, p), (r, p, q)):
                contractions[x][y] ^= 1 << z
                contractions[x][z] ^= 1 << y

    rows = [tuple([0] * n)]
    for block in contractions:
        rows += [tuple(x ^ y for x, y in zip(h, block)) for h in rows]
    return rows


def pf(rows, direction, omit):
    """Pfaffian over the polynomial ring, with bit i for T^i."""
    @lru_cache(None)
    def evaluate(mask):
        if not mask:
            return 1
        i = (mask & -mask).bit_length() - 1
        mask ^= 1 << i
        result = 0
        for j in bits(mask & (rows[i] | direction[i])):
            p = evaluate(mask ^ (1 << j))
            if (rows[i] >> j) & 1:
                result ^= p
            if (direction[i] >> j) & 1:
                result ^= p << 1
        return result

    return evaluate(((1 << len(rows)) - 1) ^ (3 << (2 * omit)))


def formal(rows, test):
    n = len(rows[0])
    assert test[1] == 0
    total = good = bad = shifted = 0
    for z in range(0, len(rows), 4):
        if test[z] or test[z ^ 1]:
            continue
        h = pf(rows[z], rows[1], 0)
        if z:
            for j in range(1, n // 2):
                if (z >> (2 * j)) & 3:
                    assert h == pf(rows[z], rows[1], j) << 2
        else:
            assert h in (0, 1 << (n // 2 - 1))
        assert not (h & 3)
        for t, value in enumerate(((h >> 2) & 1, (h >> 2).bit_count() % 2)):
            x = z ^ t
            assert value == (rank(rows[x]) == n - 2)
            good += value
            bad += (value == 0 and x != 0)
            total += 1
        shifted += bool(h & (1 << 2))
    return total, good, bad, shifted


def audit(m, kind):
    rows = sample(m, kind)
    n = 2 * m
    size = 1 << n
    test = [apply(r, omega(x)) for x, r in enumerate(rows)]
    rad = [n - rank(r) for r in rows]
    assert all(not (d & 1) and d >= 2 for d in rad)
    zeros = test.count(0)
    exc = sum(d > 2 and not f for d, f in zip(rad, test))  # includes zero
    if kind == "six":
        assert exc == 1 and zeros == size
        assert exc * size**10 < (4 << m) * zeros**10
        print("six-dimensional control: E+1 =", exc, "RHS =", 4 << m)
        return
    if kind == "diagonal":
        assert 2 * zeros == 4**(m - 1) + (-2)**(m - 1) + 6
    assert exc * size**10 >= (4 << m) * zeros**10
    triples = empty = all_three = one = 0
    if not (m & 1) and kind != "pure":
        for x in range(1, size // 4):
            y = omega(x)
            if x > min(y, x ^ y) or test[x]:
                continue
            count = sum(rad[v] >= 4 for v in (x, y, x ^ y))
            triples += 1
            empty += count == 0
            one += count == 1
            all_three += count == 3
            if kind != "free":
                assert count in (1, 3)
    points = formal(rows, test) if not test[1] else (0, 0, 0, 0)
    return triples, empty, one, all_three, *points


if __name__ == "__main__":
    audit(3, "six")
    print("m kind samples | lines none one three | pencil-points good bad-nonzero nonzero-T2")
    controls = 0
    for m, reps in ((4, 32), (5, 6), (6, 5)):
        for kind in ("pure", "diagonal", "hermitian", "free"):
            count = reps if kind != "pure" else min(reps, 2)
            data = [audit(m, kind) for _ in range(count)]
            results = list(map(sum, zip(*data)))
            controls += results[1]
            print(m, kind, count, "|", *results[:4], "|", *results[4:])
    assert controls
    print("OK; removing the Hermitian restriction permits failure on", controls, "lines.")
