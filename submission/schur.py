"""Check the eliminated contribution in (11) with all binary pairs in K^2."""
from itertools import product

K = range(4)
star = range(1, 4)


def mul(a, b):
    p = (a if b & 1 else 0) ^ (a << 1 if b & 2 else 0)
    return p ^ (7 if p & 4 else 0)


def bar(a):
    return mul(a, a)


def tr(a):
    return a ^ bar(a)


def scale(a, v):
    return tuple(mul(a, u) for u in v)


def plus(x, y):
    return tuple(a ^ b for a, b in zip(x, y))


def det(x, y):
    return mul(x[0], y[1]) ^ mul(x[1], y[0])


def eliminated(t, p, q, a, b):
    u = plus(scale(t, p), scale(bar(t), a))
    v = plus(scale(t, q), scale(bar(t), b))
    return tr(mul(bar(t), det(u, v)))


if __name__ == "__main__":
    vectors = list(product(K, repeat=2))
    tested = failures = 0
    for p, q, a, b in product(vectors, repeat=4):
        vals = [eliminated(t, p, q, a, b) for t in star]
        assert sum(vals) % 2 == tr(det(a, b))
        if a == (0, 0) or b == (0, 0) or a == b:
            assert sum(vals) <= 2
            tested += 1
        elif sum(vals) == 3:
            failures += 1
    print("rank at most one", tested, "full-rank triples all nonzero", failures)
    assert failures
    for c, h in product(star, K):
        k = mul(bar(c), bar(mul(c, h)))
        assert mul(c, k) == bar(mul(c, h))
        vals = {mul(u, h) ^ bar(mul(u, k)) for u in K}
        assert len(vals) <= 2
    print("checked all scalar Hermitian relations")
