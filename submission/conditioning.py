"""Check the two different conditionings and the isotropic cuts in Sections 2-3."""
from pencils import apply, omega, rank, sample


def independent(space):
    basis = []
    for x in space:
        if rank(basis + [x]) > len(basis):
            basis.append(x)
    assert len(space) == 2 ** len(basis)
    return basis


def compress(rows):
    n = len(rows[0])
    size = 2**n
    all_x = range(size)
    f = [apply(rows[x], omega(x)) for x in all_x]
    axes = [1 << i for i in range(n)]
    polar = [[f[u ^ v] ^ f[u] ^ f[v] for v in axes] for u in axes]
    matrices = [
        [sum(((z >> j) & 1) << i for i, z in enumerate(row)) for row in polar]
        for j in range(n)
    ]
    family = [[0] * n]
    for mat in matrices:
        family += [[a ^ b for a, b in zip(r, mat)] for r in family]
    a = [rank(r) for r in family]
    ones = sum(size >> r for r in a)
    count = f.count(0)
    assert ones >= count**2

    # Compute the denominator instead by the other pair relation.
    via_B = 0
    weighted = []
    for v in all_x:
        b = rank([f[x ^ v] ^ f[x] ^ f[v] for x in axes])
        Y = [y for y in all_x if not apply(family[y], v)]
        via_B += size >> b
        assert len(Y) == size >> b
        weighted.append((3 * b + 2 * sum(a[y] for y in Y) / len(Y), b, Y))
    assert via_B == ones
    # Prioritize the proof objective; also test other Y's independently.
    _, b, Y = min(weighted)
    cost = 3 * b * len(Y) + 2 * sum(a[y] for y in Y)
    assert 2**cost * ones ** (5 * len(Y)) <= size ** (10 * len(Y))

    def restrict(y, basis):
        return rank([sum(((apply(family[y], x) & z).bit_count() % 2) << i
                         for i, z in enumerate(basis)) for x in basis])

    steps = 0
    for group in (Y, all_x):
        space = list(all_x)
        basis = axes
        ranks = {y: a[y] for y in group}
        while max(ranks.values()):
            p = max(group, key=ranks.get)
            s = ranks[p]
            space = [x for x in space
                     if all((apply(family[p], x) & z).bit_count() % 2 == 0 for z in basis)]
            assert all(omega(x) in space for x in space)
            old = len(basis)
            basis = independent(space)
            assert old == s + len(basis)
            new = {y: restrict(y, basis) for y in group}
            for y in group:
                assert ranks[y] + ranks[y ^ p] >= 2 * new[y] + s
            ranks = new
            steps += 1
        assert all((f[x] & y).bit_count() % 2 == 0 for x in space for y in group)
        c = n - len(basis)
        assert c * len(group) <= 2 * sum(a[y] for y in group)
        if group is Y:
            assert 2 ** (c + 3 * b) * count**10 <= size**10
    return steps


if __name__ == "__main__":
    for m, reps in ((3, 8), (4, 3)):
        total = 0
        for _ in range(reps):
            for kind in ("pure", "hermitian", "free", "diagonal"):
                total += compress(sample(m, kind))
        print("m", m, "tensors", reps * 4, "rank cuts (two groups)", total)
