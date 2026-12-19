"""Check the comparison with the cyclic Cayley construction at n=6,7.

Run with Python 3.10 or later:  python3 verify_overlap.py
Keep verify_crb.py in the same folder. No external packages are needed.
The numbering is x_1=a, x_2=b, x_{i+3}=z_i. A polynomial is the set of
its sorted triples, and addition is symmetric difference. Orbit indices
are one-based in lexicographic order of the least triple, as in the
24-variable calculation.
"""
from collections import Counter
from itertools import combinations, product

from verify_crb import cayley, image, operator_ranks, paired, require, triple


def admissible(q):
    """Select at most one element from each opposite pair."""
    for signs in product((-1, 0, 1), repeat=q//2):
        C = {(i*t) % q for i, t in enumerate(signs, 1) if t}
        if len(C) % 2:
            yield C


def orbits(letters, generators):
    remaining = set(combinations(letters, 3))
    while remaining:
        current = {min(remaining)}
        while True:
            larger = set(current)
            for g in generators:
                larger |= g(current)
            if larger == current:
                break
            current = larger
        yield current
        remaining -= current


def span(*directions):
    space = {frozenset()}
    for d in directions:
        space |= {c ^ d for c in space}
    return space


def checked_sets(q):
    """For q=5,11,13 test both expansions and both ranks for every allowed C."""
    for C in admissible(q):
        f = cayley(q, C)
        require(operator_ranks(q, C) == (q, q-1), f"Incorrect ranks for {q=}, {C=}")
        require(paired(q, C) == f, f"Expansions disagree for {q=}, {C=}")
        require(image(f, q, 1, True, 1) == f, "CRB symmetry failed")
        yield C, f


def compare24():
    # First obtain the 20 orbits on ordinary cubic monomials.
    G = list(orbits(range(1, 25), [lambda f: image(f, 11, 1, True, 1),
                                  lambda f: image(f, 11, 3)]))
    require(len(G) == 20)

    def encode(f):
        require(all(not (f & o) or o <= f for o in G))
        return frozenset(j for j, o in enumerate(G, 1) if o <= f)

    def weight(c):
        return sum(len(G[j-1]) for j in c)

    def mask(*indices):
        return frozenset(indices)

    base = mask(2,3,5,7,11,14)
    d1, d2, d3, d4 = mask(11,13), mask(7,18), mask(2,3,4,6), mask(2,4,14,15)
    d5, d6, d7 = mask(10,12,17,19), mask(8,9,16,20), mask(7,8,10,11,12,16)
    full = {base ^ d for d in span(d1,d2,d3,d4,d5,d6,d7)}
    require(len(full) == 128)

    # The label -1 represents a+b, and j>=0 represents w_j=z_j+z_{j+11}.
    def quotient_action(k, shift):
        def perm(j):
            return -1 if j == -1 else (k*j+shift) % 11
        return lambda f: {triple(*(perm(j) for j in t)) for t in f}

    pairs = {-1: (1,2)}
    pairs.update({i: (3+i, 14+i) for i in range(11)})
    perturbations = []
    orbs = list(orbits(range(-1, 11), [quotient_action(1, 1), quotient_action(3, 0)]))
    require([min(o) for o in orbs] == [(-1, 0, 1), (0, 1, 2), (0, 1, 3), (0, 1, 5)])
    require(all(len(o) == 55 for o in orbs))
    for orbit in orbs:
        f = {triple(*t) for u in orbit for t in product(*(pairs[j] for j in u))}
        perturbations.append(encode(f))
    require(perturbations == [d3, d1 ^ d2, d6, d5])
    offsets = span(*perturbations)

    # A multiplier preserving H_{q,C} + K must preserve C, since no term of
    # K uses both E_0 and O_0. Conversely, if 3C=C, the invariant members
    # of this coset are obtained exactly by adding the invariant offsets.
    roots = set()
    weights = Counter()
    for C, f in checked_sets(11):
        weights[len(f)] += 1
        if {3*c % 11 for c in C} == C:
            roots.add(encode(f))
    squares = {i*i % 11 for i in range(1,11)}
    require(encode(cayley(11, squares)) == base ^ d7)
    require(roots == {base ^ d7, base ^ d7 ^ d4})
    require(weights == Counter({616:10, 704:10, 792:62, 880:30, 968:10}))
    require(len(offsets) == 16 and sum(weights.values()) == 122)
    overlap = {f ^ h for f in roots for h in offsets}
    require(len(overlap) == 32)
    require(overlap == {f for f in full if weight(f) % 8 == 0})
    require(Counter(map(weight, overlap)) == Counter({792:16, 1232:16}))
    print("q=11:", sum(weights.values()), "connection sets,", len(roots),
          "multiplier-fixed bases,", len(offsets), "fixed offsets.")
    print("24-variable intersection:", len(overlap), "of", len(full),
          "functions, with 16 each of weights 792 and 1232.")


def compare28():
    count = 0
    for C, f in checked_sets(13):
        count += 1
        if C == {1}:
            require(len(f) == 884)
        if C == {1,3,9}:
            require(len(f) == 1196 and image(f, 13, 3) == f)
        for k in (7, 17):
            require({k*c % 13 for c in C} != C)
            for swap in (False, True):
                require(image(f, 13, k, swap) != f)
    require(count == 364)
    print("q=13:", count, "connection sets, none fixed by either multiplier.")


if __name__ == "__main__":
    require(sum(1 for _ in checked_sets(5)) == 4)
    print("q=5: all four connection sets passed.")
    compare24()
    compare28()
    print("All checks passed.")
