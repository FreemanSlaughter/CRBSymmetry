"""Generate and verify the cyclic Goodell--Slaughter construction (Section VII).

Usage: python3 verify_crb.py [--n N] [--export functions.json]
Python 3.10+, standard library. Variable indices are one-based:
x_1=a, x_2=b, x_{3+j}=z_j. Sets of triples represent cubic ANFs.
"""
import argparse
import json
from itertools import combinations, product
from pathlib import Path


def require(ok, message="Unexpected ANF coefficient or count"):
    if not ok:
        raise ValueError(message)


def triple(*args):
    return tuple(sorted(args))


def image(f, q, k, swap=False, shift=0):
    """Apply z_i -> z_{ki+shift}, optionally exchanging a,b."""
    def perm(j):
        if j <= 2:
            return 3-j if swap else j
        return 3 + (k*(j-3)+shift) % (2*q)

    return {triple(*(perm(j) for j in t)) for t in f}


def cayley(q, C):
    """Expand the three sums P, Q, R from Goodell and Slaughter, Definition 3.1."""
    C = set(C)
    require(q >= 3 and q % 2 == 1, "q must be odd and at least 3")
    require(C <= set(range(1, q)) and len(C) % 2 == 1, "Invalid connection set")
    require(C.isdisjoint({q-j for j in C}), "C intersects -C")

    def E(i):
        j = i % q
        return 3 + j + q*(j % 2)

    def O(i):
        j = i % q
        return 3 + j + q*(1-j % 2)

    P, Q, R = set(), set(), set()
    group = set(range(q))
    minus_C = {(-i) % q for i in C}
    for i in group:
        for a, A, B in ((1, E, O), (2, O, E)):
            for d in group - minus_C:
                P ^= {triple(a, A(i), B(i+d))}
            for c in C:
                P ^= {triple(a, A(i), A(i+c))}
                Q ^= {triple(E(i), O(i), A(i+c))}
                for d in group - C - {0}:
                    for W in (E, O):
                        R ^= {triple(W(i), A(i+c), B(i+d))}
    f = P ^ Q ^ R
    require(len(f) == len(P)+len(Q)+len(R))
    require(len(P) == 2*q*q and len(Q) == 2*q*len(C))
    require(all(len(set(t)) == 3 for t in f))
    # E_0 O_0 E_d records precisely the membership of d in C.
    require({d for d in range(1, q) if triple(E(0), O(0), E(d)) in f} == C)
    return f


def binary_rank(columns):
    """Rank over F_2 of a sequence of bit-packed columns."""
    pivots = {}
    for x in columns:
        while x:
            j = x.bit_length() - 1
            if j not in pivots:
                pivots[j] = x
                break
            x ^= pivots[j]
    return len(pivots)


def operator_ranks(q, C):
    """Ranks on the whole space of A and A+A^T, expected to be q and q-1."""
    A = [sum(1 << ((i+j) % q) for j in C) for i in range(q)]
    AT = [sum(1 << ((i-j) % q) for j in C) for i in range(q)]
    return binary_rank(A), binary_rank(x ^ y for x, y in zip(A, AT))


def gamma(f):
    """Contract the cubic with each coordinate direction, then apply the rank lemma."""
    rows = {}
    for t in f:
        for i, j in combinations(t, 2):
            k = sum(t) - i - j
            rows[i, j] = rows.get((i, j), 0) ^ (1 << (k-1))
    return 2 + 2*binary_rank(rows.values())


# An independent polynomial calculation in the Boolean ring. Here an integer
# mask denotes a squarefree monomial, 0 denotes the empty product, and a set
# denotes a sum. Multiplication uses x_i^2=x_i and cancels repeated products.
def multiply(p, r):
    result = set()
    for x in p:
        for y in r:
            result.symmetric_difference_update((x | y,))
    return result


def add(terms):
    result = set()
    for p in terms:
        result ^= p
    return result


def dot(x, y):
    return add(multiply(s, t) for s, t in zip(x, y, strict=True))


def paired(q, C):
    """Expand h(c+<u,Au>) + dt + <v,Au> + (1+t)<v,A^T u>."""
    a, b = {1}, {2}
    # z_i and z_{i+q} form one pair. O_i is its odd-indexed z.
    w = [{1 << (2+i), 1 << (2+i+q)} for i in range(q)]
    O = [{1 << (2+i+(1-i%2)*q)} for i in range(q)]
    c, d = add(w), add(O)
    u = [p ^ c for p in w]
    v = [p ^ d for p in O]
    h, t = a ^ d, a ^ b ^ c
    Au = [add(u[(i+j) % q] for j in C) for i in range(q)]
    ATu = [add(u[(i-j) % q] for j in C) for i in range(q)]
    H = (multiply(h, c ^ dot(u, Au)) ^ multiply(d, t)
         ^ dot(v, Au) ^ multiply({0} ^ t, dot(v, ATu)))
    require(all(m.bit_count() == 3 for m in H), "Noncubic term")
    return {tuple(i+1 for i in range(m.bit_length()) if m >> i & 1) for m in H}


def consecutive(q):
    """Expand K=sum_i w_i w_{i+1} w_{i+2} for the equal-weight companion."""
    require(q >= 5, "The equal-weight comparison requires n >= 3")
    K = set()
    for i in range(q):
        for choices in product((0, q), repeat=3):
            K ^= {triple(*(3 + (i+j) % q + s for j, s in enumerate(choices)))}
    require(len(K) == 8*q)
    return K


def dimension(q):
    """Count translation orbits on triples from tau (label -1) and w_0,...,w_{q-1}."""
    remaining = set(combinations(range(-1, q), 3))
    count = 0
    while remaining:
        term = remaining.pop()
        count += 1
        orbit = {triple(*(-1 if j == -1 else (j+i) % q for j in term))
                 for i in range(q)}
        remaining -= orbit
    return count


def slopes(q):
    """Check every (c,t,u) with u even for the directed cycle."""
    mask = (1 << q) - 1
    seen = bytearray(1 << (q+2))
    count = 0
    for u in range(1 << q):
        if u.bit_count() % 2:
            continue
        S = (u >> 1) | ((u & 1) << (q-1))
        ST = ((u << 1) & mask) | (u >> (q-1))
        beta = (u & S).bit_count() % 2
        for t, y in enumerate((S ^ ST, S)):
            require(not (y.bit_count() % 2), "Output outside the even-weight space")
            for c in range(2):
                key = (y << 2) | (t << 1) | (c ^ beta)
                require(not seen[key], "Two cosets have the same slope")
                seen[key] = 1
                count += 1
    require(count == 1 << (q+1))
    return count


def check(n):
    q = 2*n - 1
    require(n >= 2)
    require(operator_ranks(q, {1}) == (q, q-1), "Cyclic operator rank mismatch")
    H = cayley(q, {1})
    require(H == paired(q, {1}), "The two polynomial expansions disagree")
    d = dimension(q)
    require(d == (2*n*(n-1)+2)//3, "Orbit count mismatch")
    funcs = {"H": H}
    if n >= 3:
        funcs["H_tilde"] = H ^ consecutive(q)
    ranks = []
    for label, f in funcs.items():
        require(len(f) == 2*q*(3*q-5), "ANF term count mismatch")
        require(image(f, q, 1, True, 1) == f, "CRB symmetry failed")
        require(all(triple(a, 3+i, 3+i+q) in f for a in (1, 2) for i in range(q)),
                "Missing hypergraph edge")
        ranks.append(gamma(f))
        require(ranks[-1] == 4*q + (2 if label == "H" else 4), "Gamma-rank mismatch")
    checked = slopes(q) if n <= 9 else "-"
    second = ranks[1] if len(ranks) == 2 else "-"
    print(f"{n:2} {q:3} {4*n:4} {len(H):6} {ranks[0]:7} {str(second):>8} {d:4} {str(checked):>9}")
    return {"n": n, "q": q, "variables": 4*n, "dimension": d,
            **{k: sorted(f) for k, f in funcs.items()}}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--n", type=int, help="one integer n >= 2 (default: all n from 2 to 12)")
    parser.add_argument("--export", type=Path, help="write explicit ANFs in JSON format")
    args = parser.parse_args()
    if args.n is not None and args.n < 2:
        parser.error("n must be at least 2")
    print(" n   q vars  terms   Gamma  Gamma~    d    slopes")
    rows = [check(n) for n in ([args.n] if args.n is not None else range(2, 13))]
    if args.export:
        doc = {"indexing": "1=a, 2=b, 3+j=z_j (0 <= j < 2q). XOR the products of the triples.",
               "examples": rows}
        args.export.write_text(json.dumps(doc) + "\n", encoding="utf-8")
        print("Wrote", args.export)
    print("All checks passed.")


if __name__ == "__main__":
    main()
