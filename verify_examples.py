"""Check numerical examples in the paper. Run with Python 3.10 or later.
No input files or third-party packages are required. Integers encode binary
vectors with the first coordinate in bit zero, or polynomials over F_2 with
the coefficient of X^i in bit i. These checks concern the displayed examples.
"""
from collections import Counter
from functools import reduce
from itertools import combinations
from operator import xor


def check(condition, message):
    if not condition:
        raise ValueError(message)


def bits(indices):
    return sum(1 << i for i in indices)


def dotrow(rows, mask):
    return reduce(xor, (v for i, v in enumerate(rows) if (mask >> i) & 1), 0)


def poly_remainder(f, g):
    while f.bit_length() >= g.bit_length():
        f ^= g << (f.bit_length() - g.bit_length())
    return f


def check_crb():
    """Compare supports in the x coordinates of Charnes, Rötteler and Beth."""
    # Journal pp. 148-149. Each three-digit string denotes a squarefree term.
    # In the ten-variable example the digit 0 stands for coordinate 10.
    def support(row):
        return {bits((int(c) or 10) - 1 for c in term) for term in row.split()}

    f28 = support("""123 234 345 456 567 167 127
                     124 235 346 457 156 267 137
                     125 236 347 145 256 367 147
                     148 258 368 478 158 268 378""")
    f35 = f28 | support("135 246 357 146 257 136 247")
    c9 = support("""123 234 345 456 567 678 789 189 129
                    125 236 347 458 569 167 278 389 149
                    126 237 348 459 156 267 378 489 159
                    140 250 360 470 580 690 170 280 390
                    147 258 369""")

    def orbit(q, *reps):
        # u_0 = x_(q+1), u_i = x_i for the other coordinates.
        return {bits((i-1+j) % q if i else q for i in t)
                for t in reps for j in range(q)}

    h8 = orbit(7, (1, 2, 3), (1, 2, 4), (1, 2, 5), (0, 1, 4))
    h10 = orbit(9, (1, 2, 3), (1, 2, 5), (1, 2, 6), (0, 1, 4), (1, 4, 7))
    check((len(f28), len(f35), len(c9)) == (28, 35, 39), "Printed term counts")
    check(h8 == f28 and h10 == c9, "Published seed identifications")
    check(h8 ^ orbit(7, (1, 3, 5)) == f35, "Difference between f_28 and f_35")

    # Expand the e_3 sum with a = x_8 and z_i = x_(1 + (5i mod 7)).
    paley = set()
    for t in range(7):
        for triple in combinations((0, 1, 2, 4), 3):
            paley ^= {bits(5*(t-d) % 7 for d in triple)}
        paley ^= {bits((7, 5*t % 7, 5*(t+2) % 7))}
    check(paley == f35, "Relabeling of the Paley seed")
    print("CRB pp. 148-149: all terms of f_28, f_35 and the C9 example agree.")


def check_equivalence():
    # Table 4 of Polujan and Pott, h^10_4, most significant bit first.
    code = "3nbrkdcktp5euatcfbbrevhk"
    coeff = format(int(code, 32), "0120b")
    published = {bits(t) for t, c in zip(combinations(range(10), 3), coeff) if c == "1"}
    triples = [(1, 2, 3), (1, 2, 5), (1, 2, 6), (0, 1, 4), (1, 4, 7)]
    seed = {bits((i + j - 1) % 9 + 1 if i else 0 for i in t)
            for t in triples for j in range(9)}
    columns = [1023, 625, 677, 908, 842, 626, 565, 653, 906, 850]
    images = [dotrow(columns, x) for x in range(1024)]
    check(len(set(images)) == 1024, "Singular change of coordinates")
    check((len(seed), len(published)) == (39, 72), "ANF sizes")
    for x, y in enumerate(images):
        check(sum((x & t) == t for t in seed) % 2 ==
              sum((y & t) == t for t in published) % 2, "Ten-variable equivalence")
    print("h10 = P(Lu) on all 1024 inputs. L is invertible.")


def check_paley(q, distances):
    R = {i*i % q for i in range(1, q)}
    P = R | {0}
    M = set(range(q)) - R
    shift = lambda A, i: {(x + i) % q for x in A}
    E = {d for d in range(1, (q+1)//2) if (d*d-1) % q not in P}
    check(E == distances, "Paley distances")
    A = {i for i in range(2, q) if i in M and i-1 in R}
    intersections = {i: P & shift(P, -1) & shift(P, -i) for i in A}
    choices = {i for i in A if len(intersections[i]) % 2}
    check(len(choices) == (q+1)//8, "Correction parameter count")
    if q == 31:
        check(intersections[3] == {1, 4, 7}, "N_3 at length 31")
    if q == 7:
        n = sum(len(shift(P, i) & shift(P, j) & shift(P, k)) % 2
                for i, j, k in combinations(range(q), 3))
        check(n + q*len(E) == 35, "Size of the Paley seed at length 7")

    def theta(word):
        value = (len(word)//4) % 2
        if q % 16 == 15:
            value ^= sum((i+d) % q in word and (i+3*d) % q in word
                         for i in word for d in R) % 2
        return value

    for i in range(q):
        y = shift(P, i)
        check(theta(y) == 1 and len(shift(M, i) & shift(P, i+1)) % 2 == 0,
              "Generator interpolation or shift sign")
        for j in range(i):
            check(theta(y ^ shift(P, j)) == 1, "Pair interpolation")
    print(f"q={q}: distances {sorted(E)}, admissible parameters {sorted(choices)}")


def order(q):
    k, t = 1, 2
    while t != 1:
        k, t = k + 1, 2*t % q
    return k


def check_cover(q, reps, triples):
    d = order(q)
    S = {r * pow(2, j, q) % q for j in range(d) for r in reps}
    negative = {(-i) % q for i in S}
    check(not (S & negative) and S | negative == set(range(1, q)), "Skew splitting")
    cover = {tuple(sorted(u * pow(2, j, q) % q for u in t))
             for j in range(d) for t in triples}
    check(all(sum(t) % q == 0 and len(set(t)) == 3 for t in cover), "Triples")
    degrees = Counter(u for t in cover for u in t)
    check(set(degrees) == S and all(v % 2 for v in degrees.values()), "Cover parity")
    print(f"q={q}: {len(cover)} triples, incidence degrees {dict(Counter(degrees.values()))}")
    return S


def check_code(q, S, modulus, generator, sign, odd_support):
    # Arithmetic modulo the polynomial defining omega. Verify the full root set.
    check(poly_remainder((1 << q) | 1, modulus) == 0, "Root order")
    powers = [poly_remainder(1 << i, modulus) for i in range(q)]
    check(len(set(powers)) == q, "Primitive root")
    exps = [j for j in range(q) if (generator >> j) & 1]
    roots = {r for r in range(q)
             if not reduce(xor, (powers[(r*j) % q] for j in exps), 0)}
    check(roots == {0} | {q-i for i in S}, "Generator zero set")
    check(reduce(xor, (powers[sign*i % q] for i in S)) == 1, "Shift sign")
    check(not poly_remainder((1 << q) | 1, generator), "Cyclic divisibility")
    check(not poly_remainder(((1 << q)-1) ^ bits(odd_support), generator),
          "Odd word support")
    k = (q-1)//2
    rows = [generator << i for i in range(k)]
    for i in reversed(range(k)):
        for j in range(i):
            if (rows[j] >> i) & 1:
                rows[j] ^= rows[i]
    check(all(v % (1 << k) == 1 << i for i, v in enumerate(rows)), "Information set")
    if q == 49:
        check(not poly_remainder(bits([0, 21, 35, 42]), generator), "Weight four")
        distance = 4
    else:
        best, total = q, 0
        for n in range(1, 6):
            for choice in combinations(rows, n):
                best = min(best, reduce(xor, choice).bit_count())
                total += 1
        check((total, best) == (443703, 16), "Length 73 distance certificate")
        check(len({(i-j) % q for i in odd_support for j in odd_support}) == q,
              "Difference set")
        distance = best
    print(f"q={q}: code [{q},{k},{distance}], minimum odd weight 9, shift {sign:+d}")


if __name__ == "__main__":
    check_crb()
    check_equivalence()
    for q, E in [(7, {2}), (23, {4, 8, 9, 10, 11}), (31, {2, 4, 5, 7, 10, 11, 13})]:
        check_paley(q, E)
    for p, d in [(7, 3), (49, 21), (73, 9), (89, 11), (233, 29), (337, 21), (937, 117)]:
        check(order(p) == d, "Order of 2")
    S49 = check_cover(49, [1, 7], [(1, 18, 30), (7, 14, 28)])
    J = [1, 3, 5, 11]
    S73 = check_cover(73, J, [(j, 8*j, 64*j) for j in J])
    check_cover(89, [1, 3, 5, 13], [(1, 8, 80), (1, 28, 60)])
    check_cover(233, [1, 3, 7, 17], [(1, 4, 228), (1, 17, 215)])
    g49 = reduce(xor, (bits([21, 7, 0]) << j for j in (4, 3, 2, 0)))
    g73 = bits([37, 34, 32, 30, 29, 27, 26, 22, 19, 18, 16, 15, 13, 12, 10, 5, 4, 3, 1, 0])
    check_code(49, S49, bits([21, 14, 0]), g49, 1, [0, 1, 3, 7, 8, 10, 21, 22, 24])
    check_code(73, S73, bits([9, 7, 4, 3, 0]), g73, -1, [0, 22, 24, 27, 31, 37, 45, 56, 57])
    print("All checks passed.")
