/*
  Reproduce the finite calculations for the one-cycle seeds on 8, 10,
  12 and 16 variables and the 24-variable G-invariant family.

  Build and run with a C++17 compiler:
      c++ -std=c++17 -O3 verify_small.cpp -o verify_small
      ./verify_small
  No input files or external libraries are needed. Allow about 80 MiB of
  memory. A failed check prints a diagnostic and returns nonzero.

  Bit 0 represents u_0 in the seed and x_1 in the 24-variable calculation.
  Subsequent coordinates occupy successively higher bits. Orbit indices
  in the tables are one-based, in increasing order of the lexicographically
  least sorted triple. Bit j-1 in a coefficient mask selects orbit j.
  Polynomial addition is XOR. Walsh sums are signed integers.

  Expected results:
    seeds on 8, 10, 16 variables: 28, 39, 120 terms, ranks 16, 22, 32
    10-variable cyclic search: 72 bent seeds, affine hull dimension 10
    12-variable cyclic search: no bent seeds
    24-variable search: 128 bent cubics, an affine 7-flat of rank-46
    functions, and 32 representatives under the two stated involutions.
    The 32 have affine hull dimension 6. No claim about equivalence under
    a larger group follows from this count.
*/
#include <algorithm>
#include <array>
#include <cstdint>
#include <initializer_list>
#include <iostream>
#include <limits>
#include <map>
#include <set>
#include <stdexcept>
#include <string>
#include <vector>

static_assert(std::numeric_limits<int>::digits >= 31, "Use a 32-bit or wider int.");
using Word = std::uint32_t;
using Mask = std::uint64_t;
using Triple = std::array<int, 3>;
using Perm = std::vector<int>;
using Orbit = std::vector<Triple>;
using Orbits = std::vector<Orbit>;

void check(bool ok, const std::string& message) {
    if (!ok) throw std::runtime_error(message);
}
Word bit(int j) { return Word(1) << j; }
Mask flag(int j) { return Mask(1) << j; }
int parity(Word x) {
    x ^= x >> 16;
    x ^= x >> 8;
    x ^= x >> 4;
    return (0x6996u >> (x & 15u)) & 1u;
}
Word support(Triple t) { return bit(t[0]) | bit(t[1]) | bit(t[2]); }
Triple image(Triple t, const Perm& p) {
    for (int& j : t) j = p[j];
    std::sort(t.begin(), t.end());
    return t;
}

// The first b coordinates are exceptional. With b=2, optionally swap them.
// On the cycle the action is i -> a*i + s (mod m-b), starting at i=0.
Perm action(int m, int b, int a, int s, bool swap = false) {
    Perm p(m);
    for (int i = 0; i < b; ++i) p[i] = swap ? 1-i : i;
    for (int i = 0; i < m-b; ++i) p[b+i] = b + (a*i+s) % (m-b);
    return p;
}
Orbits orbits(int m, const std::vector<Perm>& generators) {
    Orbits out;
    std::set<Triple> seen;
    for (int i = 0; i < m; ++i)
        for (int j = i+1; j < m; ++j)
            for (int k = j+1; k < m; ++k) {
                Triple t{i,j,k};
                if (!seen.insert(t).second) continue;
                Orbit o{t};
                for (std::size_t h = 0; h < o.size(); ++h)
                    for (const auto& p : generators) {
                        Triple v = image(o[h],p);
                        if (seen.insert(v).second) o.push_back(v);
                    }
                out.push_back(o);
            }
    return out;
}
Mask orbit_of(const Orbits& O, Triple t) {
    for (std::size_t j = 0; j < O.size(); ++j)
        if (std::find(O[j].begin(),O[j].end(),t) != O[j].end())
            return flag(j);
    throw std::runtime_error("triple absent from the orbit table");
}
Mask select_orbits(std::initializer_list<int> indices) {
    Mask c = 0;
    for (int j : indices) c ^= flag(j-1);
    return c;
}
int terms(const Orbits& O, Mask c) {
    int n = 0;
    for (std::size_t j = 0; j < O.size(); ++j)
        if (c & flag(j)) n += int(O[j].size());
    return n;
}

// Binary elimination with the least significant set bit as pivot.
int rank(const std::vector<Mask>& rows) {
    std::array<Mask,64> basis{};
    int r = 0;
    for (Mask x : rows)
        for (int j = 0; x; ++j) {
            if (!(x & flag(j))) continue;
            if (!basis[j]) { basis[j] = x; ++r; break; }
            x ^= basis[j];
        }
    return r;
}
int affine_dimension(const std::set<Mask>& S) {
    check(!S.empty(), "empty affine hull");
    std::vector<Mask> rows;
    for (Mask c : S) rows.push_back(c ^ *S.begin());
    return rank(rows);
}

// For a nonzero homogeneous cubic, the space of translates is generated
// by f, 1, the coordinate first differences and the coordinate second
// differences. The latter two groups have distinct homogeneous degrees
// and transpose coefficient matrices. Thus Gamma-rank = 2 + 2*rank(A).
int gamma_rank(int m, const Orbits& O, Mask c) {
    check(c != 0, "rank formula needs a nonzero cubic");
    std::vector<Mask> A(m*m);
    for (std::size_t h = 0; h < O.size(); ++h)
        if (c & flag(h))
            for (auto [i,j,k] : O[h]) {
                A[i*m+j] ^= flag(k);
                A[i*m+k] ^= flag(j);
                A[j*m+k] ^= flag(i);
            }
    return 2 + 2*rank(A);
}

// Subset transform: replace ANF coefficients by evaluations at all points.
// Each entry may simultaneously encode several Boolean functions.
void evaluate(std::vector<Word>& v) {
    const Word n = Word(v.size());
    for (Word step = 1; step < n; step *= 2)
        for (Word b = 0; b < n; b += 2*step)
            for (Word j = b; j < b+step; ++j)
                v[j+step] ^= v[j];
}
void walsh(std::vector<int>& v) {
    const Word n = Word(v.size());
    for (Word step = 1; step < n; step *= 2)
        for (Word b = 0; b < n; b += 2*step)
            for (Word j = b; j < b+step; ++j) {
                int x = v[j], y = v[j+step];
                v[j] = x+y;
                v[j+step] = x-y;
            }
}
bool flat(const std::vector<int>& W, int m) {
    const int target = 1 << (m/2);
    for (int v : W) if (v != target && v != -target) return false;
    return true;
}
void example(int m, const std::vector<Triple>& reps, int size, int gamma) {
    Orbits O = orbits(m,{action(m,1,1,1)});
    Mask c = 0;
    for (auto t : reps) c ^= orbit_of(O,t);
    std::vector<Word> f(bit(m));
    for (std::size_t j = 0; j < O.size(); ++j)
        if (c & flag(j)) for (auto t : O[j]) f[support(t)] = 1;
    evaluate(f);
    std::vector<int> W(bit(m));
    for (Word x = 0; x < bit(m); ++x) W[x] = 1-2*int(f[x]);
    walsh(W);
    check(flat(W,m) && W[0] == (1 << (m/2)), "seed Walsh spectrum");
    check(terms(O,c) == size && gamma_rank(m,O,c) == gamma, "seed data");
    std::cout << "h" << m << ": terms " << size << ", W(0) " << W[0]
              << ", Gamma-rank " << gamma << '\n';
}

// B[x] records all orbit sums at x, so f_c(x) = parity(c & B[x]).
std::vector<Word> orbit_values(int m, const Orbits& O) {
    check(O.size() <= 20, "unexpected search dimension");
    std::vector<Word> B(bit(m));
    for (std::size_t j = 0; j < O.size(); ++j)
        for (auto t : O[j]) B[support(t)] = bit(j);
    evaluate(B);
    return B;
}

// Necessary conditions only. For fixed t the Walsh transform of the
// signed histogram A[y] over B[x]=y gives W_{f_c}(t) for every mask c.
// After t=0,...,2^j-1 all frequencies on the first j bits have been used.
std::vector<Word> filter(int m, int d, const std::vector<Word>& B) {
    std::vector<Word> candidates;
    std::vector<int> A(bit(d));
    const int target = 1 << (m/2);
    std::cout << "m=" << m << ", d=" << d << ", survivors:";
    for (Word t = 0; t < 64; ++t) {
        std::fill(A.begin(),A.end(),0);
        for (Word x = 0; x < bit(m); ++x) A[B[x]] += 1-2*parity(t & x);
        walsh(A);
        auto good = [&](Word c){ return A[c] == target || A[c] == -target; };
        if (t == 0) {
            for (Word c = 0; c < bit(d); ++c) if (good(c)) candidates.push_back(c);
        } else {
            auto last = std::remove_if(candidates.begin(),candidates.end(),
                                      [&](Word c){ return !good(c); });
            candidates.erase(last,candidates.end());
        }
        if (((t+1) & t) == 0) std::cout << ' ' << candidates.size();
    }
    std::cout << '\n';
    return candidates;
}

void cyclic_search(int m) {
    const Orbits O = orbits(m,{action(m,1,1,1)});
    check(O.size() == (m == 10 ? 14u : 20u), "cyclic search dimension");
    auto B = orbit_values(m,O);
    auto candidates = filter(m,int(O.size()),B);
    std::vector<int> W(bit(m));
    std::set<Mask> bent;
    for (Word c : candidates) {
        for (Word x = 0; x < bit(m); ++x) W[x] = 1-2*parity(c & B[x]);
        walsh(W);
        if (flat(W,m)) bent.insert(c);
    }
    std::cout << "  bent seeds: " << bent.size();
    if (!bent.empty()) std::cout << ", affine hull dimension " << affine_dimension(bent);
    std::cout << '\n';
    if (m == 10) {
        check(bent.size() == 72 && affine_dimension(bent) == 10, "10-variable search");
        for (Mask c : bent) check(gamma_rank(m,O,c) == 22, "10-variable rank");
    } else check(bent.empty(), "12-variable search");
}

// The first test certifies affinity on cosets of U. For a cubic, each
// second difference is affine, so it suffices to test at 0 and all unit
// vectors. Vanishing for basis pairs makes every restriction affine.
// On the complement V the 12-bit slope map must be a permutation: the
// sum over U in the Walsh transform then selects exactly one y in V.
void verify_MM(Word c, const std::vector<Word>& B) {
    std::array<Word,12> u{};
    u[0] = bit(0) | bit(1);
    for (int i = 1; i < 12; ++i) u[i] = bit(i+1) | bit(i+12);
    auto f = [&](Word x){ return parity(c & B[x]); };
    for (int i = 0; i < 12; ++i)
        for (int j = 0; j < i; ++j)
            for (int k = -1; k < 24; ++k) {
                Word x = k < 0 ? 0 : bit(k);
                int d = f(x) ^ f(x ^ u[i]) ^ f(x ^ u[j]) ^ f(x ^ u[i] ^ u[j]);
                check(!d, "second difference on U");
            }
    std::array<bool,4096> seen{};
    for (Word index = 0; index < 4096; ++index) {
        // V has basis e_1,e_3,e_4,...,e_13.
        Word y = (index & 1u) | ((index & 4094u) << 1);
        Word slope = 0;
        for (int i = 0; i < 12; ++i)
            if (f(y) != f(y ^ u[i])) slope |= bit(i);
        check(!seen[slope], "repeated slope");
        seen[slope] = true;
    }
}

std::set<Mask> span(const std::vector<Mask>& basis) {
    std::set<Mask> S{0};
    for (Mask v : basis) {
        auto old = S;
        for (Mask x : old) S.insert(x ^ v);
    }
    return S;
}
Mask permute(const Orbits& O, Mask c, const Perm& p) {
    Mask out = 0;
    for (std::size_t j = 0; j < O.size(); ++j)
        if (c & flag(j)) out ^= orbit_of(O,image(O[j].front(),p));
    return out;
}
void family24() {
    Perm sigma = action(24,2,1,1,true);
    check(orbits(20,{action(20,2,1,1,true)}).size() == 64, "20-variable dimension");
    check(orbits(24,{sigma}).size() == 92, "24-variable cyclic dimension");
    const Orbits O = orbits(24,{sigma,action(24,2,3,0)});
    check(O.size() == 20, "G-invariant dimension");
    std::cout << "G-orbits: number, least triple, size\n";
    for (std::size_t j = 0; j < O.size(); ++j) {
        auto [a,b,c] = O[j].front();
        std::cout << j+1 << " (" << a+1 << ',' << b+1 << ',' << c+1
                  << ") " << O[j].size() << '\n';
    }
    auto B = orbit_values(24,O);
    auto candidates = filter(24,int(O.size()),B);
    std::set<Mask> bent;
    for (Word c : candidates) {
        verify_MM(c,B);   // certifies every survivor
        check(gamma_rank(24,O,c) == 46, "24-variable rank");
        bent.insert(c);
    }
    const Mask f = select_orbits({2,3,5,7,11,14});
    const std::vector<Mask> basis{
        select_orbits({11,13}), select_orbits({7,18}),
        select_orbits({2,3,4,6}), select_orbits({2,4,14,15}),
        select_orbits({10,12,17,19}), select_orbits({8,9,16,20}),
        select_orbits({7,8,10,11,12,16})};
    std::set<Mask> predicted;
    for (Mask h : span(basis)) predicted.insert(f ^ h);
    check(bent == predicted && bent.size() == 128 && affine_dimension(bent) == 7,
          "affine 7-flat");

    // Four translates of the same 3-dimensional subspace. The two
    // involutions below normalize G, so they permute entire G-orbits.
    const auto H = span({basis[0],basis[6],basis[1]});
    const std::vector<Mask> offsets{
        0, select_orbits({10,12,17,19}), select_orbits({2,4,10,12,14,15,17,19}),
        select_orbits({7,9,11,17,19,20})};
    std::set<Mask> reps, covered;
    std::map<int,int> counts;
    for (Mask h : H)
        for (Mask a : offsets) {
            Mask c = f ^ h ^ a;
            reps.insert(c);
            ++counts[terms(O,c)];
            for (int k : {1,21})
                for (bool swap : {false,true})
                    covered.insert(permute(O,c,action(24,2,k,0,swap)));
        }
    check(reps.size() == 32 && affine_dimension(reps) == 6 && covered == bent,
          "transversal under swapping and reflection");
    check(counts == std::map<int,int>{{572,4},{792,4},{1012,16},{1232,4},{1452,4}},
          "term distribution");
    std::cout << "  bent: " << bent.size() << ", hull dimension " << affine_dimension(bent)
              << ", all in completed MM, Gamma-rank 46\n"
              << "  representatives: " << reps.size() << ", hull dimension "
              << affine_dimension(reps) << "\n  terms: representatives / full set\n";
    for (auto [size,n] : counts) std::cout << "  " << size << ": " << n << " / " << 4*n << '\n';
}
int main() {
    try {
        example(8, {{1,2,3},{1,2,4},{1,2,5},{0,1,4}}, 28,16);
        example(10,{{1,2,3},{1,2,5},{1,2,6},{0,1,4},{1,4,7}},39,22);
        example(16,{{1,2,3},{1,2,7},{1,2,8},{1,2,13},{1,3,8},
                    {0,1,2},{0,1,4},{0,1,5}},120,32);
        cyclic_search(10);
        cyclic_search(12);
        family24();
        std::cout << "All checks passed.\n";
    } catch (const std::exception& e) {
        std::cerr << "Check failed: " << e.what() << '\n';
        return 1;
    }
}
