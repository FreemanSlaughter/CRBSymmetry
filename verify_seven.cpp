// Exact finite checks for n = 7. Uses only the standard library and no input files.
// These exclusions concern extra restrictions. For a CRB solution, run verify_crb.py --n 7.
// Build: c++ -std=c++17 -O3 verify_seven.cpp -o verify_seven
// Run:   ./verify_seven
// Peak memory is about 270 MiB. All Walsh sums are signed integers.
//
// Coordinate i is bit i, starting with i = 0. The cyclic block comes first.
// For a seed, bit 13 is a. For a 28-variable function, bits 26,27 are a,b.
// A cubic monomial is encoded by its three set bits. Coefficient masks refer
// to whole monomial orbits. All masks use the least significant bit first.
//
// Expected:
//   13-cycle: 22 cubic + 6 quadratic orbits; 384 semi-bent R; 0 seeds.
//   k=7,  fix: 2^15 -> 8192  -> 0 after the first two derivative tests.
//   k=7, swap: 2^15 -> 12288 -> 0.
//   k=17: 20 pure-z orbits + 8 others. At the nine tested frequencies
//         the counts of R are 18932,7142,1476,973,785,662,100,92,57.
//   k=17, fix:  14592 -> 6384 -> 1824 -> 1416 -> 264 -> 2 -> 0.
//   k=17, swap: 14592 -> 5472 -> 0.
//
// The last four searches concern only the indicated multiplier symmetries.
// They make no assertion about all cubics invariant under (a b)(z_0 ... z_25).

#include <algorithm>
#include <array>
#include <bitset>
#include <cstdint>
#include <cstdlib>
#include <iostream>
#include <numeric>
#include <set>
#include <stdexcept>
#include <utility>
#include <vector>

namespace {
using Mask = std::uint32_t;
using Sum = std::int32_t;
using Orbit = std::vector<Mask>;
using Orbits = std::vector<Orbit>;
using Spectrum = std::vector<Sum>;

constexpr Mask bit(unsigned i) { return Mask{1} << i; }
int parity(Mask x) { return int(std::bitset<32>(x).count() & 1u); }
int sign(Mask x) { return 1 - 2 * parity(x); }
void check(bool ok) {
    if (!ok) throw std::runtime_error("Unexpected count or orbit decomposition");
}

struct Basis {
    Orbits pure, mixed;
};

// With q=13 the sole generator is a 13-cycle fixing a (k=1).
// With q=26 use sigma and the multiplier i -> k*i, with the indicated
// action on a,b. Closing under both generators partitions all triples.
Basis orbit_basis(unsigned q, unsigned k, bool swap_ab) {
    const unsigned n = q + (q == 13 ? 1 : 2);
    std::set<Mask> left;
    for (unsigned i = 0; i < n; ++i)
        for (unsigned j = i + 1; j < n; ++j)
            for (unsigned l = j + 1; l < n; ++l)
                left.insert(bit(i) | bit(j) | bit(l));

    Basis result;
    while (!left.empty()) {
        Orbit orbit{*left.begin()};
        left.erase(left.begin());
        for (std::size_t j = 0; j < orbit.size(); ++j) {
            Mask rotated = 0, multiplied = 0;
            for (unsigned i = 0; i < n; ++i) {
                if ((orbit[j] & bit(i)) == 0) continue;
                if (i < q) {
                    rotated |= bit((i + 1) % q);
                    multiplied |= bit((k * i) % q);
                } else {
                    rotated |= bit(q == 13 ? i : (i ^ 1u));
                    multiplied |= bit(swap_ab ? (i ^ 1u) : i);
                }
            }
            if (left.erase(rotated)) orbit.push_back(rotated);
            if (left.erase(multiplied)) orbit.push_back(multiplied);
        }
        (orbit.front() < bit(q) ? result.pure : result.mixed).push_back(orbit);
    }
    return result;
}

// The i-th output bit at x is the value of orbit sum i at x. Intersecting
// each monomial with the cyclic block sets every special variable to 1.
// For the seed's mixed orbits this gives the quadratic part Q.
std::vector<Mask> evaluations(const Orbits& orbits, unsigned q) {
    const Mask size = bit(q);
    std::vector<Mask> value(size);
    for (unsigned i = 0; i < orbits.size(); ++i)
        for (Mask triple : orbits[i]) value[triple & (size - 1)] ^= bit(i);
    // Binary subset transform from the ANF to all truth tables in parallel.
    for (Mask d = 1; d < size; d *= 2)
        for (Mask k = 0; k < size; k += 2*d)
            for (Mask j = k; j < k+d; ++j) value[j+d] ^= value[j];
    return value;
}

void walsh(Spectrum& s) {
    for (Mask d = 1; d < s.size(); d *= 2)
        for (Mask k = 0; k < s.size(); k += 2*d)
            for (Mask j = k; j < k+d; ++j) {
                const Sum u = s[j], v = s[j+d];
                s[j] = u + v;
                s[j+d] = u - v;
            }
}

std::vector<Mask> all_masks(unsigned dimension) {
    std::vector<Mask> out(bit(dimension));
    std::iota(out.begin(), out.end(), Mask{0});
    return out;
}

// For fixed frequency u, aggregate (-1)^(u.x) by the orbit-value vector
// V(x). The Walsh transform of the histogram at coefficient mask c equals
// sum_x (-1)^(u.x + c.V(x)), i.e. W_R(u) for R(x)=c.V(x).
std::vector<Mask> filter(const std::vector<Mask>& value, unsigned dimension,
                         const std::vector<Mask>& frequencies,
                         int step, int limit, bool report) {
    auto keep = all_masks(dimension);
    Spectrum hist(bit(dimension));
    for (Mask u : frequencies) {
        std::fill(hist.begin(), hist.end(), 0);
        for (Mask x = 0; x < value.size(); ++x) hist[value[x]] += sign(x & u);
        walsh(hist);
        const auto bad = [&](Mask c) {
            return hist[c] % step != 0 || std::abs(hist[c]) > limit;
        };
        keep.erase(std::remove_if(keep.begin(), keep.end(), bad), keep.end());
        if (report) std::cout << "  u=" << u << "  R remaining=" << keep.size() << '\n';
    }
    return keep;
}

void check_seeds() {
    const auto basis = orbit_basis(13, 1, false);
    check(basis.pure.size() == 22 && basis.mixed.size() == 6);
    const auto r = evaluations(basis.pure, 13);
    const auto q = evaluations(basis.mixed, 13);

    // W_h(b,u) = W_R(u) + (-1)^b W_{R+Q}(u). For both signs to give
    // magnitude 128, exactly one summand must be zero and the other +/-128.
    // First test just a few frequencies in bulk, then test every frequency.
    const auto keep = filter(r, 22, {0,1,3,5,9,17,33,65}, 128, 128, false);
    Spectrum wr(r.size()), ws(r.size());
    int semi = 0, seeds = 0;
    for (Mask c : keep) {
        for (Mask x = 0; x < r.size(); ++x) wr[x] = sign(c & r[x]);
        walsh(wr);
        if (std::any_of(wr.begin(), wr.end(), [](Sum w) {
                return w != 0 && std::abs(w) != 128;
            })) continue;
        ++semi;
        for (Mask m = 0; m < bit(6); ++m) {
            for (Mask x = 0; x < r.size(); ++x)
                ws[x] = sign(c & r[x]) * sign(m & q[x]);
            walsh(ws);
            bool good = true;
            for (Mask u = 0; u < r.size(); ++u)
                if (std::abs(wr[u]) + std::abs(ws[u]) != 128) {
                    good = false;
                    break;
                }
            if (good) ++seeds;
        }
    }
    std::cout << "13-cycle (22+6 orbits): semi-bent R=" << semi
              << ", bent seeds=" << seeds << std::endl;
    check(semi == 384 && seeds == 0);
}

// A quadratic function with its constant removed, stored via the polar
// matrix B and the linear coefficient vector. The polar form is alternating.
struct Quadratic {
    std::array<Mask,28> row{};
    Mask linear = 0;

    void add_derivative(Mask triple, Mask direction) {
        // For each i in the triple {i,j,k}, the expansion contains
        // d_i x_j x_k and d_j d_k x_i. The constant is irrelevant.
        for (unsigned i = 0; i < 28; ++i) {
            if (!(triple & bit(i))) continue;
            const Mask pair = triple ^ bit(i);
            if ((direction & pair) == pair) linear ^= bit(i);
            if (direction & bit(i))
                for (unsigned j = 0; j < 28; ++j)
                    if (pair & bit(j)) row[j] ^= pair ^ bit(j);
        }
    }

    bool value(Mask v) const {
        Mask t = linear & v;
        // Include just the strict upper triangle of B.
        for (unsigned i = 0; i < 28; ++i)
            if (v & bit(i)) {
                v ^= bit(i);
                t ^= row[i] & v;
            }
        return parity(t) != 0;
    }

    bool balanced() const {
        // A quadratic is balanced iff its restriction, minus the constant,
        // is nonzero on rad(B). Row dependencies provide a basis of rad(B).
        std::array<Mask,28> pivot{}, combination{};
        for (unsigned i = 0; i < 28; ++i) {
            Mask r = row[i], v = bit(i);
            for (unsigned j = 0; j < 28 && r; ++j) {
                if (!(r & bit(j))) continue;
                if (!pivot[j]) {
                    pivot[j] = r;
                    combination[j] = v;
                    break;
                }
                r ^= pivot[j];
                v ^= combination[j];
            }
            if (!r && value(v)) return true;
        }
        return false;
    }
};

void add_selected(Quadratic& h, const Orbits& orbits, Mask c, Mask d) {
    for (unsigned i = 0; i < orbits.size(); ++i)
        if (c & bit(i))
            for (Mask triple : orbits[i]) h.add_derivative(triple, d);
}

void test_derivatives(const Basis& basis, const std::vector<Mask>& pure,
                      unsigned k, bool swap_ab, const std::vector<int>& expected) {
    // Bentness requires balanced derivatives in every nonzero direction.
    // The following six directions suffice to discard all remaining masks.
    const std::array<Mask,6> directions{
        bit(26), bit(26) | bit(27), 1, 3, 5, 17
    };
    std::vector<int> counts(directions.size());
    const Mask width = bit(basis.mixed.size());
    for (Mask r : pure) {
        for (Mask m = 0; m < width; ++m) {
            for (unsigned j = 0; j < directions.size(); ++j) {
                const Mask d = directions[j];
                Quadratic h;
                if (d < bit(26)) add_selected(h, basis.pure, r, d);
                add_selected(h, basis.mixed, m, d);
                if (!h.balanced()) break;
                ++counts[j];
            }
        }
    }
    std::cout << "k=" << k << (swap_ab ? " swap" : " fix")
              << " (" << basis.pure.size() << "+" << basis.mixed.size()
              << " orbits): " << pure.size() * width;
    for (int n : counts) {
        std::cout << " -> " << n;
        if (n == 0) break;
    }
    std::cout << std::endl;
    check(counts == expected);
}

void check_multipliers() {
    const auto fix7 = orbit_basis(26, 7, false), swap7 = orbit_basis(26, 7, true);
    check(fix7.pure.size() == 10 && fix7.mixed.size() == 5);
    check(swap7.pure == fix7.pure && swap7.mixed.size() == 5);
    const auto all = all_masks(10);
    test_derivatives(fix7,  all, 7, false, {8192,0,0,0,0,0});
    test_derivatives(swap7, all, 7, true, {12288,0,0,0,0,0});

    const auto fix17 = orbit_basis(26, 17, false), swap17 = orbit_basis(26, 17, true);
    check(fix17.pure.size() == 20 && fix17.mixed.size() == 8);
    check(swap17.pure == fix17.pure && swap17.mixed.size() == 8);
    // R(z)=f(0,0,z). Its Walsh coefficient is the average of four
    // coefficients of f, so must be 0, +/-8192 or +/-16384 if f is bent.
    const auto keep = filter(evaluations(fix17.pure,26), 20,
                             {0,1,3,5,17,33,8193,15,27}, 8192, 16384, true);
    check(keep.size() == 57);
    test_derivatives(fix17,  keep, 17, false, {6384,1824,1416,264,2,0});
    test_derivatives(swap17, keep, 17, true, {5472,0,0,0,0,0});
}
} // namespace

int main() {
    try {
        check_seeds();
        check_multipliers();
        std::cout << "All checks passed.\n";
    } catch (const std::exception& e) {
        std::cerr << e.what() << '\n';
        return 1;
    }
}
