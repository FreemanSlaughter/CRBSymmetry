/*
  A direct Walsh check for H_q and its companion H_q + K(w).

  Build and run with a C++17 compiler.
      c++ -std=c++17 -O3 verify_walsh.cpp -o verify_walsh
      ./verify_walsh
      ./verify_walsh 7

  With no argument, check 2 <= n <= 7, where q = 2n - 1. The companion
  starts at n = 3. A single argument selects one value of n. The largest
  case uses about 270 MiB. No input files or external libraries are needed.

  The polynomial is expanded from the three sums in Goodell and Slaughter,
  Definition 3.1, with G = Z/qZ and C = {1}. We check the paired-coordinate
  expression in the paper independently, then compute every Walsh coefficient
  from the original ANF. The computation uses no slope or bentness assumption.
*/
#include <algorithm>
#include <cstdint>
#include <iostream>
#include <limits>
#include <set>
#include <stdexcept>
#include <string>
#include <vector>

static_assert(std::numeric_limits<int>::digits >= 31, "Use a 32-bit or wider int.");
using Polynomial = std::set<int>;

void check(bool ok, const char* message) {
    if (!ok) throw std::runtime_error(message);
}

int bit(int i) { return 1 << i; }
int parity(int x) {
    int p = 0;
    for (; x; x &= x-1) p ^= 1;
    return p;
}

// Store a squarefree monomial as the bit mask of its support.
void add(Polynomial& f, int i, int j, int k) {
    check(i != j && i != k && j != k, "repeated variable in a triple");
    const int mask = bit(i) | bit(j) | bit(k);
    if (!f.insert(mask).second) f.erase(mask);  // cancellation modulo two
}

// The bit order is a, b, E_0,...,E_(q-1), O_0,...,O_(q-1).
Polynomial expand(int q, bool companion) {
    const int a = 0, b = 1;
    auto E = [q](int i) { return 2 + i%q; };
    auto O = [q](int i) { return 2 + q + i%q; };
    Polynomial f;
    for (int i = 0; i < q; ++i) {
        // P. The complement of -C consists of residues 0 through q-2.
        add(f,a,E(i),E(i+1));
        add(f,b,O(i),O(i+1));
        for (int s = 0; s < q-1; ++s) {
            add(f,a,E(i),O(i+s));
            add(f,b,O(i),E(i+s));
        }
        // Q.
        add(f,E(i),O(i),E(i+1));
        add(f,E(i),O(i),O(i+1));
        // R. Here C' consists of residues 2 through q-1.
        for (int s = 2; s < q; ++s)
            for (int x : {E(i),O(i)}) {
                add(f,x,E(i+1),O(i+s));
                add(f,x,O(i+1),E(i+s));
            }
        if (companion)
            for (int x : {E(i),O(i)})
                for (int y : {E(i+1),O(i+1)})
                    for (int z : {E(i+2),O(i+2)}) add(f,x,y,z);
    }
    return f;
}

// Evaluate the paired-coordinate expression at the input mask x.
// A right rotation of the q low bits implements (Su)_i = u_(i+1).
int paired(int x, int q, bool companion) {
    const int ones = bit(q)-1;
    auto S = [q](int y) { return (y >> 1) | ((y & 1) << (q-1)); };
    const int a = x & 1, b = (x >> 1) & 1;
    const int E = (x >> 2) & ones, O = x >> (2+q);
    const int w = E ^ O, c = parity(w), d = parity(O);
    const int u = w ^ (c*ones), v = O ^ (d*ones);
    const int h = a ^ d, t = a ^ b ^ c;
    const int inverse_shift = ((u << 1) & ones) | (u >> (q-1));
    const int Ltu = S(u) ^ ((1^t) * inverse_shift);
    int value = (h & (c ^ parity(u & S(u)))) ^ (d & t) ^ parity(v & Ltu);
    if (companion) value ^= parity(w & S(w) & S(S(w)));
    return value;
}

// Both expressions have degree at most three. Their values on all supports
// of size at most three determine all their ANF coefficients.
void check_paired(const Polynomial& f, int q, bool companion) {
    const int m = 2*q+2;
    check(!paired(0,q,companion), "constant coefficient");
    for (int i = 0; i < m; ++i) {
        check(!paired(bit(i),q,companion), "linear coefficient");
        for (int j = i+1; j < m; ++j) {
            const int pair = bit(i) | bit(j);
            check(!paired(pair,q,companion), "quadratic coefficient");
            for (int k = j+1; k < m; ++k) {
                const int x = pair | bit(k);
                check(paired(x,q,companion) == int(f.count(x)), "cubic coefficient");
            }
        }
    }
}

// Each row indexed by i < j contains the coefficients of D_i D_j f.
// The coefficient matrix of the first differences is its transpose.
// For a nonzero homogeneous cubic these two degrees, f and 1, contribute
// 2*rank + 2 to the dimension of the span of the translates.
int contraction_rank(const Polynomial& f, int q) {
    const int m = 2*q+2;
    std::vector<int> A(m*m);
    auto sigma = [q](int i) {
        if (i < 2) return i ^ 1;
        const int shifted = (i-2+1) % q;
        return 2 + shifted + (i < 2+q ? q : 0);
    };
    for (int t : f) {
        int image = 0;
        for (int i = 0; i < m; ++i) if (t & bit(i)) {
            image |= bit(sigma(i));
            for (int j = i+1; j < m; ++j) if (t & bit(j))
                A[m*i+j] ^= t ^ bit(i) ^ bit(j);
        }
        check(f.count(image) != 0, "CRB symmetry");
    }
    int rank = 0;
    std::vector<int> pivots(m);
    for (int row : A)
        for (int i = 0; row; ++i) if (row & bit(i)) {
            if (pivots[i]) row ^= pivots[i];
            else { pivots[i] = row; ++rank; break; }
        }
    return rank;
}

template<typename T>
void walsh_stages(T* data, int step, int size) {
    for (; step < size; step *= 2)
        for (int base = 0; base < size; base += 2*step)
            for (int i = base; i < base+step; ++i) {
                const int x = data[i], y = data[i+step];
                data[i] = static_cast<T>(x+y);
                data[i+step] = static_cast<T>(x-y);
            }
}

struct Spectrum {
    int weight = 0, at_zero = 0, positive = 0, negative = 0;
};

Spectrum full_walsh(const Polynomial& f, int m) {
    const int N = bit(m), tile_size = bit(m-7), target = bit(m/2);
    Spectrum result;
    std::vector<std::int8_t> data(N);
    for (int t : f) data[t] = 1;

    // Subset transform over F_2, from ANF coefficients to the truth table.
    for (int step = 1; step < N; step *= 2)
        for (int base = 0; base < N; base += 2*step)
            for (int i = base; i < base+step; ++i) data[i+step] ^= data[i];
    for (int x : data) result.weight += x;

    // Start with the seven high bits. For truth values x,y the first
    // butterfly on (-1)^x,(-1)^y gives twice (1-x-y,y-x). Store half
    // exactly, so the next six stages have absolute value at most 64.
    for (int base = 0; base < N; base += 2*tile_size)
        for (int i = base; i < base+tile_size; ++i) {
            const int x = data[i], y = data[i+tile_size];
            data[i] = static_cast<std::int8_t>(1-x-y);
            data[i+tile_size] = static_cast<std::int8_t>(y-x);
        }
    walsh_stages(data.data(),2*tile_size,N);

    // The remaining low-bit transforms act on 128 independent blocks.
    // Even before verifying bentness, each final magnitude is at most 2^28.
    std::vector<int> tile(tile_size);
    for (int base = 0; base < N; base += tile_size) {
        std::copy_n(data.data()+base,tile_size,tile.data());
        walsh_stages(tile.data(),1,tile_size);
        if (base == 0) result.at_zero = 2*tile[0];
        for (int x : tile) {
            result.positive += (2*x == target);
            result.negative += (2*x == -target);
        }
    }
    check(result.at_zero == N-2*result.weight, "inconsistent W(0)");
    check(result.at_zero == target, "unexpected sign of W(0)");
    check(result.positive + result.negative == N, "non-flat Walsh spectrum");
    // The spectrum sums to N since the function vanishes at zero.
    check(result.positive - result.negative == target, "Walsh multiplicities");
    return result;
}

void verify(int n, bool companion) {
    const int q = 2*n-1, m = 4*n;
    const auto f = expand(q,companion);
    check(int(f.size()) == 2*q*(3*q-5), "ANF term count");
    check_paired(f,q,companion);
    const int rank = contraction_rank(f,q);
    const int gamma = 2*rank+2;
    check(gamma == 4*q+(companion ? 4 : 2), "Gamma-rank");
    const auto W = full_walsh(f,m);
    std::cout << "n=" << n << " q=" << q << " m=" << m
              << (companion ? " H_q+K" : " H_q")
              << "  terms=" << f.size() << "  symmetry=OK"
              << "  rank=" << rank << "  Gamma-rank=" << gamma
              << "  weight=" << W.weight << "  W(0)=" << W.at_zero
              << "  #W(+" << bit(m/2) << ")=" << W.positive
              << "  #W(-" << bit(m/2) << ")=" << W.negative << '\n';
}

int main(int argc, char** argv) {
    int first = 2, last = 7;
    if (argc == 2 && std::string(argv[1]).size() == 1 &&
        argv[1][0] >= '2' && argv[1][0] <= '7') {
        first = last = argv[1][0]-'0';
    } else if (argc != 1) {
        std::cerr << "Usage: " << argv[0] << " [n]  (2 <= n <= 7)\n";
        return 2;
    }
    try {
        for (int n = first; n <= last; ++n) {
            verify(n,false);
            if (n >= 3) verify(n,true);
        }
        std::cout << "All checks passed.\n";
    } catch (const std::exception& e) {
        std::cerr << "Check failed: " << e.what() << '\n';
        return 1;
    }
}
