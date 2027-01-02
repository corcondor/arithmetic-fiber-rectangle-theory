// Exhaustive finite check of the simultaneous signed cycle statement for n=6..8.
// Build and run: c++ -std=c++17 -O3 check.cpp -o check && ./check
// No nonstandard libraries, randomness, isomorphism package or input data.
//
// Sorting vertices by nondecreasing complement degree preserves the claim.
// We keep ALL graphs with this ordering, including copies from tie permutations.
// The bound on complement degree is exactly minimum degree >= 4 in G.
//
// To refute the claim a signing must make every admissible cycle negative.
// One such constraint per cycle is <edge mask, signing> = 1 over F_2.
// Stop at an inconsistent row, independently re-XOR its original constraints
// to check that an odd number of these masks sums to zero.
#include <array>
#include <cstdint>
#include <cstdlib>
#include <iostream>
#include <vector>

namespace {
using Mask = std::uint32_t;
constexpr int N = 8, M = N * (N - 1) / 2;
using Graph = std::array<Mask, N>;
constexpr Mask bit(int i) { return Mask(1) << i; }

int pop(Mask s) {
    int k = 0;
    for (; s; s &= s - 1) ++k;
    return k;
}

bool connected(const Graph& g, Mask active) {
    if (!active) return false;
    Mask seen = active & -active;
    while (true) {
        Mask reach = seen;
        for (int i = 0; i < N; ++i)
            if (seen & bit(i)) reach |= g[i] & active;
        if (reach == seen) return seen == active;
        seen = reach;
    }
}

struct Cycle {
    Mask vertices = 0, edges = 0;
    Graph neighbors{};
};

struct Basis {
    std::array<Mask, M> rows{}, sources{};
    std::array<Mask, M+1> originals{};
    int rank = 0;
    // Return zero while consistent. Otherwise return the size of a witness.
    int add(Mask original) {
        Mask row = original, trace = bit(rank);
        originals[rank] = original;
        for (int j = 0; j < M; ++j) {
            if (!(row & bit(j))) continue;
            if (!rows[j]) {
                rows[j] = row;
                sources[j] = trace;
                ++rank;
                return 0;
            }
            row ^= rows[j];
            trace ^= sources[j];
        }
        const int count = pop(trace);
        if (count % 2 == 0) return 0;
        Mask sum = 0;
        for (int j = 0; j <= rank; ++j)
            if (trace & bit(j)) sum ^= originals[j];
        if (sum != 0 || count < 3) {
            std::cerr << "Invalid XOR certificate\n";
            std::exit(2);
        }
        return count;
    }
};

struct Check {
    const int n;
    const Mask all;
    std::array<std::array<Mask, N>, N> edge{};
    Graph complement{};
    std::vector<Cycle> cycles;
    std::uint64_t ordered = 0, eligible = 0, certified = 0;
    int max_length_used = 0, max_witness = 0;
    explicit Check(int order) : n(order), all(bit(n)-1) {
        int m = 0;
        for (int i = 0; i < n; ++i)
            for (int j = i+1; j < n; ++j)
                edge[i][j] = edge[j][i] = bit(m++);
        // Enumerate simple cycles of K_n once. Start at the minimum
        // vertex, and distinguish one direction by comparing its neighbors.
        // A spanning cycle would have empty vertex complement.
        for (int len = 3; len < n; ++len)
            for (int s = 0; s < n; ++s)
                extend(len, s, s, bit(s), Cycle{});
    }

    void link(Cycle& c, int i, int j) const {
        c.edges |= edge[i][j];
        c.neighbors[i] |= bit(j);
        c.neighbors[j] |= bit(i);
    }

    void extend(int len, int start, int last, Mask seen, Cycle c) {
        if (pop(seen) == len) {
            if (c.neighbors[start] < bit(last)) {
                link(c, last, start);
                c.vertices = seen;
                cycles.push_back(c);
            }
            return;
        }
        for (int v = start+1; v < n; ++v) if (!(seen & bit(v))) {
            Cycle next = c;
            link(next, last, v);
            extend(len, start, v, seen | bit(v), next);
        }
    }

    bool admissible(const Graph& g, const Cycle& c) const {
        if (!connected(g, all ^ c.vertices)) return false;
        Graph h{};
        for (int i = 0; i < n; ++i) h[i] = g[i] & ~c.neighbors[i];
        // A triangle of chords is precisely a triangle in h[V(C)].
        for (int i = 0; i < n; ++i) if (c.vertices & bit(i))
            for (int j = i+1; j < n; ++j)
                if ((c.vertices & h[i] & bit(j)) &&
                    (c.vertices & h[i] & h[j])) return false;
        for (int i = 0; i < n; ++i)
            if (!connected(h, all ^ bit(i))) return false;
        return true;
    }

    void test() {
        ++ordered;
        Graph g{};
        Mask absent = 0;
        for (int i = 0; i < n; ++i) {
            g[i] = all & ~(complement[i] | bit(i));
            for (int j = i+1; j < n; ++j)
                if (complement[i] & bit(j)) absent |= edge[i][j];
        }
        // For n >= 6, connectivity after every two deletions implies
        // connectivity after zero or one deletion as well.
        for (int i = 0; i < n; ++i) for (int j = i+1; j < n; ++j)
            if (!connected(g, all ^ bit(i) ^ bit(j))) return;
        ++eligible;
        Basis basis;
        for (const Cycle& c : cycles) {
            if ((absent & c.edges) || !admissible(g, c)) continue;
            int w = basis.add(c.edges);
            if (w) {
                ++certified;
                if (w > max_witness) max_witness = w;
                const int length = pop(c.vertices);
                if (length > max_length_used) max_length_used = length;
                return;
            }
        }
        std::cerr << "Counterexample candidate: n=" << n << " missing edges";
        for (int i = 0; i < n; ++i) for (int j = i+1; j < n; ++j)
            if (complement[i] & bit(j)) std::cerr << ' ' << i << '-' << j;
        std::cerr << '\n';
        std::exit(1);
    }

    // Decide each edge i--j with i<j exactly once. At the end of row i,
    // degree(i) is final. Only then enforce its ordering against degree(i-1).
    void generate(int i, int j) {
        if (i == n) { test(); return; }
        if (j >= n) {
            if (!i || pop(complement[i-1]) <= pop(complement[i]))
                generate(i+1, i+2);
            return;
        }
        generate(i, j+1);
        if (pop(complement[i]) < n-5 && pop(complement[j]) < n-5) {
            complement[i] |= bit(j);
            complement[j] |= bit(i);
            generate(i, j+1);
            complement[i] ^= bit(j);
            complement[j] ^= bit(i);
        }
    }

    void run() {
        generate(0, 1);
        std::cout << "n=" << n << " ordered=" << ordered
                  << " eligible=" << eligible << " certified=" << certified
                  << " max_length_used=" << max_length_used
                  << " max_witness_size=" << max_witness << '\n';
    }
};
}

int main() {
    for (int n = 6; n <= 8; ++n) Check(n).run();
}
