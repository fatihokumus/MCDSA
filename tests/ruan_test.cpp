// Tests for src/ruan.hpp (Ruan et al., TCS 329 (2004) 325-330).
// (a) naive reference written directly from the paper's definitions: at every
//     step f(C u {v}) = p + q is recomputed from scratch for every v not in C;
// (b) all labelled connected graphs on 2..6 vertices and 2000 seeded random
//     connected graphs (6..80 vertices, mixed densities): identical sets, and
//     an independent CDS check (domination + BFS connectivity of G[C]);
// (c) cardinalities on example15 (raw and after prune_set, exact mode).
// Exit code 0 on success.
#define main mcdsa_cli_main
#include "../src/mcdsa.cpp"
#undef main
#include "../src/ruan.hpp"
#include <sstream>
#include <stdexcept>
#include <set>
#include <climits>

static void require(bool ok, const string& message) { if (!ok) throw runtime_error(message); }

// p(S): components of G[S]; p(empty) = 0.
static int p_of(const Graph& g, const vector<char>& in) {
    int n = g.size(), comps = 0; vector<char> seen(n, 0);
    for (int s = 0; s < n; ++s) if (in[s] && !seen[s]) {
        ++comps; vector<int> st{s}; seen[s] = 1;
        while (!st.empty()) { int v = st.back(); st.pop_back();
            for (int u : g[v]) if (in[u] && !seen[u]) { seen[u] = 1; st.push_back(u); } }
    }
    return comps;
}
// q(S): components of (V, D(S)), D(S) = edges with an endpoint in S.
static int q_of(const Graph& g, const vector<char>& in) {
    int n = g.size(), comps = 0; vector<char> seen(n, 0);
    for (int s = 0; s < n; ++s) if (!seen[s]) {
        ++comps; vector<int> st{s}; seen[s] = 1;
        while (!st.empty()) { int v = st.back(); st.pop_back();
            for (int u : g[v]) if ((in[u] || in[v]) && !seen[u]) { seen[u] = 1; st.push_back(u); } }
    }
    return comps;
}
static long long nonpositive_steps = 0;
// Greedy Algorithm A with full rescans; ties -> smaller index; stop at p = q = 1.
static vector<int> ruan_reference(const Graph& g) {
    int n = g.size(); vector<char> in(n, 0); vector<int> out(n, GRAY);
    for (;;) {
        int p = p_of(g, in), q = q_of(g, in), f = p + q;
        bool nonempty = count(in.begin(), in.end(), 1) > 0;
        if (nonempty) require((f == 2) == (p == 1 && q == 1), "f==2 <=> p=q=1 violated");
        if (p == 1 && q == 1) break;
        int best = -1, bestGain = INT_MIN;
        for (int v = 0; v < n; ++v) if (!in[v]) {
            in[v] = 1; int g2 = f - (p_of(g, in) + q_of(g, in)); in[v] = 0;
            if (g2 > bestGain) { bestGain = g2; best = v; }
        }
        if (bestGain <= 0 && nonempty) ++nonpositive_steps;
        in[best] = 1;
    }
    for (int v = 0; v < n; ++v) if (in[v]) out[v] = BLACK;
    return out;
}
// Independent validity check (does not use strict_cds).
static bool valid_cds(const Graph& g, const vector<int>& c) {
    int n = g.size(); if ((int)c.size() != n) return false;
    vector<char> dom(n, 0); int first = -1, k = 0;
    for (int v = 0; v < n; ++v) if (c[v] == BLACK) { dom[v] = 1; for (int u : g[v]) dom[u] = 1; first = v; ++k; }
    else if (c[v] != GRAY) return false;
    for (int v = 0; v < n; ++v) if (!dom[v]) return false;
    if (first < 0) return false;
    vector<char> seen(n, 0); vector<int> st{first}; seen[first] = 1; int r = 1;
    while (!st.empty()) { int v = st.back(); st.pop_back();
        for (int u : g[v]) if (c[u] == BLACK && !seen[u]) { seen[u] = 1; ++r; st.push_back(u); } }
    return r == k;
}
static bool connected_graph(const Graph& g) {
    vector<char> in(g.size(), 1); return p_of(g, in) == 1;
}
static void normalize(Graph& g) { for (auto& a : g) { sort(a.begin(), a.end()); a.erase(unique(a.begin(), a.end()), a.end()); } }
struct NullBuffer : streambuf { int overflow(int ch) override { return traits_type::not_eof(ch); } };

int main() {
    NullBuffer buffer; auto original = cout.rdbuf(&buffer);
    size_t exhaustive = 0, randoms = 0; long long sum_n = 0;
    try {
        LOCAL_CHECK_SWITCH_SECONDS = 0;
        for (int n = 2; n <= 6; ++n) {
            unsigned ec = n * (n - 1) / 2;
            for (unsigned bits = 0; bits < (1u << ec); ++bits) {
                Graph g(n); unsigned k = 0;
                for (int v = 0; v < n; ++v) for (int u = v + 1; u < n; ++u, ++k)
                    if (bits & (1u << k)) { g[v].push_back(u); g[u].push_back(v); }
                if (!connected_graph(g)) continue;
                auto fast = ruan_greedy(g), ref = ruan_reference(g);
                require(fast == ref, "mismatch on exhaustive graph n=" + to_string(n) + " bits=" + to_string(bits));
                require(valid_cds(g, fast), "invalid CDS on exhaustive graph");
                ++exhaustive;
            }
        }
        mt19937_64 rng(20041213);
        const double dens[] = {0.0, 0.01, 0.03, 0.06, 0.1, 0.2, 0.35, 0.6};
        for (int t = 0; t < 2000; ++t) {
            int n = 6 + (int)(rng() % 75);
            double d = dens[t % 8];
            Graph g(n);
            vector<int> perm(n); iota(perm.begin(), perm.end(), 0); shuffle(perm.begin(), perm.end(), rng);
            for (int i = 1; i < n; ++i) {    // random tree (or path-like for t%3==0)
                int j = (t % 3 == 0) ? i - 1 : (int)(rng() % i);
                g[perm[i]].push_back(perm[j]); g[perm[j]].push_back(perm[i]);
            }
            uniform_real_distribution<double> U(0, 1);
            for (int v = 0; v < n; ++v) for (int u = v + 1; u < n; ++u)
                if (U(rng) < d) { g[v].push_back(u); g[u].push_back(v); }
            normalize(g);
            auto fast = ruan_greedy(g), ref = ruan_reference(g);
            require(fast == ref, "mismatch on random graph t=" + to_string(t));
            require(valid_cds(g, fast), "invalid CDS on random graph");
            ++randoms; sum_n += n;
        }
        Graph raw = read_edge_list("examples/example15.txt");
        require(!raw.empty(), "cannot read example15.txt");
        auto prep = prepare_graph(raw);
        auto c = ruan_greedy(prep.graph);
        require(c == ruan_reference(prep.graph), "mismatch on example15");
        require(valid_cds(prep.graph, c), "invalid on example15");
        int raw_size = count_black(c);
        auto pruned = prune_set(prep.graph, c);
        require(valid_cds(prep.graph, pruned), "pruned invalid on example15");
        cout.rdbuf(original);
        cout << "exhaustive connected graphs (n=2..6): " << exhaustive << " identical+valid\n";
        cout << "random connected graphs: " << randoms << " identical+valid (mean n=" << (double)sum_n / randoms << ")\n";
        cout << "reference steps with non-positive best gain (C nonempty): " << nonpositive_steps << "\n";
        cout << "example15: n=" << prep.graph.size() << " ruan_greedy=" << raw_size
             << " after prune_set=" << count_black(pruned) << "\n";
        cout << "ALL TESTS PASSED\n";
        return 0;
    } catch (const exception& e) {
        cout.rdbuf(original);
        cout << "FAILED: " << e.what() << "\n";
        return 1;
    }
}
