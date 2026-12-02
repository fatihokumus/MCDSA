// gk_test.cpp -- equivalence and validity tests for src/gk.hpp
// (Guha & Khuller 1998, Algorithms I and II).
// Naive references below are written directly from the paper's definitions and
// rescan everything at every step; the CDS check is independent of strict_cds.
// Usage: gk_test [path/to/example15.txt]     exit code 0 on success.
#define main mcdsa_cli_main
#include "../src/mcdsa.cpp"
#undef main
#include "../src/gk.hpp"
#include <set>
#include <stdexcept>

static void require(bool ok, const string& message) {
    if (!ok) throw runtime_error(message);
}

// ---------------- independent CDS check -----------------------------------
static bool is_connected_dominating(const Graph& A, const vector<int>& colors) {
    int n = (int)A.size();
    vector<int> S;
    for (int v = 0; v < n; ++v) if (colors[v] == BLACK) S.push_back(v);
    if (S.empty()) return false;
    for (int v = 0; v < n; ++v) {
        if (colors[v] == BLACK) continue;
        bool dom = false;
        for (int u : A[v]) if (colors[u] == BLACK) { dom = true; break; }
        if (!dom) return false;
    }
    vector<char> vis(n, 0);
    vector<int> st{S[0]};
    vis[S[0]] = 1;
    size_t reached = 1;
    while (!st.empty()) {
        int x = st.back(); st.pop_back();
        for (int y : A[x]) if (colors[y] == BLACK && !vis[y]) { vis[y] = 1; ++reached; st.push_back(y); }
    }
    return reached == S.size();
}

static long long cov_pair=0, cov_single=0, cov_chain2=0, cov_chain1=0, cov_phase2graphs=0;
// ---------------- naive Algorithm I ---------------------------------------
// Sec. 2: start by scanning the max-degree vertex; then each step evaluates
// every single gray u (yield |N_W(u)|) and every pair (u gray, v white, u~v)
// (yield |N_W(u) u N_W(v)|), choosing by (yield desc, single first, u asc,
// v asc).
// This is the main rule of p. 5 ("whichever gives the higher yield"), not the
// p. 6 Remark variant (smaller charge, i.e. single if yield >= pair/2).
static vector<int> naive_tree(const Graph& A) {
    int n = (int)A.size();
    vector<int> c(n, WHITE);
    auto scan = [&](int x) {
        c[x] = BLACK;
        for (int w : A[x]) if (c[w] == WHITE) c[w] = GRAY;
    };
    int s = 0;
    for (int x = 1; x < n; ++x) if (A[x].size() > A[s].size()) s = x;
    scan(s);
    for (;;) {
        bool anyWhite = false;
        for (int x = 0; x < n; ++x) if (c[x] == WHITE) anyWhite = true;
        if (!anyWhite) break;
        // best tuple
        int by = -1, bs = -1, bu = -1, bv = -1;
        auto better = [&](int y, int sgl, int u, int v) {
            if (y != by) return y > by;
            if (sgl != bs) return sgl > bs;
            if (u != bu) return u < bu;
            return v < bv;
        };
        for (int u = 0; u < n; ++u) {
            if (c[u] != GRAY) continue;
            set<int> Wu;
            for (int w : A[u]) if (c[w] == WHITE) Wu.insert(w);
            int y1 = (int)Wu.size();
            if (better(y1, 1, u, -1)) { by = y1; bs = 1; bu = u; bv = -1; }
            for (int v : A[u]) {
                if (c[v] != WHITE) continue;
                set<int> U = Wu;
                for (int w : A[v]) if (c[w] == WHITE) U.insert(w);
                int y2 = (int)U.size();
                if (better(y2, 0, u, v)) { by = y2; bs = 0; bu = u; bv = v; }
            }
        }
        require(by > 0, "naive tree: no positive yield");
        scan(bu);
        if (bs == 0) { scan(bv); ++cov_pair; } else ++cov_single;
    }
    for (int& x : c) if (x != BLACK) x = GRAY;
    return c;
}

// ---------------- naive Algorithm II --------------------------------------
static vector<int> comp_ids(const Graph& A, const vector<int>& c, int& count) {
    int n = (int)A.size();
    vector<int> id(n, -1);
    count = 0;
    for (int s = 0; s < n; ++s) {
        if (c[s] != BLACK || id[s] >= 0) continue;
        vector<int> st{s};
        id[s] = count;
        while (!st.empty()) {
            int x = st.back(); st.pop_back();
            for (int y : A[x]) if (c[y] == BLACK && id[y] < 0) { id[y] = count; st.push_back(y); }
        }
        ++count;
    }
    return id;
}
static int pieces(const Graph& A, const vector<int>& c) {  // white nodes + black components
    int comps = 0;
    comp_ids(A, c, comps);
    int whites = 0;
    for (int x : c) if (x == WHITE) ++whites;
    return whites + comps;
}
static void color_black(const Graph& A, vector<int>& c, int x) {
    c[x] = BLACK;
    for (int w : A[x]) if (c[w] == WHITE) c[w] = GRAY;
}
static vector<int> naive_steiner(const Graph& A) {
    int n = (int)A.size();
    vector<int> c(n, WHITE);
    // Phase 1: max (non-zero) reduction in #pieces, smaller index on ties.
    for (;;) {
        int before = pieces(A, c), best = 0, bx = -1;
        for (int x = 0; x < n; ++x) {
            if (c[x] == BLACK) continue;
            vector<int> d = c;
            color_black(A, d, x);
            int red = before - pieces(A, d);
            if (red > best) { best = red; bx = x; }
        }
        if (bx < 0) break;
        color_black(A, c, bx);
    }
    for (int x : c) require(x != WHITE, "naive steiner: white left after phase 1 (Lemma 3.1)");
    // Phase 2: shortest chain (1 vertex, else 2 vertices), smallest first.
    { int k0 = 0; comp_ids(A, c, k0); if (k0 > 1) ++cov_phase2graphs; }
    for (;;) {
        int k = 0;
        vector<int> id = comp_ids(A, c, k);
        if (k <= 1) break;
        auto adjComps = [&](int x) {
            set<int> s;
            for (int y : A[x]) if (c[y] == BLACK) s.insert(id[y]);
            return s;
        };
        int one = -1;
        for (int x = 0; x < n && one < 0; ++x)
            if (c[x] != BLACK && adjComps(x).size() >= 2) one = x;
        if (one >= 0) { color_black(A, c, one); ++cov_chain1; continue; }
        int bu = -1, bv = -1;
        for (int u = 0; u < n && bu < 0; ++u) {
            if (c[u] == BLACK) continue;
            set<int> su = adjComps(u);
            for (int v : A[u]) {
                if (v <= u || c[v] == BLACK) continue;
                set<int> sv = adjComps(v);
                bool diff = false;
                for (int a : su) for (int b : sv) if (a != b) diff = true;
                if (diff) { bu = u; bv = v; break; }
            }
        }
        require(bu >= 0, "naive steiner: no chain of two vertices found");
        color_black(A, c, bu);
        color_black(A, c, bv);
        ++cov_chain2;
    }
    for (int& x : c) if (x != BLACK) x = GRAY;
    return c;
}

// ---------------- graph generators -----------------------------------------
static Graph from_edges(int n, const vector<pair<int, int>>& E) {
    Graph A(n);
    for (auto& e : E) { A[e.first].push_back(e.second); A[e.second].push_back(e.first); }
    for (auto& a : A) { sort(a.begin(), a.end()); a.erase(unique(a.begin(), a.end()), a.end()); }
    return A;
}
static bool connected(const Graph& A) {
    int n = (int)A.size();
    vector<char> vis(n, 0);
    vector<int> st{0};
    vis[0] = 1;
    int r = 1;
    while (!st.empty()) {
        int x = st.back(); st.pop_back();
        for (int y : A[x]) if (!vis[y]) { vis[y] = 1; ++r; st.push_back(y); }
    }
    return r == n;
}

static long long checks = 0;
static void check_graph(const Graph& A, const string& tag) {
    vector<int> ft = guha_khuller_tree(A), nt = naive_tree(A);
    require(ft == nt, "Algorithm I fast != naive on " + tag);
    require(is_connected_dominating(A, ft), "Algorithm I result is not a CDS on " + tag);
    vector<int> fs = guha_khuller_steiner(A), ns = naive_steiner(A);
    require(fs == ns, "Algorithm II fast != naive on " + tag);
    require(is_connected_dominating(A, fs), "Algorithm II result is not a CDS on " + tag);
    ++checks;
}

int main(int argc, char** argv) {
    try {
        // (b1) all labelled connected graphs on 2..6 vertices
        long long exhaustive = 0;
        for (int n = 2; n <= 6; ++n) {
            vector<pair<int, int>> all;
            for (int i = 0; i < n; ++i) for (int j = i + 1; j < n; ++j) all.push_back({i, j});
            int m = (int)all.size();
            for (long long mask = 0; mask < (1LL << m); ++mask) {
                vector<pair<int, int>> E;
                for (int b = 0; b < m; ++b) if (mask >> b & 1) E.push_back(all[b]);
                Graph A = from_edges(n, E);
                if (!connected(A)) continue;
                check_graph(A, "exhaustive n=" + to_string(n) + " mask=" + to_string(mask));
                ++exhaustive;
            }
        }
        cout << "exhaustive connected labelled graphs (n=2..6): " << exhaustive << " ok\n";
        // (b2) 2000 seeded random connected graphs, 6..80 vertices, mixed densities
        mt19937_64 rng(20260530);
        const double dens[] = {0.0, 0.02, 0.05, 0.1, 0.2, 0.4, 0.7};
        for (int t = 0; t < 2000; ++t) {
            int n = 6 + (int)(rng() % 75);
            double p = dens[t % 7];
            vector<pair<int, int>> E;
            vector<int> perm(n);
            iota(perm.begin(), perm.end(), 0);
            shuffle(perm.begin(), perm.end(), rng);
            for (int i = 1; i < n; ++i) {  // random spanning tree (attachment to random earlier vertex)
                int j = (int)(rng() % i);
                if (t % 5 == 0) j = max(0, i - 1 - (int)(rng() % 3));  // path-like trees
                E.push_back({perm[i], perm[j]});
            }
            uniform_real_distribution<double> U(0, 1);
            for (int i = 0; i < n; ++i) for (int j = i + 1; j < n; ++j) if (U(rng) < p) E.push_back({i, j});
            Graph A = from_edges(n, E);
            require(connected(A), "generator produced disconnected graph");
            check_graph(A, "random t=" + to_string(t));
        }
        cout << "random connected graphs: 2000 ok (total checks " << checks << ")\n";
        // (c) example15
        string ex = argc > 1 ? argv[1] : "examples/example15.txt";
        Graph A = read_edge_list(ex);
        require(!A.empty(), "cannot read " + ex);
        Graph B = prepare_graph(A).graph;
        vector<int> t = guha_khuller_tree(B), s = guha_khuller_steiner(B);
        require(t == naive_tree(B) && s == naive_steiner(B), "example15 mismatch");
        require(is_connected_dominating(B, t) && is_connected_dominating(B, s), "example15 invalid");
        cout << "example15: n=" << B.size() << " guha_khuller_tree=" << count_black(t)
             << " guha_khuller_steiner=" << count_black(s) << "\n";
        cout << "branch coverage: AlgI single scans=" << cov_single << " pair scans=" << cov_pair
             << "; AlgII graphs needing phase 2=" << cov_phase2graphs << " 2-chains=" << cov_chain2
             << " 1-vertex chains=" << cov_chain1 << "\n";
        cout << "ALL TESTS PASSED\n";
        return 0;
    } catch (const exception& e) {
        cerr << "FAILED: " << e.what() << "\n";
        return 1;
    }
}
