// MCDSA: connected dominating set construction with incremental Malatya centrality.
//
// Build:  g++ -O2 -std=c++17 -o mcdsa src/mcdsa.cpp
// Usage:  mcdsa <edge-list> [--ablation=incremental|full-recompute|no-greedy-mc2] [--out=<file>]

#include <algorithm>
#include <chrono>
#include <cmath>
#include <cctype>
#include <cstdint>
#include <deque>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <limits>
#include <numeric>
#include <queue>
#include <random>
#include <string>
#include <tuple>
#include <utility>
#include <vector>

using namespace std;

using Graph = vector<vector<int>>;

// Vertex states during construction.
enum : int { WHITE = 0, GRAY = 1, BLACK = 2 };

// Score weights, Eq. (4).
static double ALPHA = 0.6;                 // weight of the second-order centrality term
static double BETA = 0.7;                  // weight of the pendant bonus
static double NEW_COMP_PENALTY = 3.0;      // penalty for a vertex with no selected neighbor
static double LAMBDA_BASE = 0.5;           // lambda = LAMBDA_BASE * ln(1 + max(1, 2m/n))
static double lambda_eff = 0.5;

// Candidate threshold on the number of uncovered neighbors.
static int MIN_WHITE_START = 2;

// Connection stage.
static int BRIDGE_MAX_ADD = 4000;
static int BRIDGE_MAX_ROUNDS = 10;

// Pruning: after this many seconds the exact connectivity test is replaced by a
// test restricted to the radius-2 neighborhood of the candidate (0 disables).
static double LOCAL_CHECK_SWITCH_SECONDS = 2000.0;
static int LOCAL_CHECK_RADIUS = 2;

// Ablation switches.
static bool RECOMPUTE_ALL_CENTRALITIES = false;

static const int MAX_PRUNE_ROUNDS = 11;

struct ConstructionTrace {
    vector<int> selection_order;
    double construction_seconds = 0.0;
};

static inline double now_seconds() {
    using namespace std::chrono;
    return duration_cast<duration<double>>(steady_clock::now().time_since_epoch()).count();
}

// ---------------------------------------------------------------------------
// Input: one edge per line, "u,v" with one-based vertex identifiers.
// Further comma-separated fields, self-loops and duplicate edges are ignored.
// ---------------------------------------------------------------------------
Graph read_edge_list(const string& path) {
    ifstream fin(path);
    if (!fin) return {};

    vector<pair<int, int>> edges;
    int max_node = 0;
    string line;
    while (getline(fin, line)) {
        while (!line.empty() && isspace((unsigned char)line.back())) line.pop_back();
        size_t p = 0;
        while (p < line.size() && isspace((unsigned char)line[p])) p++;
        if (p >= line.size()) continue;

        size_t c1 = line.find(',', p);
        if (c1 == string::npos) continue;
        size_t c2 = line.find(',', c1 + 1);
        string s1 = line.substr(p, c1 - p);
        string s2 = (c2 == string::npos) ? line.substr(c1 + 1) : line.substr(c1 + 1, c2 - c1 - 1);
        try {
            int u = stoi(s1), v = stoi(s2);
            edges.emplace_back(u, v);
            max_node = max(max_node, max(u, v));
        } catch (...) {
            continue;
        }
    }
    if (max_node == 0) return {};

    int n = max_node;
    Graph adj(n);
    for (auto& e : edges) {
        int u = e.first - 1, v = e.second - 1;
        if (u < 0 || v < 0 || u >= n || v >= n || u == v) continue;
        adj[u].push_back(v);
        adj[v].push_back(u);
    }
    for (auto& nb : adj) {
        sort(nb.begin(), nb.end());
        nb.erase(unique(nb.begin(), nb.end()), nb.end());
    }
    return adj;
}

// ---------------------------------------------------------------------------
// Graph utilities
// ---------------------------------------------------------------------------
bool is_connected(const Graph& A) {
    int n = (int)A.size();
    if (n == 0) return true;
    int root = -1;
    for (int i = 0; i < n; i++) if (!A[i].empty()) { root = i; break; }
    if (root == -1) return false;

    vector<char> vis(n, 0);
    vector<int> st{root};
    vis[root] = 1;
    while (!st.empty()) {
        int u = st.back(); st.pop_back();
        for (int v : A[u]) if (!vis[v]) { vis[v] = 1; st.push_back(v); }
    }
    for (int i = 0; i < n; i++) if (!A[i].empty() && !vis[i]) return false;
    return true;
}

vector<vector<int>> connected_components(const Graph& A) {
    int n = (int)A.size();
    vector<char> vis(n, 0);
    vector<vector<int>> comps;
    for (int i = 0; i < n; i++) {
        if (vis[i]) continue;
        vis[i] = 1;
        vector<int> comp;
        deque<int> q{i};
        while (!q.empty()) {
            int u = q.front(); q.pop_front();
            comp.push_back(u);
            for (int v : A[u]) if (!vis[v]) { vis[v] = 1; q.push_back(v); }
        }
        comps.push_back(std::move(comp));
    }
    return comps;
}

// Induced subgraph on `nodes`, relabelled 0..k-1 in the given order.
Graph induced_subgraph(const Graph& A, const vector<int>& nodes) {
    int k = (int)nodes.size();
    vector<int> idx(A.size(), -1);
    for (int i = 0; i < k; i++) idx[nodes[i]] = i;
    Graph sub(k);
    for (int i = 0; i < k; i++) {
        for (int nb : A[nodes[i]]) if (idx[nb] >= 0) sub[i].push_back(idx[nb]);
        sort(sub[i].begin(), sub[i].end());
        sub[i].erase(unique(sub[i].begin(), sub[i].end()), sub[i].end());
    }
    return sub;
}

// ---------------------------------------------------------------------------
// Malatya centrality
//   a(v)  : number of white neighbors of v
//   M1(v) = a(v) * sum_{u in N(v)} 1/d(u)
//   M2(v) = a(v) / d(v)^2 * sum_{u in N(v)} M1(v)/M1(u)
// ---------------------------------------------------------------------------
static inline int white_degree(const Graph& A, const vector<int>& colors, int i) {
    int s = 0;
    for (int j : A[i]) if (colors[j] == WHITE) s++;
    return s;
}

static inline double malatya_m1(const Graph& A, const vector<int>& D, const vector<int>& WD, int i) {
    int di = D[i];
    if (di == 0) return 0.0;
    double s = 0.0;
    for (int j : A[i]) if (D[j] != 0) s += (double)di / (double)D[j];
    return (s * (double)WD[i]) / (double)di;
}

static inline double malatya_m2(const Graph& A, const vector<int>& D, const vector<int>& WD,
                                const vector<double>& M1, int i) {
    int di = D[i];
    if (di <= 0) return 0.0;
    double mi = M1[i];
    if (mi == 0.0) return 0.0;
    double s = 0.0;
    for (int j : A[i]) if (j != i && M1[j] != 0.0) s += mi / M1[j];
    double d = (double)di;
    return (s * (double)WD[i]) / (d * d);
}

void compute_all_centralities(const Graph& A, const vector<int>& D, const vector<int>& colors,
                              vector<int>& WD, vector<double>& M1, vector<double>& M2) {
    int n = (int)A.size();
    WD.assign(n, 0);
    M1.assign(n, 0.0);
    M2.assign(n, 0.0);
    for (int i = 0; i < n; i++) WD[i] = white_degree(A, colors, i);
    for (int i = 0; i < n; i++) M1[i] = malatya_m1(A, D, WD, i);
    for (int i = 0; i < n; i++) M2[i] = malatya_m2(A, D, WD, M1, i);
}

// Local maintenance after the vertices in `changed` turned from white to non-white.
// a(v) and M1 change only on N(changed); M2 changes only on the closed
// neighborhood of those vertices. Returns the vertices whose M2 may have changed.
vector<int> update_centralities(const Graph& A, const vector<int>& D, const vector<int>& colors,
                                vector<int>& WD, vector<double>& M1, vector<double>& M2,
                                const vector<int>& changed) {
    int n = (int)A.size();
    vector<int> ring1, ring2;
    if (changed.empty()) return ring2;

    vector<char> mark1(n, 0);
    for (int u : changed)
        for (int v : A[u]) if (!mark1[v]) { mark1[v] = 1; ring1.push_back(v); }

    if (!RECOMPUTE_ALL_CENTRALITIES) {
        for (int i : ring1) WD[i] = white_degree(A, colors, i);
        for (int i : ring1) M1[i] = malatya_m1(A, D, WD, i);
    }

    vector<char> mark2(n, 0);
    for (int i : ring1) {
        if (!mark2[i]) { mark2[i] = 1; ring2.push_back(i); }
        for (int j : A[i]) if (!mark2[j]) { mark2[j] = 1; ring2.push_back(j); }
    }

    if (RECOMPUTE_ALL_CENTRALITIES) {
        compute_all_centralities(A, D, colors, WD, M1, M2);
        // ring1 is a subset of ring2, so ring2 covers every refreshed candidate.
        ring2.insert(ring2.begin(), ring1.begin(), ring1.end());
        return ring2;
    }
    for (int i : ring2) M2[i] = malatya_m2(A, D, WD, M1, i);
    ring2.insert(ring2.begin(), ring1.begin(), ring1.end());
    return ring2;
}

// p(v): number of degree-one neighbors of v.
vector<int> pendant_bonus(const Graph& A, const vector<int>& D) {
    vector<int> pb(A.size(), 0);
    for (size_t i = 0; i < A.size(); i++)
        if (D[i] == 1) pb[A[i][0]] += 1;
    return pb;
}

// ---------------------------------------------------------------------------
// Selection score, Eq. (4):
//   s(v) = alpha*M2(v)*(1 + lambda*a(v)) + beta*p(v) + gamma*a(v) + delta*b(v)
//          - NEW_COMP_PENALTY * [b(v) = 0]
// b(v) is the number of selected neighbors of v.
// ---------------------------------------------------------------------------
struct ScoreContext {
    const vector<double>& M2;
    const vector<int>& WD;
    const vector<int>& PB;
    const vector<int>& black_nb;
    double gamma;
    double delta;
};

static inline double score(const ScoreContext& c, int i) {
    double s = ALPHA * (c.M2[i] * (1.0 + lambda_eff * (double)c.WD[i]))
             + BETA * (double)c.PB[i]
             + c.gamma * (double)c.WD[i]
             + c.delta * (double)c.black_nb[i];
    if (c.black_nb[i] == 0) s -= NEW_COMP_PENALTY;
    return s;
}

// Coverage-dependent weights (gamma, delta), Table 1.
static inline pair<double, double> phase_weights(int covered, int n) {
    if (covered < (int)(0.4 * n)) return {1.8, 1.0};
    if (covered < (int)(0.7 * n)) return {1.4, 0.7};
    return {1.1, 0.35};
}

using MaxHeap = priority_queue<pair<double, int>>;

// Lazy max-heap of candidate scores; stale entries are discarded on extraction.
struct CandidateHeap {
    MaxHeap heap;
    vector<double> current;

    void build(const ScoreContext& c, const vector<int>& colors, int min_white) {
        int n = (int)colors.size();
        heap = MaxHeap();
        current.assign(n, 0.0);
        for (int i = 0; i < n; i++) push_if_eligible(c, colors, i, min_white);
    }

    void push_if_eligible(const ScoreContext& c, const vector<int>& colors, int i, int min_white) {
        if (colors[i] == BLACK || c.WD[i] < min_white) return;
        double s = score(c, i);
        current[i] = s;
        heap.push({s, i});
    }

    int pop_best(const vector<int>& colors, const vector<int>& WD, int min_white) {
        while (!heap.empty()) {
            auto [s, i] = heap.top();
            heap.pop();
            if (colors[i] == BLACK || WD[i] < min_white) continue;
            if (fabs(s - current[i]) > 1e-12) continue;
            return i;
        }
        return -1;
    }
};

// Seed vertex: largest M2, ties broken by pendant bonus, then by a seeded random key.
int select_seed(const vector<double>& M2, const vector<int>& colors, const vector<int>& PB,
                mt19937_64& rng) {
    uniform_real_distribution<double> uni(0.0, 1.0);
    int best = -1;
    double b1 = -1e300, b2 = -1e300, b3 = -1e300;
    for (int i = 0; i < (int)colors.size(); i++) {
        if (colors[i] == BLACK) continue;
        double k1 = M2[i], k2 = (double)PB[i], k3 = uni(rng);
        if (k1 > b1) { b1 = k1; b2 = k2; b3 = k3; best = i; }
        else if (k1 == b1) {
            if (k2 > b2) { b2 = k2; b3 = k3; best = i; }
            else if (k2 == b2 && k3 > b3) { b3 = k3; best = i; }
        }
    }
    return best;
}

// Colors u black and its white neighbors gray. Returns the newly covered vertices.
vector<int> select_vertex(int u, const Graph& A, vector<int>& colors, vector<int>& black_nb) {
    vector<int> newly;
    if (colors[u] == WHITE) newly.push_back(u);
    colors[u] = BLACK;
    for (int v : A[u]) {
        black_nb[v] += 1;
        if (colors[v] == WHITE) { colors[v] = GRAY; newly.push_back(v); }
    }
    return newly;
}

int count_black(const vector<int>& colors) {
    int c = 0;
    for (int x : colors) if (x == BLACK) c++;
    return c;
}

// Number of connected components induced by the black vertices.
int count_black_components(const Graph& A, const vector<int>& colors, vector<int>* comp_out = nullptr) {
    int n = (int)A.size();
    vector<int> comp(n, -1);
    int cid = 0;
    for (int v = 0; v < n; v++) {
        if (colors[v] != BLACK || comp[v] != -1) continue;
        vector<int> st{v};
        comp[v] = cid;
        while (!st.empty()) {
            int x = st.back(); st.pop_back();
            for (int y : A[x]) if (colors[y] == BLACK && comp[y] == -1) { comp[y] = cid; st.push_back(y); }
        }
        cid++;
    }
    if (comp_out) *comp_out = std::move(comp);
    return cid;
}

// ---------------------------------------------------------------------------
// Connection stage 1: add non-selected vertices adjacent to at least three,
// then at least two, distinct components of the selected subgraph.
// ---------------------------------------------------------------------------
vector<int> connect_by_bridges(const Graph& A, vector<int> colors, int max_add, int max_rounds) {
    int n = (int)A.size();
    for (int round = 0; round < max_rounds; round++) {
        if (count_black(colors) <= 1) return colors;
        vector<int> comp;
        if (count_black_components(A, colors, &comp) <= 1) return colors;

        auto distinct_components = [&](int w, int cap) {
            int hits[4], h = 0;
            for (int nb : A[w]) {
                int c = comp[nb];
                if (c == -1) continue;
                bool seen = false;
                for (int t = 0; t < h; t++) if (hits[t] == c) { seen = true; break; }
                if (!seen) { hits[h++] = c; if (h >= cap) break; }
            }
            return h;
        };

        // Candidates sorted by (more components, higher degree, smaller index).
        vector<tuple<int, int, int>> strong, weak;
        for (int w = 0; w < n; w++) {
            if (colors[w] == BLACK) continue;
            int h = distinct_components(w, 4);
            if (h >= 3) strong.emplace_back(-h, -(int)A[w].size(), w);
            else if (h == 2) weak.emplace_back(-h, -(int)A[w].size(), w);
        }

        int added = 0;
        auto add_from = [&](vector<tuple<int, int, int>>& cand, int min_hits) {
            sort(cand.begin(), cand.end());
            for (auto& t : cand) {
                if (added >= max_add) break;
                int w = get<2>(t);
                if (colors[w] == BLACK) continue;
                if (distinct_components(w, min_hits) < min_hits) continue;
                colors[w] = BLACK;
                added++;
            }
        };
        if (!strong.empty()) add_from(strong, 3);
        if (added < max_add && !weak.empty()) add_from(weak, 2);
        if (added == 0) return colors;
        cout << "  bridge round " << (round + 1) << ": " << added << " vertices added\n";
    }
    return colors;
}

// ---------------------------------------------------------------------------
// Connection stage 2: multi-source BFS from all selected vertices; when two
// search regions meet for the first time (union-find), both BFS paths are added.
// ---------------------------------------------------------------------------
struct DisjointSets {
    vector<int> p, r;
    explicit DisjointSets(int n) : p(n), r(n, 0) { iota(p.begin(), p.end(), 0); }
    int find(int x) {
        while (p[x] != x) { p[x] = p[p[x]]; x = p[x]; }
        return x;
    }
    bool unite(int a, int b) {
        a = find(a); b = find(b);
        if (a == b) return false;
        if (r[a] < r[b]) swap(a, b);
        p[b] = a;
        if (r[a] == r[b]) r[a]++;
        return true;
    }
};

vector<int> connect_by_multisource_bfs(const Graph& A, vector<int> colors) {
    int n = (int)A.size();
    if (count_black(colors) <= 1) return colors;

    DisjointSets ds(n);
    vector<int> owner(n, -1), parent(n, -1);
    deque<int> q;
    for (int s = 0; s < n; s++)
        if (colors[s] == BLACK) { owner[s] = s; q.push_back(s); }

    auto add_path = [&](int v) {
        while (v != -1 && colors[v] != BLACK) { colors[v] = BLACK; v = parent[v]; }
    };

    while (!q.empty()) {
        int x = q.front(); q.pop_front();
        for (int y : A[x]) {
            if (owner[y] == -1) {
                owner[y] = owner[x];
                parent[y] = x;
                q.push_back(y);
            } else if (owner[y] != owner[x] && ds.unite(owner[x], owner[y])) {
                add_path(x);
                add_path(y);
            }
        }
    }
    return colors;
}

// ---------------------------------------------------------------------------
// Pruning
// ---------------------------------------------------------------------------
struct PruneState {
    vector<char> in_set;
    vector<int> set_deg;     // number of neighbors in the set
    vector<int> dom_count;   // number of set vertices in the closed neighborhood
};

PruneState build_prune_state(const Graph& A, const vector<int>& colors) {
    int n = (int)A.size();
    PruneState s{vector<char>(n, 0), vector<int>(n, 0), vector<int>(n, 0)};
    for (int v = 0; v < n; v++) if (colors[v] == BLACK) s.in_set[v] = 1;
    for (int v = 0; v < n; v++) {
        if (!s.in_set[v]) continue;
        for (int u : A[v]) if (s.in_set[u]) s.set_deg[v]++;
        s.dom_count[v] += 1;
        for (int u : A[v]) s.dom_count[u] += 1;
    }
    return s;
}

// Removing v keeps the set dominating iff every vertex in N[v] stays covered.
static inline bool removal_keeps_domination(const Graph& A, const PruneState& s, int v) {
    if (s.dom_count[v] <= 1) return false;
    for (int u : A[v]) if (s.dom_count[u] <= 1) return false;
    return true;
}

// Exact test: the set neighbors of v remain connected in the set without v.
bool neighbors_connected_exact(const Graph& A, const vector<char>& in_set, int v) {
    static vector<int> seen, target, q;
    static int stamp = 1;
    if (seen.size() != in_set.size()) { seen.assign(in_set.size(), 0); target.assign(in_set.size(), 0); }
    if (stamp == numeric_limits<int>::max()) {
        fill(seen.begin(), seen.end(), 0); fill(target.begin(), target.end(), 0); stamp = 1;
    }

    vector<int> nb;
    for (int u : A[v]) if (in_set[u]) nb.push_back(u);
    if (nb.size() <= 1) return true;
    if (nb.size() == 2 && binary_search(A[nb[0]].begin(), A[nb[0]].end(), nb[1])) return true;

    int cur = stamp++;
    for (size_t i = 1; i < nb.size(); i++) target[nb[i]] = cur;
    int remaining = (int)nb.size() - 1;
    q.clear();
    q.push_back(nb[0]);
    seen[nb[0]] = cur;
    for (size_t qi = 0; qi < q.size() && remaining > 0; qi++) {
        for (int y : A[q[qi]]) {
            if (y == v || !in_set[y] || seen[y] == cur) continue;
            seen[y] = cur;
            q.push_back(y);
            if (target[y] == cur) { target[y] = 0; if (--remaining == 0) break; }
        }
    }
    return remaining == 0;
}

// Conservative test restricted to set vertices within distance LOCAL_CHECK_RADIUS of v.
bool neighbors_connected_local(const Graph& A, const vector<char>& in_set, int v) {
    static vector<int> mark, seen, target, q, nb;
    static int stamp = 1;
    int n = (int)in_set.size();
    if ((int)mark.size() != n) { mark.assign(n, 0); seen.assign(n, 0); target.assign(n, 0); }
    if (stamp >= numeric_limits<int>::max() - 2) {
        fill(mark.begin(), mark.end(), 0); fill(seen.begin(), seen.end(), 0);
        fill(target.begin(), target.end(), 0); stamp = 1;
    }

    nb.clear();
    for (int u : A[v]) if (in_set[u]) nb.push_back(u);
    if (nb.size() <= 1) return true;
    if (nb.size() == 2 && binary_search(A[nb[0]].begin(), A[nb[0]].end(), nb[1])) return true;

    int cur = stamp++;
    for (int u : nb) mark[u] = cur;
    for (size_t i = 1; i < nb.size(); i++) target[nb[i]] = cur;
    if (LOCAL_CHECK_RADIUS >= 2)
        for (int u : nb)
            for (int w : A[u]) if (w != v && in_set[w]) mark[w] = cur;

    q.clear();
    q.push_back(nb[0]);
    seen[nb[0]] = cur;
    int remaining = (int)nb.size() - 1;
    for (size_t qi = 0; qi < q.size() && remaining > 0; qi++) {
        for (int y : A[q[qi]]) {
            if (mark[y] != cur || seen[y] == cur) continue;
            seen[y] = cur;
            q.push_back(y);
            if (target[y] == cur) { target[y] = 0; if (--remaining == 0) return true; }
        }
    }
    return remaining == 0;
}

static inline bool removal_keeps_connectivity(const Graph& A, const vector<char>& in_set, int v,
                                              double t_start) {
    if (LOCAL_CHECK_SWITCH_SECONDS > 0.0 && now_seconds() - t_start >= LOCAL_CHECK_SWITCH_SECONDS)
        return neighbors_connected_local(A, in_set, v);
    return neighbors_connected_exact(A, in_set, v);
}

static inline void remove_from_set(const Graph& A, PruneState& s, int v) {
    s.in_set[v] = 0;
    s.dom_count[v] -= 1;
    for (int u : A[v]) {
        s.dom_count[u] -= 1;
        if (s.in_set[u]) s.set_deg[u] -= 1;
    }
}

// Removes redundant connectors added by the BFS stage, in insertion order.
vector<int> prune_connectors(const Graph& A, const vector<int>& colors, const vector<int>& added) {
    if (added.empty()) return colors;
    int n = (int)A.size();
    vector<char> cand(n, 0);
    for (int v : added) cand[v] = 1;
    PruneState s = build_prune_state(A, colors);
    double t0 = now_seconds();

    deque<int> q;
    for (int v : added) if (s.in_set[v]) q.push_back(v);
    int removed = 0;
    while (!q.empty()) {
        int v = q.front(); q.pop_front();
        if (!s.in_set[v] || !cand[v]) continue;
        if (!removal_keeps_domination(A, s, v)) continue;
        if (!removal_keeps_connectivity(A, s.in_set, v, t0)) continue;
        remove_from_set(A, s, v);
        removed++;
        for (int u : A[v]) if (s.in_set[u] && cand[u]) q.push_back(u);
    }

    vector<int> out = colors;
    for (int v : added) if (colors[v] == BLACK && !s.in_set[v]) out[v] = GRAY;
    cout << "  connector pruning: " << removed << " vertices removed\n";
    return out;
}

// Removes redundant vertices from the whole set; candidates are visited in
// bands of set degree 1, 2 and >= 3, repeated until a round removes nothing.
vector<int> prune_set(const Graph& A, const vector<int>& colors) {
    int n = (int)A.size();
    PruneState s = build_prune_state(A, colors);
    double t0 = now_seconds();
    auto band = [](int d) { return d >= 3 ? 3 : d; };

    int total = 0;
    for (int round = 0; round < MAX_PRUNE_ROUNDS; round++) {
        int removed = 0;
        deque<pair<int, int>> q;
        for (int v = 0; v < n; v++)
            if (s.in_set[v] && s.set_deg[v] >= 1) q.push_back({v, band(s.set_deg[v])});

        while (!q.empty()) {
            auto [v, b] = q.front(); q.pop_front();
            if (!s.in_set[v] || band(s.set_deg[v]) != b || s.set_deg[v] == 0) continue;
            if (!removal_keeps_domination(A, s, v)) continue;
            if (!removal_keeps_connectivity(A, s.in_set, v, t0)) continue;
            remove_from_set(A, s, v);
            removed++;
            for (int u : A[v])
                if (s.in_set[u] && s.set_deg[u] >= 1) q.push_back({u, band(s.set_deg[u])});
        }
        total += removed;
        cout << "  pruning round " << (round + 1) << ": " << removed << " vertices removed\n";
        if (removed == 0) break;
    }

    vector<int> out = colors;
    for (int v = 0; v < n; v++) if (colors[v] == BLACK && !s.in_set[v]) out[v] = GRAY;
    cout << "  pruning: " << total << " vertices removed\n";
    return out;
}

// ---------------------------------------------------------------------------
// MCDSA on a connected graph. Returns the CDS as one-based vertex identifiers.
// ---------------------------------------------------------------------------
vector<int> mcdsa(const Graph& A, uint64_t seed, ConstructionTrace* trace) {
    int n = (int)A.size();
    long long m = 0;
    for (auto& nb : A) m += (long long)nb.size();
    m /= 2;
    lambda_eff = LAMBDA_BASE * log1p(max(1.0, 2.0 * (double)m / (double)n));

    cout << "graph: n=" << n << ", m=" << m << ", connected=" << (is_connected(A) ? "yes" : "no") << "\n";

    vector<int> D(n);
    for (int i = 0; i < n; i++) D[i] = (int)A[i].size();
    vector<int> PB = pendant_bonus(A, D);
    vector<int> colors(n, WHITE), black_nb(n, 0);

    double t0 = now_seconds();
    vector<int> WD;
    vector<double> M1, M2;
    compute_all_centralities(A, D, colors, WD, M1, M2);

    // Stage 1: dominating set.
    mt19937_64 rng(seed);
    int covered = 0;
    int s0 = select_seed(M2, colors, PB, rng);
    if (s0 >= 0) {
        if (trace) trace->selection_order.push_back(s0 + 1);
        auto newly = select_vertex(s0, A, colors, black_nb);
        covered += (int)newly.size();
        update_centralities(A, D, colors, WD, M1, M2, newly);
    }

    int min_white = max(1, MIN_WHITE_START);
    auto w = phase_weights(covered, n);
    ScoreContext ctx{M2, WD, PB, black_nb, w.first, w.second};
    CandidateHeap heap;
    heap.build(ctx, colors, min_white);

    while (covered < n) {
        int u = heap.pop_best(colors, WD, min_white);
        if (u < 0 && min_white > 1) {
            min_white = 1;
            heap.build(ctx, colors, min_white);
            u = heap.pop_best(colors, WD, min_white);
        }
        if (u < 0) {
            cout << "no eligible candidate left before full coverage\n";
            break;
        }

        if (trace) trace->selection_order.push_back(u + 1);
        auto newly = select_vertex(u, A, colors, black_nb);
        covered += (int)newly.size();
        w = phase_weights(covered, n);
        ctx.gamma = w.first;
        ctx.delta = w.second;

        vector<int> affected = update_centralities(A, D, colors, WD, M1, M2, newly);
        vector<char> mark(n, 0);
        auto refresh = [&](const vector<int>& vs) {
            for (int x : vs) if (!mark[x]) { mark[x] = 1; heap.push_if_eligible(ctx, colors, x, min_white); }
        };
        refresh(newly);
        refresh(affected);
    }
    if (trace) trace->construction_seconds = now_seconds() - t0;

    cout << "dominating set: size=" << count_black(colors)
         << ", components=" << count_black_components(A, colors) << "\n";

    // Stage 2: connection.
    if (BRIDGE_MAX_ADD > 0 && BRIDGE_MAX_ROUNDS > 0)
        colors = connect_by_bridges(A, colors, BRIDGE_MAX_ADD, BRIDGE_MAX_ROUNDS);
    cout << "after bridges: size=" << count_black(colors)
         << ", components=" << count_black_components(A, colors) << "\n";

    vector<char> before(n, 0);
    for (int i = 0; i < n; i++) if (colors[i] == BLACK) before[i] = 1;
    colors = connect_by_multisource_bfs(A, colors);
    vector<int> added;
    for (int i = 0; i < n; i++) if (colors[i] == BLACK && !before[i]) added.push_back(i);
    cout << "after BFS connection: size=" << count_black(colors) << " (" << added.size() << " connectors)\n";

    // Stage 3: pruning.
    colors = prune_connectors(A, colors, added);
    colors = prune_set(A, colors);

    vector<int> cds;
    for (int i = 0; i < n; i++) if (colors[i] == BLACK) cds.push_back(i + 1);
    cout << "CDS size=" << cds.size() << ", time=" << fixed << setprecision(6)
         << (now_seconds() - t0) << " s\n";
    return cds;
}

// Reads the graph, removes isolated vertices and solves the largest connected
// component. Returns one-based identifiers of the input graph.
vector<int> solve_file(const string& path, uint64_t seed, ConstructionTrace* trace) {
    Graph A = read_edge_list(path);
    if (A.empty()) { cerr << "cannot read graph: " << path << "\n"; return {}; }

    vector<int> non_isolated;
    for (int i = 0; i < (int)A.size(); i++) if (!A[i].empty()) non_isolated.push_back(i);
    if (non_isolated.empty()) return {};
    if (non_isolated.size() < A.size())
        cout << "isolated vertices ignored: " << (A.size() - non_isolated.size()) << "\n";

    Graph B = induced_subgraph(A, non_isolated);
    auto comps = connected_components(B);
    vector<int> map_back = non_isolated;
    if (comps.size() > 1) {
        size_t best = 0;
        for (size_t i = 1; i < comps.size(); i++) if (comps[i].size() > comps[best].size()) best = i;
        cout << "graph has " << comps.size() << " components; solving the largest ("
             << comps[best].size() << " vertices)\n";
        B = induced_subgraph(B, comps[best]);
        map_back.clear();
        for (int x : comps[best]) map_back.push_back(non_isolated[x]);
    }

    vector<int> local = mcdsa(B, seed, trace);
    vector<int> cds;
    for (int x : local) cds.push_back(map_back[x - 1] + 1);
    return cds;
}

// ---------------------------------------------------------------------------
// Validation on the input graph (largest component when the graph is disconnected).
// ---------------------------------------------------------------------------
bool is_dominating(const Graph& A, const vector<int>& cds) {
    int n = (int)A.size();
    vector<char> in(n, 0);
    for (int x : cds) if (x >= 1 && x <= n) in[x - 1] = 1;
    if (cds.empty()) {
        for (int i = 0; i < n; i++) if (!A[i].empty()) return false;
        return true;
    }
    vector<int> comp(n, -1);
    int c = 0;
    for (int i = 0; i < n; i++) {
        if (A[i].empty() || comp[i] != -1) continue;
        deque<int> q{i};
        comp[i] = c;
        while (!q.empty()) {
            int u = q.front(); q.pop_front();
            for (int v : A[u]) if (comp[v] == -1) { comp[v] = c; q.push_back(v); }
        }
        c++;
    }
    vector<char> has(c, 0);
    for (int u = 0; u < n; u++) if (in[u] && comp[u] >= 0) has[comp[u]] = 1;
    for (int u = 0; u < n; u++) {
        if (A[u].empty() || !has[comp[u]] || in[u]) continue;
        bool dom = false;
        for (int v : A[u]) if (in[v]) { dom = true; break; }
        if (!dom) return false;
    }
    return true;
}

bool is_connected_set(const Graph& A, const vector<int>& cds) {
    int n = (int)A.size();
    vector<char> in(n, 0), vis(n, 0);
    for (int x : cds) if (x >= 1 && x <= n) in[x - 1] = 1;
    if (cds.empty()) return false;
    vector<int> st{cds[0] - 1};
    vis[cds[0] - 1] = 1;
    while (!st.empty()) {
        int u = st.back(); st.pop_back();
        for (int v : A[u]) if (in[v] && !vis[v]) { vis[v] = 1; st.push_back(v); }
    }
    for (int i = 0; i < n; i++) if (in[i] && !vis[i]) return false;
    return true;
}

int main(int argc, char** argv) {
    ios::sync_with_stdio(false);
    if (argc < 2) {
        cerr << "usage: " << argv[0]
             << " <edge-list> [--ablation=incremental|full-recompute|no-greedy-mc2] [--out=<file>]\n";
        return 1;
    }
    string path = argv[1], out_path;
    ConstructionTrace trace;
    ConstructionTrace* trace_ptr = nullptr;

    for (int k = 2; k < argc; k++) {
        string arg = argv[k];
        if (arg.rfind("--out=", 0) == 0) {
            out_path = arg.substr(6);
        } else if (arg.rfind("--ablation=", 0) == 0) {
            string mode = arg.substr(11);
            if (mode == "full-recompute") RECOMPUTE_ALL_CENTRALITIES = true;
            else if (mode == "no-greedy-mc2") ALPHA = 0.0;
            else if (mode != "incremental") { cerr << "unknown ablation mode: " << mode << "\n"; return 2; }
            trace_ptr = &trace;
            // Controlled runs use the exact connectivity test throughout.
            LOCAL_CHECK_SWITCH_SECONDS = 0.0;
        } else {
            cerr << "unknown option: " << arg << "\n";
            return 2;
        }
    }

    vector<int> cds = solve_file(path, 42, trace_ptr);
    Graph A = read_edge_list(path);
    cout << "dominating: " << (is_dominating(A, cds) ? "true" : "false") << "\n";
    cout << "connected: " << (is_connected_set(A, cds) ? "true" : "false") << "\n";

    if (trace_ptr) {
        cout << "CONSTRUCTION_SECONDS " << fixed << setprecision(9) << trace.construction_seconds << "\n";
        cout << "SELECTION_ORDER";
        for (int v : trace.selection_order) cout << ' ' << v;
        cout << "\n";
    }
    cout << "FINAL_CDS";
    for (int v : cds) cout << ' ' << v;
    cout << "\n";

    if (!out_path.empty()) {
        ofstream fout(out_path);
        for (int v : cds) fout << v << "\n";
    }
    return 0;
}
