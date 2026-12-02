// MCDSA: connected dominating set construction with incremental first-order Malatya centrality.
//
// Build:  g++ -O2 -std=c++17 -o mcdsa src/mcdsa.cpp
// Usage:  mcdsa <edge-list> [--ablation=incremental|full-recompute] [--swap=none|21|32]
//                       [--bridge=fixed|dsu] [--alpha=<value>] [--out=<file>]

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
#include <cstdlib>

using namespace std;

using Graph = vector<vector<int>>;

// Vertex states during construction.
enum : int { WHITE = 0, GRAY = 1, BLACK = 2 };

// Score weights, Eq. (4).
static double ALPHA = 0.6;                 // weight of the centrality term
static double BETA = 0.7;                  // weight of the pendant bonus
static double NEW_COMP_PENALTY = 3.0;      // penalty for a vertex with no selected neighbor
static double LAMBDA_BASE = 0.5;           // lambda = LAMBDA_BASE * ln(1 + max(1, 2m/n))
static double lambda_eff = 0.5;

// Candidate threshold on the number of uncovered neighbors.
static int MIN_WHITE_START = 2;

// Connection stage.
static int BRIDGE_MAX_ADD = 4000;
static int BRIDGE_MAX_ROUNDS = 10;
// 0 = component labels fixed within a round (default); 1 = a candidate is added
// only if it still joins distinct components, which are then merged.
static int BRIDGE_MODE = 0;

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

// Optional stage sizes for controlled constructor/pruning comparisons.
struct PipelineTrace {
    int dominating_size = 0;
    int bridge_size = 0;
    int connected_size = 0;
    int connector_pruned_size = 0;
    vector<int> connected_vertices; // one-based local IDs, before any pruning
    double domination_seconds = 0.0;
    double connection_seconds = 0.0;
    double connected_seconds = 0.0;
    double connector_pruning_seconds = 0.0;
    double general_pruning_seconds = 0.0;
    int pruned_size = 0;            // after general pruning, before exchanges
    double exchange_seconds = 0.0;  // exchange phase plus the final pruning pass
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
// First-order Malatya centrality
//   a(v)  : number of white neighbors of v
//   M1(v) = a(v) * sum_{u in N(v)} 1/d(u)
// The neighbor sum depends only on the fixed degrees. It is accumulated once,
// as sum_u d(v)/d(u) in adjacency order, and M1 is evaluated as
// (sum * a(v)) / d(v), the same floating-point expression as a full scan.
// ---------------------------------------------------------------------------
static inline int white_degree(const Graph& A, const vector<int>& colors, int i) {
    int s = 0;
    for (int j : A[i]) if (colors[j] == WHITE) s++;
    return s;
}

static vector<double> NB_SUM;

static inline double malatya_m1(const vector<int>& D, const vector<int>& WD, int i) {
    int di = D[i];
    if (di == 0) return 0.0;
    return (NB_SUM[i] * (double)WD[i]) / (double)di;
}

void compute_all_centralities(const Graph& A, const vector<int>& D, const vector<int>& colors,
                              vector<int>& WD, vector<double>& M1) {
    int n = (int)A.size();
    if ((int)NB_SUM.size() != n) {
        NB_SUM.assign(n, 0.0);
        for (int i = 0; i < n; i++) {
            if (D[i] == 0) continue;
            double s = 0.0;
            for (int j : A[i]) if (D[j] != 0) s += (double)D[i] / (double)D[j];
            NB_SUM[i] = s;
        }
    }
    WD.assign(n, 0);
    M1.assign(n, 0.0);
    for (int i = 0; i < n; i++) WD[i] = white_degree(A, colors, i);
    for (int i = 0; i < n; i++) M1[i] = malatya_m1(D, WD, i);
}

// Local maintenance after the vertices in `changed` turned from white to
// non-white: a(v) and M1 change exactly on N(changed). Returns N(changed).
const vector<int>& update_centralities(const Graph& A, const vector<int>& D, const vector<int>& colors,
                                       vector<int>& WD, vector<double>& M1, const vector<int>& changed) {
    static vector<int> ring1, mark;
    static int stamp = 0;
    int n = (int)A.size();
    if ((int)mark.size() != n) { mark.assign(n, 0); stamp = 0; }
    ++stamp;
    ring1.clear();
    if (RECOMPUTE_ALL_CENTRALITIES) {
        compute_all_centralities(A, D, colors, WD, M1);
        return ring1;   // the caller rebuilds the whole heap
    }
    for (int u : changed)
        for (int v : A[u]) {
            WD[v] -= 1;
            if (mark[v] != stamp) { mark[v] = stamp; ring1.push_back(v); }
        }
    for (int i : ring1) M1[i] = malatya_m1(D, WD, i);
    return ring1;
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
//   s(v) = alpha*M1(v)*(1 + lambda*a(v)) + beta*p(v) + gamma*a(v) + delta*b(v)
//          - NEW_COMP_PENALTY * [b(v) = 0]
// b(v) is the number of selected neighbors of v.
// ---------------------------------------------------------------------------
struct ScoreContext {
    const vector<double>& M;
    const vector<int>& WD;
    const vector<int>& PB;
    const vector<int>& black_nb;
    double gamma;
    double delta;
    double centrality_alpha = ALPHA;
};

static inline double score(const ScoreContext& c, int i) {
    double s = c.centrality_alpha * (c.M[i] * (1.0 + lambda_eff * (double)c.WD[i]))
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

// Order by score, then vertex index; the version only distinguishes duplicates.
using MaxHeap = priority_queue<tuple<double, int, uint64_t>>;

// Lazy max-heap of candidate scores; stale entries are discarded on extraction.
struct CandidateHeap {
    MaxHeap heap;
    vector<uint64_t> version;

    void build(const ScoreContext& c, const vector<int>& colors, int min_white) {
        int n = (int)colors.size();
        heap = MaxHeap();
        version.assign(n, 0);
        for (int i = 0; i < n; i++) push_if_eligible(c, colors, i, min_white);
    }

    void push_if_eligible(const ScoreContext& c, const vector<int>& colors, int i, int min_white) {
        if (colors[i] == BLACK || c.WD[i] < min_white) return;
        double s = score(c, i);
        heap.push({s, i, ++version[i]});
    }

    int pop_best(const vector<int>& colors, const vector<int>& WD, int min_white) {
        while (!heap.empty()) {
            auto [s, i, revision] = heap.top();
            heap.pop();
            if (colors[i] == BLACK || WD[i] < min_white) continue;
            if (revision != version[i]) continue;
            return i;
        }
        return -1;
    }
};

// Seed vertex: largest M1, ties broken by pendant bonus, then by a seeded random key.
int select_seed(const vector<double>& M, const vector<int>& colors, const vector<int>& PB,
                mt19937_64& rng) {
    uniform_real_distribution<double> uni(0.0, 1.0);
    int best = -1;
    double b1 = -1e300, b2 = -1e300, b3 = -1e300;
    for (int i = 0; i < (int)colors.size(); i++) {
        if (colors[i] == BLACK) continue;
        double k1 = M[i], k2 = (double)PB[i], k3 = uni(rng);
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
        int ncomp = count_black_components(A, colors);  // labels unchanged: no vertex added yet
        vector<int> cp(ncomp);
        iota(cp.begin(), cp.end(), 0);
        auto froot = [&](int x) { while (cp[x] != x) { cp[x] = cp[cp[x]]; x = cp[x]; } return x; };
        auto distinct_roots = [&](int w, int cap, int* out) {
            int h = 0;
            for (int nb : A[w]) {
                int c = comp[nb];
                if (c == -1) continue;
                int r = froot(c);
                bool seen = false;
                for (int t = 0; t < h; t++) if (out[t] == r) { seen = true; break; }
                if (!seen) { out[h++] = r; if (h >= cap) break; }
            }
            return h;
        };
        auto add_from = [&](vector<tuple<int, int, int>>& cand, int min_hits) {
            sort(cand.begin(), cand.end());
            for (auto& t : cand) {
                if (added >= max_add) break;
                int w = get<2>(t);
                if (colors[w] == BLACK) continue;
                if (BRIDGE_MODE == 0) {
                    if (distinct_components(w, min_hits) < min_hits) continue;
                } else {
                    int roots[64];
                    int h = distinct_roots(w, 64, roots);
                    if (h < min_hits) continue;
                    for (int t2 = 1; t2 < h; t2++) cp[froot(roots[t2])] = froot(roots[0]);
                }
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
// Searches start from every selected neighbor of v and advance in round-robin
// order. Two searches that meet are merged. The test fails as soon as all
// searches of one merged class are exhausted, so a negative answer costs about
// the size of the smallest separated side instead of the whole selected set.
static long long LAST_CUT_BOUND = 0;   // set when neighbors_connected_exact returns false
static long long EXACT_SCANS = 0;      // adjacency entries scanned by neighbors_connected_exact
bool neighbors_connected_exact(const Graph& A, const vector<char>& in_set, int v) {
    static vector<int> label, stamp_of;
    static int stamp = 1;
    int n = (int)in_set.size();
    if ((int)label.size() != n) { label.assign(n, 0); stamp_of.assign(n, 0); stamp = 1; }
    if (stamp == numeric_limits<int>::max()) { fill(stamp_of.begin(), stamp_of.end(), 0); stamp = 1; }

    static vector<int> nb;
    nb.clear();
    for (int u : A[v]) if (in_set[u]) nb.push_back(u);
    if (nb.size() <= 1) return true;
    if (nb.size() == 2 && binary_search(A[nb[0]].begin(), A[nb[0]].end(), nb[1])) return true;

    int cur = stamp++;
    int k = (int)nb.size();
    static vector<vector<int>> queues;
    static vector<size_t> head;
    static vector<int> parent_cls, open_in_cls;
    if ((int)queues.size() < k) { queues.resize(k); }
    head.assign(k, 0); parent_cls.resize(k); open_in_cls.assign(k, 1);
    for (int i = 0; i < k; i++) {
        parent_cls[i] = i;
        queues[i].clear();
        queues[i].push_back(nb[i]);
        stamp_of[nb[i]] = cur; label[nb[i]] = i;
    }
    auto find = [&](int x) { while (parent_cls[x] != x) { parent_cls[x] = parent_cls[parent_cls[x]]; x = parent_cls[x]; } return x; };
    int classes = k;
    vector<char> active(k, 1);
    int active_count = k;
    while (active_count > 0) {
        for (int i = 0; i < k; i++) {
            if (!active[i]) continue;
            if (head[i] >= queues[i].size()) {
                active[i] = 0; active_count--;
                int r = find(i);
                if (--open_in_cls[r] == 0) {               // a whole class is exhausted
                    // Every component of G[S - v] holds all vertices labelled by its
                    // class, so the smallest labelled class bounds every component.
                    vector<long long> labelled(k, 0);
                    for (int j = 0; j < k; j++) labelled[find(j)] += (long long)queues[j].size();
                    long long b = numeric_limits<long long>::max();
                    for (int j = 0; j < k; j++) if (find(j) == j) b = min(b, labelled[j]);
                    LAST_CUT_BOUND = b;
                    return false;
                }
                continue;
            }
            int x = queues[i][head[i]++];
            EXACT_SCANS += (long long)A[x].size();
            for (int y : A[x]) {
                if (y == v || !in_set[y]) continue;
                if (stamp_of[y] != cur) {
                    stamp_of[y] = cur; label[y] = i; queues[i].push_back(y);
                } else {
                    int a = find(i), b = find(label[y]);
                    if (a != b) {
                        parent_cls[b] = a;
                        open_in_cls[a] += open_in_cls[b];
                        if (--classes == 1) return true;
                    }
                }
            }
        }
    }
    return classes == 1;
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


// ---------------------------------------------------------------------------
// Exact cut-vertex cache for deletion-only pruning. If v is a cut vertex of
// G[S] and every component of G[S - v] has at least b vertices, v stays a cut
// vertex until b further vertices have been deleted: deletions never merge
// components, and a component disappears only when all of its vertices are
// gone. Rejections from the cache therefore equal those of the exact test.
// ---------------------------------------------------------------------------
struct CutCache {
    vector<long long> valid_until;   // v is a cut vertex while deletions < valid_until[v]
    long long deletions = 0;
    void reset(int n) { valid_until.assign(n, 0); deletions = 0; }
    bool known_cut(int v) const { return deletions < valid_until[v]; }
};

// Iterative Tarjan on G[S]; records, for every cut vertex, the size of the
// smallest component of G[S - v].
void mark_cut_vertices(const Graph& A, const vector<char>& in_set, CutCache& cache) {
    int n = (int)A.size();
    vector<int> disc(n, 0), low(n, 0), parent(n, -1), sz(n, 0);
    vector<size_t> it(n, 0);
    vector<long long> separated(n, 0), smallest(n, numeric_limits<long long>::max());
    int timer = 0, total = 0;
    for (int v = 0; v < n; v++) if (in_set[v]) total++;
    for (int root = 0; root < n; root++) {
        if (!in_set[root] || disc[root]) continue;
        vector<int> st{root};
        disc[root] = low[root] = ++timer; sz[root] = 1;
        while (!st.empty()) {
            int v = st.back();
            if (it[v] < A[v].size()) {
                int u = A[v][it[v]++];
                if (!in_set[u]) continue;
                if (!disc[u]) {
                    parent[u] = v; disc[u] = low[u] = ++timer; sz[u] = 1; st.push_back(u);
                } else if (u != parent[v]) {
                    low[v] = min(low[v], disc[u]);
                }
            } else {
                st.pop_back();
                int p = parent[v];
                if (p >= 0) {
                    low[p] = min(low[p], low[v]);
                    sz[p] += sz[v];
                    if (low[v] >= disc[p]) {            // child subtree v is cut off by p
                        separated[p] += sz[v];
                        smallest[p] = min(smallest[p], (long long)sz[v]);
                    }
                }
            }
        }
    }
    for (int v = 0; v < n; v++) {
        if (!in_set[v] || smallest[v] == numeric_limits<long long>::max()) continue;
        long long rest = total - 1 - separated[v];       // component containing the parent
        bool is_root = parent[v] < 0;
        if (is_root) {
            // the root is a cut vertex iff at least two child subtrees are cut off
            int children = 0;
            for (int u : A[v]) if (in_set[u] && parent[u] == v && low[u] >= disc[v]) children++;
            if (children < 2) continue;
        }
        long long b = smallest[v];
        if (!is_root && rest > 0) b = min(b, rest);
        cache.valid_until[v] = cache.deletions + b;
    }
}

static inline bool removal_keeps_connectivity_cached(const Graph& A, const vector<char>& in_set, int v,
                                                     double t_start, CutCache& cache) {
    if (cache.known_cut(v)) return false;
    bool ok = removal_keeps_connectivity(A, in_set, v, t_start);
    if (!ok && LAST_CUT_BOUND > 0 &&
        !(LOCAL_CHECK_SWITCH_SECONDS > 0.0 && now_seconds() - t_start >= LOCAL_CHECK_SWITCH_SECONDS))
        cache.valid_until[v] = cache.deletions + LAST_CUT_BOUND;
    LAST_CUT_BOUND = 0;
    return ok;
}

// Removes redundant connectors added by the BFS stage, in insertion order.
vector<int> prune_connectors(const Graph& A, const vector<int>& colors, const vector<int>& added) {
    if (added.empty()) return colors;
    int n = (int)A.size();
    vector<char> cand(n, 0);
    for (int v : added) cand[v] = 1;
    PruneState s = build_prune_state(A, colors);
    double t0 = now_seconds();
    CutCache cache;
    cache.reset(n);
    mark_cut_vertices(A, s.in_set, cache);

    deque<int> q;
    for (int v : added) if (s.in_set[v]) q.push_back(v);
    int removed = 0;
    while (!q.empty()) {
        int v = q.front(); q.pop_front();
        if (!s.in_set[v] || !cand[v]) continue;
        if (!removal_keeps_domination(A, s, v)) continue;
        if (!removal_keeps_connectivity_cached(A, s.in_set, v, t0, cache)) continue;
        remove_from_set(A, s, v);
        cache.deletions++;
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
    CutCache cache;
    cache.reset(n);
    for (int round = 0; round < MAX_PRUNE_ROUNDS; round++) {
        int removed = 0;
        mark_cut_vertices(A, s.in_set, cache);
        deque<pair<int, int>> q;
        for (int v = 0; v < n; v++)
            if (s.in_set[v] && s.set_deg[v] >= 1) q.push_back({v, band(s.set_deg[v])});

        while (!q.empty()) {
            auto [v, b] = q.front(); q.pop_front();
            if (!s.in_set[v] || band(s.set_deg[v]) != b || s.set_deg[v] == 0) continue;
            if (!removal_keeps_domination(A, s, v)) continue;
            if (!removal_keeps_connectivity_cached(A, s.in_set, v, t0, cache)) continue;
            remove_from_set(A, s, v);
            cache.deletions++;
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
// Exchange phase after pruning.
// (2,1): a vertex w outside the set and adjacent to it is inserted if at least
// two set vertices then become deletable under the exact rule; otherwise the
// trial is undone. Candidate pairs (w, x) are found from the private vertices
// of x (vertices dominated only by x): w must dominate all of them. Counting
// over closed neighborhoods finds these w; every private vertex belongs to one
// x, so one candidate scan costs O(n + m).
// (3,2), optional: a neutral exchange (insert w, delete x) is kept only if it
// enables a (2,1) exchange among set vertices within distance two of w or x.
// Each accepted step reduces the set and keeps a CDS (Lemma 4 rule), so the
// phase terminates.
// ---------------------------------------------------------------------------
static int SWAP_ROUNDS = 20;                                // 0 disables the exchange phase
static int SWAP_MAX_PRIVATE = numeric_limits<int>::max();   // largest private set used for candidates
static bool SWAP_32 = false;                                // (3,2) exchanges after (2,1) converges
static int SWAP32_PER_X = 4;                                // neutral exchanges tried per deleted vertex

static inline void add_to_set(const Graph& A, PruneState& s, int w) {
    s.in_set[w] = 1;
    s.dom_count[w] += 1;
    s.set_deg[w] = 0;
    for (int u : A[w]) {
        s.dom_count[u] += 1;
        if (s.in_set[u]) { s.set_deg[u] += 1; s.set_deg[w] += 1; }
    }
}


// ---------------------------------------------------------------------------
// Connectivity snapshot for the exchange phase. Built by an iterative DFS of
// G[S]; for x in S and w outside S with G[S] connected, G[S + w - x] is
// connected iff w is adjacent to every component of G[S - x]. Those components
// are the child subtrees c of x with low[c] >= disc[x], plus the rest of the
// tree when x is not the root. The answer is exact while S is unchanged.
// ---------------------------------------------------------------------------
struct ConnectivitySnapshot {
    vector<int> disc, fin, low, child_start, child_list, mark;
    int root = -1, stamp = 0;
    bool valid = false;
    long long cost = 0;        // adjacency entries scanned by the last build

    void build(const Graph& A, const vector<char>& in_set) {
        int n = (int)A.size();
        disc.assign(n, 0); fin.assign(n, 0); low.assign(n, 0);
        if ((int)mark.size() != n) { mark.assign(n, 0); stamp = 0; }
        vector<int> parent(n, -1), order, size(n, 1);
        vector<size_t> it(n, 0);
        valid = false; cost = 0; root = -1;
        int total = 0;
        for (int v = 0; v < n; v++) if (in_set[v]) { total++; if (root < 0) root = v; }
        if (root < 0) return;
        int timer = 0;
        vector<int> st{root};
        disc[root] = low[root] = ++timer; order.push_back(root);
        while (!st.empty()) {
            int v = st.back();
            if (it[v] < A[v].size()) {
                int u = A[v][it[v]++];
                cost++;
                if (!in_set[u]) continue;
                if (!disc[u]) {
                    parent[u] = v; disc[u] = low[u] = ++timer; order.push_back(u); st.push_back(u);
                } else if (u != parent[v]) {
                    low[v] = min(low[v], disc[u]);
                }
            } else {
                st.pop_back();
                int p = parent[v];
                if (p >= 0) { low[p] = min(low[p], low[v]); size[p] += size[v]; }
            }
        }
        if (timer != total) {                    // S disconnected: no snapshot this round
            cost = numeric_limits<long long>::max() / 4;
            return;
        }
        for (int v : order) fin[v] = disc[v] + size[v] - 1;
        child_start.assign(n + 1, 0);
        for (int v : order) if (parent[v] >= 0) child_start[parent[v] + 1]++;
        for (int v = 0; v < n; v++) child_start[v + 1] += child_start[v];
        child_list.assign(child_start[n], 0);
        vector<int> fill_pos(child_start.begin(), child_start.end() - 1);
        for (int v : order) if (parent[v] >= 0) child_list[fill_pos[parent[v]]++] = v;   // increasing disc
        valid = true;
    }

    // Exact: is G[S + w - x] connected? Requires a valid snapshot of the current S.
    bool removable_with(const Graph& A, const vector<char>& in_set, int x, int w) {
        int dx = disc[x];
        int cb = child_start[x], ce = child_start[x + 1];
        int separated = 0;
        for (int i = cb; i < ce; i++) if (low[child_list[i]] >= dx) separated++;
        int components = separated + (x != root ? 1 : 0);
        if (components == 0) return true;        // S = {x}: the result is {w}
        if (++stamp == numeric_limits<int>::max()) { fill(mark.begin(), mark.end(), 0); stamp = 1; }
        int hits = 0;
        bool parent_hit = false;
        for (int y : A[w]) {
            if (y == x || !in_set[y]) continue;
            int dy = disc[y];
            int comp = -1;                       // -1: component containing the parent of x
            if (dy > dx && dy <= fin[x]) {
                int lo = cb, hi = ce - 1;        // last child with disc <= dy
                while (lo < hi) {
                    int mid = (lo + hi + 1) / 2;
                    if (disc[child_list[mid]] <= dy) lo = mid; else hi = mid - 1;
                }
                int c = child_list[lo];
                if (low[c] >= dx) comp = c;
            }
            if (comp < 0) { if (!parent_hit) { parent_hit = true; hits++; } }
            else if (mark[comp] != stamp) { mark[comp] = stamp; hits++; }
            if (hits == components) return true;
        }
        return false;
    }
};

vector<int> swap_improve(const Graph& A, const vector<int>& colors) {
    int n = (int)A.size();
    PruneState s = build_prune_state(A, colors);
    double t0 = now_seconds();
    vector<pair<int, int>> pairs;
    vector<int> removed, priv;
    vector<int> cnt(n, 0), cst(n, 0);
    int cstamp = 0;
    vector<pair<int, int>> local;
    vector<int> region, rmark(n, 0);
    int rstamp = 0;
    // The snapshot answers connectivity tests while S is unchanged since it was
    // built (epoch). After a change, exact searches are used until their cost
    // exceeds that of a rebuild, which bounds the total at about twice the cheaper
    // strategy. Both answers are exact, so the decisions do not depend on it.
    ConnectivitySnapshot snapshot;
    long long epoch = 0, snapshot_epoch = -1, stale_scans = 0;
    auto exact_mode = [&]() {
        return !(LOCAL_CHECK_SWITCH_SECONDS > 0.0 && now_seconds() - t0 >= LOCAL_CHECK_SWITCH_SECONDS);
    };
    auto rebuild = [&]() { snapshot.build(A, s.in_set); snapshot_epoch = epoch; stale_scans = 0; };
    // Appends (w, x) for every w outside the set that dominates all private
    // vertices of x, i.e. after inserting w, x is no longer needed for domination.
    auto gen = [&](int x, vector<pair<int, int>>& out) {
        priv.clear();
        if (s.dom_count[x] == 1) priv.push_back(x);
        for (int u : A[x]) if (s.dom_count[u] == 1) priv.push_back(u);
        if (priv.empty() || (int)priv.size() > SWAP_MAX_PRIVATE) return;
        int p0 = priv[0];
        for (int p : priv) if (A[p].size() < A[p0].size()) p0 = p;
        ++cstamp;
        auto bump = [&](int w) { if (cst[w] != cstamp) { cst[w] = cstamp; cnt[w] = 0; } cnt[w]++; };
        for (int p : priv) { bump(p); for (int w : A[p]) bump(w); }
        int need = (int)priv.size();
        auto consider = [&](int w) {
            if (w == x || s.in_set[w] || cst[w] != cstamp || cnt[w] != need) return;
            out.emplace_back(w, x);
        };
        consider(p0);
        for (int w : A[p0]) consider(w);
    };
    auto touches_set = [&](int w) { for (int u : A[w]) if (s.in_set[u]) return true; return false; };
    // Tries the (2,1) groups in `ps` (sorted by w); returns the net gain of the first success.
    auto try_groups = [&](vector<pair<int, int>>& ps, bool first_only) {
        sort(ps.begin(), ps.end());
        ps.erase(unique(ps.begin(), ps.end()), ps.end());
        vector<tuple<int, int, size_t, size_t>> cand;
        for (size_t i = 0; i < ps.size();) {
            size_t j = i;
            while (j < ps.size() && ps[j].first == ps[i].first) j++;
            if (j - i >= 2) cand.emplace_back(-(int)(j - i), ps[i].first, i, j);
            i = j;
        }
        sort(cand.begin(), cand.end());
        int gain = 0;
        for (auto& c : cand) {
            int w = get<1>(c);
            if (s.in_set[w] || !touches_set(w)) continue;
            bool exact = exact_mode();
            bool fresh = exact && snapshot.valid && snapshot_epoch == epoch;
            if (exact && !fresh && stale_scans >= snapshot.cost) { rebuild(); fresh = snapshot.valid; }
            add_to_set(A, s, w);
            removed.clear();
            for (size_t k = get<2>(c); k < get<3>(c); k++) {
                int x = ps[k].second;
                if (!s.in_set[x]) continue;
                if (!removal_keeps_domination(A, s, x)) continue;
                bool ok;
                if (fresh && removed.empty()) {
                    ok = snapshot.removable_with(A, s.in_set, x, w);
                } else {
                    long long before = EXACT_SCANS;
                    ok = removal_keeps_connectivity(A, s.in_set, x, t0);
                    stale_scans += EXACT_SCANS - before;
                }
                if (!ok) continue;
                remove_from_set(A, s, x);
                removed.push_back(x);
            }
            if (removed.size() >= 2) {
                gain += (int)removed.size() - 1;
                epoch++;
                if (first_only) return gain;
            } else {
                for (int x : removed) add_to_set(A, s, x);
                remove_from_set(A, s, w);
            }
        }
        return gain;
    };
    for (int round = 0; round < SWAP_ROUNDS; round++) {
        if (exact_mode()) rebuild();
        pairs.clear();
        for (int x = 0; x < n; x++) if (s.in_set[x]) gen(x, pairs);
        vector<pair<int, int>> all_pairs = pairs;
        int improved = try_groups(pairs, false);
        if (improved == 0 && SWAP_32) {
            // (3,2): a neutral 1-for-1 exchange (insert w, delete x) is kept only
            // if it enables a (2,1) move near the exchanged vertices.
            sort(all_pairs.begin(), all_pairs.end(), [](const pair<int,int>& p, const pair<int,int>& q) {
                return p.second != q.second ? p.second < q.second : p.first < q.first; });
            int last_x = -1, tried_for_x = 0;
            for (auto& pr : all_pairs) {
                int w = pr.first, x = pr.second;
                if (x != last_x) { last_x = x; tried_for_x = 0; }
                if (tried_for_x >= SWAP32_PER_X) continue;
                if (s.in_set[w] || !s.in_set[x] || !touches_set(w)) continue;
                tried_for_x++;
                add_to_set(A, s, w);
                if (!removal_keeps_domination(A, s, x) || !removal_keeps_connectivity(A, s.in_set, x, t0)) {
                    remove_from_set(A, s, w);
                    continue;
                }
                remove_from_set(A, s, x);
                epoch++;                         // S changed by the neutral exchange
                ++rstamp;
                region.clear();
                auto collect = [&](int c) {
                    auto visit = [&](int y) {
                        if (s.in_set[y] && rmark[y] != rstamp) { rmark[y] = rstamp; region.push_back(y); }
                        for (int z : A[y]) if (s.in_set[z] && rmark[z] != rstamp) { rmark[z] = rstamp; region.push_back(z); }
                    };
                    visit(c);
                    for (int y : A[c]) visit(y);
                };
                collect(w); collect(x);
                local.clear();
                for (int y : region) if (s.in_set[y]) gen(y, local);
                int g = try_groups(local, true);
                if (g > 0) {
                    improved += g;
                } else {
                    add_to_set(A, s, x);
                    remove_from_set(A, s, w);
                    epoch++;
                }
            }
        }
        if (improved == 0) break;
    }
    vector<int> out = colors;
    for (int v = 0; v < n; v++) out[v] = s.in_set[v] ? BLACK : (colors[v] == BLACK ? GRAY : colors[v]);
    return out;
}

// Exchange phase followed by one more general pruning pass. Used by MCDSA and,
// for controlled comparisons, by the external constructors.
vector<int> improve_by_exchanges(const Graph& A, const vector<int>& colors) {
    vector<int> out = swap_improve(A, colors);
    out = prune_set(A, out);
    cout << "  exchanges: " << count_black(colors) - count_black(out) << " vertices saved\n";
    return out;
}

// ---------------------------------------------------------------------------
// MCDSA on a connected graph. Returns the CDS as one-based vertex identifiers.
// ---------------------------------------------------------------------------
vector<int> mcdsa(const Graph& A, uint64_t seed, ConstructionTrace* trace,
                  PipelineTrace* pipeline = nullptr, bool apply_pruning = true) {
    double pipeline_started = pipeline ? now_seconds() : 0.0;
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
    vector<double> M1;
    NB_SUM.clear();
    compute_all_centralities(A, D, colors, WD, M1);

    // Stage 1: dominating set.
    mt19937_64 rng(seed);
    int covered = 0;
    int s0 = select_seed(M1, colors, PB, rng);
    if (s0 >= 0) {
        if (trace) trace->selection_order.push_back(s0 + 1);
        auto newly = select_vertex(s0, A, colors, black_nb);
        covered += (int)newly.size();
        update_centralities(A, D, colors, WD, M1, newly);
    }

    int min_white = max(1, MIN_WHITE_START);
    auto w = phase_weights(covered, n);
    ScoreContext ctx{M1, WD, PB, black_nb, w.first, w.second, ALPHA};
    CandidateHeap heap;
    heap.build(ctx, colors, min_white);

    vector<int> refresh_mark(n, 0); int refresh_stamp = 0;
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
        bool phase_changed = w.first != ctx.gamma || w.second != ctx.delta;
        ctx.gamma = w.first;
        ctx.delta = w.second;

        const vector<int>& affected = update_centralities(A, D, colors, WD, M1, newly);
        if (phase_changed || RECOMPUTE_ALL_CENTRALITIES) {
            heap.build(ctx, colors, min_white);
            continue;
        }
        // Scores change only where a(v) or M1 changed (N(newly)), where the
        // color changed (newly) and where b(v) changed (N(u)).
        ++refresh_stamp;
        auto refresh = [&](const vector<int>& vs) {
            for (int x : vs) if (refresh_mark[x] != refresh_stamp) { refresh_mark[x] = refresh_stamp; heap.push_if_eligible(ctx, colors, x, min_white); }
        };
        refresh(newly);
        refresh(affected);
        refresh(A[u]);
    }
    if (trace) trace->construction_seconds = now_seconds() - t0;
    if (pipeline) {
        pipeline->dominating_size = count_black(colors);
        pipeline->domination_seconds = now_seconds() - pipeline_started;
    }

    cout << "dominating set: size=" << count_black(colors)
         << ", components=" << count_black_components(A, colors) << "\n";

    // Stage 2: connection.
    if (BRIDGE_MAX_ADD > 0 && BRIDGE_MAX_ROUNDS > 0)
        colors = connect_by_bridges(A, colors, BRIDGE_MAX_ADD, BRIDGE_MAX_ROUNDS);
    if (pipeline) pipeline->bridge_size = count_black(colors);
    cout << "after bridges: size=" << count_black(colors)
         << ", components=" << count_black_components(A, colors) << "\n";

    vector<char> before(n, 0);
    for (int i = 0; i < n; i++) if (colors[i] == BLACK) before[i] = 1;
    colors = connect_by_multisource_bfs(A, colors);
    vector<int> added;
    for (int i = 0; i < n; i++) if (colors[i] == BLACK && !before[i]) added.push_back(i);
    cout << "after BFS connection: size=" << count_black(colors) << " (" << added.size() << " connectors)\n";
    if (pipeline) {
        pipeline->connected_size = count_black(colors);
        pipeline->connected_vertices.clear();
        for (int v = 0; v < n; ++v)
            if (colors[v] == BLACK) pipeline->connected_vertices.push_back(v + 1);
        pipeline->connected_seconds = now_seconds() - pipeline_started;
        pipeline->connection_seconds = pipeline->connected_seconds - pipeline->domination_seconds;
    }

    // Stage 3: pruning.
    if (apply_pruning) {
        double prune_started = pipeline ? now_seconds() : 0.0;
        colors = prune_connectors(A, colors, added);
        if (pipeline) {
            pipeline->connector_pruning_seconds = now_seconds() - prune_started;
            pipeline->connector_pruned_size = count_black(colors);
            prune_started = now_seconds();
        }
        colors = prune_set(A, colors);
        if (pipeline) {
            pipeline->general_pruning_seconds = now_seconds() - prune_started;
            pipeline->pruned_size = count_black(colors);
        }
        if (SWAP_ROUNDS > 0) {
            double exchange_started = now_seconds();
            colors = improve_by_exchanges(A, colors);
            if (pipeline) pipeline->exchange_seconds = now_seconds() - exchange_started;
        }
    } else if (pipeline) {
        pipeline->connector_pruned_size = count_black(colors);
    }

    vector<int> cds;
    for (int i = 0; i < n; i++) if (colors[i] == BLACK) cds.push_back(i + 1);
    cout << "CDS size=" << cds.size() << ", time=" << fixed << setprecision(6)
         << (now_seconds() - t0) << " s\n";
    return cds;
}

struct PreparedGraph {
    Graph graph;
    vector<int> original_ids; // one-based input identifiers, indexed locally
};

// Shared preprocessing, including the original component and relabelling rules.
PreparedGraph prepare_graph(const Graph& A) {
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

    for (int& id : map_back) ++id;
    return {std::move(B), std::move(map_back)};
}

// Reads the graph and solves the same processed component used by comparisons.
vector<int> solve_file(const string& path, uint64_t seed, ConstructionTrace* trace) {
    Graph A = read_edge_list(path);
    if (A.empty()) { cerr << "cannot read graph: " << path << "\n"; return {}; }
    auto prepared = prepare_graph(A);
    if (prepared.graph.empty()) return {};
    vector<int> local = mcdsa(prepared.graph, seed, trace, nullptr, true);
    vector<int> cds;
    for (int x : local) cds.push_back(prepared.original_ids[x - 1]);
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

#ifndef MCDSA_LIBRARY
int main(int argc, char** argv) {
    ios::sync_with_stdio(false);
    const char* usage = " <edge-list> [--ablation=incremental|full-recompute] [--swap=none|21|32]"
                        " [--bridge=fixed|dsu] [--alpha=<value>] [--out=<file>]\n";
    if (argc < 2) { cerr << "usage: " << argv[0] << usage; return 1; }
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
            else if (mode != "incremental") { cerr << "unknown ablation mode: " << mode << "\n"; return 2; }
            trace_ptr = &trace;
            // Controlled runs use the exact connectivity test throughout.
            LOCAL_CHECK_SWITCH_SECONDS = 0.0;
        } else if (arg.rfind("--swap=", 0) == 0) {
            string mode = arg.substr(7);
            if (mode == "none") SWAP_ROUNDS = 0;
            else if (mode == "21") SWAP_32 = false;
            else if (mode == "32") SWAP_32 = true;
            else { cerr << "unknown swap mode: " << mode << "\n"; return 2; }
        } else if (arg.rfind("--bridge=", 0) == 0) {
            string mode = arg.substr(9);
            if (mode == "fixed") BRIDGE_MODE = 0;
            else if (mode == "dsu") BRIDGE_MODE = 1;
            else { cerr << "unknown bridge mode: " << mode << "\n"; return 2; }
        } else if (arg.rfind("--alpha=", 0) == 0) {
            ALPHA = atof(arg.substr(8).c_str());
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
#endif
