// gk.hpp -- Guha & Khuller, "Approximation Algorithms for Connected Dominating
// Sets", Algorithmica 20 (1998) 374-387, DOI 10.1007/PL00009201.
// Page/section references below are to the openly available technical report
// version of the same paper (Univ. of Maryland CS-TR-3660 / UMIACS-TR-96-47,
// 16 pages), which was used as the source text because the Algorithmica full
// text is closed access. Section numbering: Sec. 2 = Algorithm I, Sec. 3 =
// Algorithm II.
//
// Include AFTER src/mcdsa.cpp (uses Graph, WHITE/GRAY/BLACK and <queue> etc.).
// Both functions take a connected Graph (0-based, sorted, duplicate-free
// adjacency, n >= 2) and return colors of size n: BLACK = selected, GRAY else.
// Standard C++17 only.
#pragma once
#include <algorithm>
#include <cstdint>
#include <queue>
#include <vector>

namespace gk_detail {

// ---------------------------------------------------------------------------
// Algorithm I support: per-vertex white-neighbour lists kept in a private CSR
// copy of the adjacency.  A list is compacted lazily and STABLY (sorted order
// is preserved, needed for the smaller-index tie-break), so every removed
// entry is paid for once.  dW[x] is maintained exactly by counters, so after
// compact(x) the list length equals dW[x].
// ---------------------------------------------------------------------------
struct WhiteLists {
    std::vector<size_t> off;
    std::vector<int> adj;
    std::vector<int> len;
    explicit WhiteLists(const Graph& A) {
        const int n = (int)A.size();
        off.assign(n + 1, 0);
        for (int x = 0; x < n; ++x) off[x + 1] = off[x] + A[x].size();
        adj.resize(off[n]);
        len.resize(n);
        for (int x = 0; x < n; ++x) {
            std::copy(A[x].begin(), A[x].end(), adj.begin() + off[x]);
            len[x] = (int)A[x].size();
        }
    }
    void compact(int x, const std::vector<int>& color) {
        size_t b = off[x], e = b + (size_t)len[x], w = b;
        for (size_t i = b; i < e; ++i) {
            int y = adj[i];
            if (color[y] == WHITE) adj[w++] = y;
        }
        len[x] = (int)(w - b);
    }
    const int* begin(int x) const { return adj.data() + off[x]; }
    const int* end(int x) const { return adj.data() + off[x] + len[x]; }
};

struct TreeEntry {
    long long key;   // encoded score (see guha_khuller_tree)
    int u;           // gray vertex
    int step;        // selection step at which an exact key was computed
    bool exact;
};
struct TreeEntryLess {  // max-heap: larger key first, then smaller vertex
    bool operator()(const TreeEntry& a, const TreeEntry& b) const {
        if (a.key != b.key) return a.key < b.key;
        return a.u > b.u;
    }
};

}  // namespace gk_detail

// ===========================================================================
// Algorithm I (Sec. 2, "Modified Greedy Algorithm", TR pp. 4-6; Theorem 2.1,
// ratio 2(1 + H(Delta))).
//
// Paper: grow a tree T "starting from the vertex of maximum degree" (p. 4).
// Scanning a vertex colours it black and colours its white neighbours gray.
// Modified rule (p. 5): a step scans either a single gray vertex u, or a pair
// (u gray, v white, u~v): first u, then v. The yield is the number of
// vertices coloured gray; "at each step we will either scan a single vertex,
// or a pair of vertices, whichever gives the higher yield".  The black
// (scanned) vertices form the CDS.
//
// Interpretation choices (documented, deterministic):
//  * Start: the paper's Fig. 1 discussion says "The algorithm begins by marking
//    and scanning u"; we scan the maximum-degree vertex (smallest index on ties)
//    as step 0.  Its neighbours become gray.
//  * Yield of a single u: |N_W(u)| (white neighbours).  Yield of a pair (u,v):
//    |N_W(u) cup N_W(v)| (v itself is counted because u's scan makes it gray;
//    the white neighbours of v already made gray by u are not counted twice,
//    exactly as discussed in "Implementation Issues", p. 6).
//  * Ties: "whichever gives the higher yield" is read as: a pair is preferred
//    only if its yield is STRICTLY higher; on equal yield the single scan wins.
//    Remaining ties: smaller u, then smaller v.  Global order of candidates:
//    (yield desc, single before pair, u asc, v asc).
//  * NOT implemented: the p. 6 "Remark" variant ("scan either one or two
//    vertices, whichever results in a smaller charge to each vertex", i.e.
//    charge 1/x for a single vs 2/x for a pair, so a single is taken when its
//    yield is >= half the best pair yield).  The sentence in the proof of
//    Lemma 2.2 (p. 7) "We might pick a single vertex with a smaller yield, but
//    only if its yield is at least half the yield of a pair" covers that
//    variant in the running-time argument; Theorem 2.1 and the main rule
//    (p. 5, "whichever gives the higher yield") are what is implemented here.
//
// Exactness/efficiency: each candidate's yield is a function of the current
// white set only through |N_W(u) cup N_W(v)| or |N_W(u)|, and the white set only
// shrinks, so every candidate's yield is non-increasing over time (an
// elementary fact, not a CELF-style assumption).  Hence a stored key is always
// an upper bound of the current value, and a lazy max-heap that re-evaluates
// the popped vertex and selects it only when its key is exact *for the current
// step* returns exactly the argmax of a naive full scan under the order above.
// Per gray u the heap holds the encoded key 2*yield + [single], with the best
// candidate of u being max(single, best pair).  A cheap bound
// dW(u) + max_{v in N_W(u)} dW(v) is tried before the exact evaluation.
// ===========================================================================
inline std::vector<int> guha_khuller_tree(const Graph& A) {
    using namespace gk_detail;
    const int n = (int)A.size();
    std::vector<int> color(n, WHITE), dW(n), mark(n, 0), bestV(n, -1);
    for (int x = 0; x < n; ++x) dW[x] = (int)A[x].size();
    WhiteLists WL(A);
    int stamp = 0, step = 0;
    long long white_left = n;
    std::priority_queue<TreeEntry, std::vector<TreeEntry>, TreeEntryLess> heap;
    std::vector<int> new_gray;

    auto leave_white = [&](int x) {  // x stops being white
        --white_left;
        for (int y : A[x]) --dW[y];
    };
    // Scan a gray (or, for the start vertex, white) vertex x.
    auto scan = [&](int x) {
        if (color[x] == WHITE) leave_white(x);
        color[x] = BLACK;
        for (int w : A[x])
            if (color[w] == WHITE) {
                color[w] = GRAY;
                leave_white(w);
                new_gray.push_back(w);
            }
    };
    auto bound_key = [&](int u) -> long long {
        WL.compact(u, color);
        int maxd = 0;
        for (const int* p = WL.begin(u); p != WL.end(u); ++p) maxd = std::max(maxd, dW[*p]);
        return maxd == 0 ? 2LL * dW[u] + 1 : 2LL * (dW[u] + maxd);
    };
    auto exact_key = [&](int u) -> long long {
        WL.compact(u, color);
        ++stamp;
        for (const int* p = WL.begin(u); p != WL.end(u); ++p) mark[*p] = stamp;
        int bestg = 0, bv = -1;
        for (const int* p = WL.begin(u); p != WL.end(u); ++p) {  // v ascending
            int v = *p;
            if (dW[v] <= bestg) continue;  // g(v) <= dW(v) cannot beat bestg
            WL.compact(v, color);
            int g = 0;
            for (const int* q = WL.begin(v); q != WL.end(v); ++q)
                if (mark[*q] != stamp) ++g;
            if (g > bestg) { bestg = g; bv = v; }
        }
        bestV[u] = bv;
        return bestg == 0 ? 2LL * dW[u] + 1 : 2LL * (dW[u] + bestg);
    };
    auto push_new_gray = [&]() {
        for (int w : new_gray)
            if (color[w] == GRAY && dW[w] > 0) heap.push({bound_key(w), w, -1, false});
        new_gray.clear();
    };

    int s = 0;
    for (int x = 1; x < n; ++x)
        if (A[x].size() > A[s].size()) s = x;
    scan(s);
    push_new_gray();

    while (white_left > 0) {
        ++step;
        int chosen = -1;
        while (!heap.empty()) {
            TreeEntry e = heap.top();
            heap.pop();
            int u = e.u;
            if (color[u] != GRAY || dW[u] == 0) continue;  // can never regain value
            if (e.exact && e.step == step) { chosen = u; break; }
            long long b = std::min(e.key, bound_key(u));
            if (b < e.key) { heap.push({b, u, -1, false}); continue; }
            long long ex = exact_key(u);
            heap.push({ex, u, step, true});
        }
        if (chosen < 0) break;  // unreachable for connected input
        int v = (bestV[chosen] >= 0 && dW[chosen] > 0) ? bestV[chosen] : -1;
        // exact_key stored bestV only for this step's evaluation:
        scan(chosen);
        if (v >= 0) scan(v);  // pair: v was white, is gray after scanning u
        push_new_gray();
    }
    std::vector<int> out(n, GRAY);
    for (int x = 0; x < n; ++x)
        if (color[x] == BLACK) out[x] = BLACK;
    return out;
}

// ===========================================================================
// Algorithm II (Sec. 3, TR pp. 7-9; Theorem 3.2, ratio ln(Delta) + 3; the
// Berman modification, ratio H(Delta) + 2).
//
// Phase 1 (p. 8): "A piece is defined as a white node or a black connected
// component.  At each step we pick a node to color black that gives the
// maximum (non-zero) reduction in the number of pieces."  Picking a node
// colours its white neighbours gray.  The phase ends when no node gives a
// non-zero reduction (Lemma 3.1: then no white node is left).
//   Reduction of picking a white x: dW(x) (x has no black neighbour; x itself
//   stops being a white piece but forms a new black piece).
//   Reduction of picking a gray x: dW(x) + k(x) - 1, k(x) = number of distinct
//   black components adjacent to x.
//   Candidates: all non-black nodes; ties -> smaller index.
//
// Phase 2 (p. 8): "Recursively connect pairs of black components by choosing
// a chain of two vertices, until there is one black connected component."
// Interpretation (documented): a "chain" is a path of at most two non-black
// vertices joining two different black components.  After phase 1 no single
// vertex is adjacent to two components (its reduction k-1 would be > 0), so
// the first phase-2 steps are genuine 2-chains; after a 2-chain is blackened
// a single gray vertex may become adjacent to two components, and then that
// 1-vertex chain is used (shortest chain first; it can only reduce the size
// and the 2-per-merge accounting of Theorem 3.2 still holds).  Deterministic
// choice: if some non-black vertex is adjacent to >= 2 components, take the
// smallest such vertex; otherwise take the lexicographically smallest edge
// (u,v), u<v, both non-black, adjacent to different components, and blacken
// u then v.
//
// Exact maintenance: dW by counters; k(x) recomputed exactly for every vertex
// whose k can change: neighbours of the picked vertex, and the boundary of all
// merged components except the heaviest one (any x adjacent to two merged
// components is adjacent to a non-heaviest one).  Union-by-weight (sum of
// degrees) bounds boundary iteration to O(m log n).  Gains are kept in a
// versioned lazy max-heap (stale entries skipped), so every selection equals
// the naive full-scan argmax.
// ===========================================================================
inline std::vector<int> guha_khuller_steiner(const Graph& A) {
    const int n = (int)A.size();
    std::vector<int> color(n, WHITE), dW(n), k(n, 0), gain(n), anyBlack(n, -1);
    std::vector<unsigned> ver(n, 0);
    std::vector<int> parent(n), nxt(n, -1), tail(n), seen(n, 0), dmark(n, 0);
    std::vector<long long> weight(n, 0);
    std::vector<char> needK(n, 0);
    int stamp = 0, dstamp = 0;
    long long white_left = n, comps = 0;
    for (int x = 0; x < n; ++x) { dW[x] = (int)A[x].size(); gain[x] = dW[x]; parent[x] = x; tail[x] = x; }

    struct GE { int g; int x; unsigned v; };
    struct GLess { bool operator()(const GE& a, const GE& b) const {
        if (a.g != b.g) return a.g < b.g;
        return a.x > b.x; } };
    std::priority_queue<GE, std::vector<GE>, GLess> heap;
    std::priority_queue<int, std::vector<int>, std::greater<int>> connectors;
    for (int x = 0; x < n; ++x) heap.push({gain[x], x, 0u});

    auto find = [&](int x) {
        int r = x;
        while (parent[r] != r) r = parent[r];
        while (parent[x] != r) { int p = parent[x]; parent[x] = r; x = p; }
        return r;
    };
    std::vector<int> dirty;
    auto touch = [&](int x, bool kk) {
        if (color[x] == BLACK) return;
        if (dmark[x] != dstamp) { dmark[x] = dstamp; needK[x] = 0; dirty.push_back(x); }
        if (kk) needK[x] = 1;
    };
    auto recomputeK = [&](int x) {
        ++stamp;
        int cnt = 0, ab = -1;
        for (int y : A[x])
            if (color[y] == BLACK) {
                int r = find(y);
                if (seen[r] != stamp) { seen[r] = stamp; ++cnt; if (ab < 0) ab = y; }
            }
        k[x] = cnt;
        anyBlack[x] = ab;
    };
    std::vector<int> roots;
    auto pick = [&](int y) {
        ++dstamp;
        dirty.clear();
        int prev = color[y];
        color[y] = BLACK;
        if (prev == WHITE) {
            --white_left;
            for (int z : A[y]) { --dW[z]; touch(z, false); }
        }
        for (int w : A[y])
            if (color[w] == WHITE) {
                color[w] = GRAY;
                --white_left;
                for (int z : A[w]) { --dW[z]; touch(z, false); }
                touch(w, true);
            }
        // components adjacent to y
        ++stamp;
        roots.clear();
        for (int z : A[y])
            if (z != y && color[z] == BLACK) {
                int r = find(z);
                if (seen[r] != stamp) { seen[r] = stamp; roots.push_back(r); }
            }
        parent[y] = y; nxt[y] = -1; tail[y] = y; weight[y] = (long long)A[y].size();
        comps += 1 - (long long)roots.size();
        if (!roots.empty()) {
            int L = roots[0];
            for (int r : roots)
                if (weight[r] > weight[L] || (weight[r] == weight[L] && r < L)) L = r;
            for (int r : roots) {
                if (r == L) continue;
                for (int b = r; b != -1; b = nxt[b])
                    for (int x : A[b]) touch(x, true);
            }
            // union everything (and y) into L
            for (int r : roots) {
                if (r == L) continue;
                parent[r] = L; nxt[tail[L]] = r; tail[L] = tail[r]; weight[L] += weight[r];
            }
            parent[y] = L; nxt[tail[L]] = y; tail[L] = y; weight[L] += weight[y];
        }
        for (int z : A[y]) touch(z, true);
        for (int x : dirty) {
            if (color[x] == BLACK) continue;
            if (needK[x] && color[x] == GRAY) recomputeK(x);
            int g = color[x] == WHITE ? dW[x] : dW[x] + k[x] - 1;
            if (g != gain[x]) { gain[x] = g; heap.push({g, x, ++ver[x]}); }
            if (color[x] == GRAY && k[x] >= 2) connectors.push(x);
        }
    };

    // ---- Phase 1
    while (!heap.empty()) {
        GE e = heap.top();
        if (color[e.x] == BLACK || e.v != ver[e.x]) { heap.pop(); continue; }
        if (e.g <= 0) break;  // no non-zero reduction left
        heap.pop();
        pick(e.x);
    }
    // Lemma 3.1 guarantees white_left == 0 here.

    // ---- Phase 2
    int pu = 0;
    size_t pi = 0;
    while (comps > 1) {
        bool done = false;
        while (!connectors.empty()) {
            int x = connectors.top();
            if (color[x] == BLACK || k[x] < 2) { connectors.pop(); continue; }
            connectors.pop();
            pick(x);
            done = true;
            break;
        }
        if (done) continue;
        // lexicographically smallest valid 2-chain edge (u < v).  Validity can
        // only be lost (blackening, component merges), never regained, so a
        // forward pointer is exact.
        bool found = false;
        for (; pu < n && !found; ++pu, pi = 0) {
            if (color[pu] == BLACK) continue;
            for (; pi < A[pu].size(); ++pi) {
                int v = A[pu][pi];
                if (v <= pu || color[v] == BLACK) continue;
                if (find(anyBlack[pu]) != find(anyBlack[v])) { found = true; break; }
            }
            if (found) break;
        }
        if (!found) break;  // unreachable for connected input
        int u = pu, v = A[pu][pi];
        pick(u);
        pick(v);
    }
    std::vector<int> out(n, GRAY);
    for (int x = 0; x < n; ++x)
        if (color[x] == BLACK) out[x] = BLACK;
    return out;
}
