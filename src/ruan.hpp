// ruan.hpp -- one-step greedy CDS approximation of
//   L. Ruan, H. Du, X. Jia, W. Wu, Y. Li, K.-I. Ko, "A greedy approximation for
//   minimum connected dominating sets", Theor. Comput. Sci. 329 (2004) 325-330,
//   doi:10.1016/j.tcs.2004.08.013.
// Include after src/mcdsa.cpp (uses Graph, WHITE/GRAY/BLACK).
//
// Potential (paper, Sect. 2 "Greedy Algorithm A"):
//   p(C) = number of connected components of G[C]          (p(empty) = 0)
//   q(C) = number of connected components of the spanning subgraph (V, D(C)),
//          D(C) = set of edges with at least one endpoint in C (q(empty) = n)
//   f(C) = p(C) + q(C);  C <- empty;  while f(C) > 2: add x in V\C maximising
//   -Delta_x f(C) = f(C) - f(C u {x}).
// The paper fixes neither tie-breaking nor an initial vertex: ties go to the
// SMALLER vertex index; the initial vertex is simply the first greedy choice
// (gain deg(v)-1, i.e. a max-degree vertex of smallest index).
//
// Exact gain of a candidate y (y not in C):
//   Delta p = 1 - k(y),  k(y) = #distinct components of G[C] among N(y) cap C
//   Delta q = 1 - r(y),  r(y) = #distinct components of (V,D(C)) among N[y]
//   gain(y) = f(C) - f(C+y) = (k(y) - 1) + (r(y) - 1).
// (Adding y adds y to G[C], joining it to its black neighbours; it adds all
// edges y-u, u in N(y), to D(C), merging the components of N[y] into one.)
// f is not submodular (paper, abstract/Sect. 3), so gains may INCREASE; we
// therefore recompute exactly every vertex whose gain can change:
//   gain(y) depends only on the black set, the partition of G[C] and the
//   partition of (V,D(C)). After adding x it can change only for
//   y in N(x)  (new black neighbour) or for y touching >= 2 of the merged
//   components of either partition. Such a y touches at least one merged
//   component other than the largest (by volume sum(deg+1)), so it suffices to
//   enumerate N[.] of the members of all non-largest merged components
//   (small-to-large => every vertex enumerated O(log m) times).
// Termination: we stop when p(C) = 1 and q(C) = 1. This is identical to
// f(C) > 2 for every C except C = empty with n = 2 (f = 0 + 2 = 2), where the
// literal test would return the empty set; see notes (deviation).
#pragma once
#include <vector>
#include <queue>
#include <tuple>
#include <cstdint>

namespace ruan_detail {
struct ListDSU {            // union-find with member linked lists and volumes
    std::vector<int> parent, head, tail, next;
    std::vector<long long> vol;
    void init(int n) {
        parent.resize(n); head.resize(n); tail.resize(n); next.assign(n, -1); vol.assign(n, 0);
        for (int i = 0; i < n; ++i) { parent[i] = i; head[i] = tail[i] = i; }
    }
    int find(int v) {
        while (parent[v] != v) { parent[v] = parent[parent[v]]; v = parent[v]; }
        return v;
    }
    void absorb(int big, int small) {  // both roots, big != small
        parent[small] = big;
        next[tail[big]] = head[small];
        tail[big] = tail[small];
        vol[big] += vol[small];
    }
};
}

inline std::vector<int> ruan_greedy(const Graph& A) {
    using namespace ruan_detail;
    const int n = (int)A.size();
    std::vector<int> color(n, WHITE);
    if (n == 0) return color;
    if (n == 1) { color[0] = BLACK; return color; }

    ListDSU H, B;               // H: components of (V, D(C)); B: components of G[C]
    H.init(n); B.init(n);
    for (int v = 0; v < n; ++v) H.vol[v] = (long long)A[v].size() + 1;
    std::vector<char> black(n, 0);

    std::vector<int> stampB(n, -1), stampH(n, -1);
    int stampCnt = 0;
    auto compute_gain = [&](int y) -> int {
        int s = stampCnt++;
        int k = 0, r = 0;
        int ry = H.find(y);
        stampH[ry] = s; r = 1;
        for (int u : A[y]) {
            int hu = H.find(u);
            if (stampH[hu] != s) { stampH[hu] = s; ++r; }
            if (black[u]) {
                int bu = B.find(u);
                if (stampB[bu] != s) { stampB[bu] = s; ++k; }
            }
        }
        return (k - 1) + (r - 1);
    };

    // Versioned lazy max-heap; key (gain, -vertex) -> ties to smaller index.
    std::vector<int> gain(n);
    std::vector<uint32_t> ver(n, 0);
    using Entry = std::tuple<int, int, uint32_t>;
    std::priority_queue<Entry> heap;
    for (int v = 0; v < n; ++v) {
        gain[v] = (int)A[v].size() - 1;   // = compute_gain(v) for C = empty
        heap.emplace(gain[v], -v, ver[v]);
    }

    long long p = 0, q = n;
    std::vector<int> dirtyStamp(n, -1), dirty, rootsH, rootsB;
    std::vector<int> seenRoot(n, -1);
    int step = 0;
    auto mark = [&](int y) {
        if (!black[y] && dirtyStamp[y] != step) { dirtyStamp[y] = step; dirty.push_back(y); }
    };

    while (!(p == 1 && q == 1)) {
        // ---- exact argmax of the current gains --------------------------------
        int x = -1;
        while (!heap.empty()) {
            auto [g, nv, vr] = heap.top(); heap.pop();
            int v = -nv;
            if (black[v] || vr != ver[v]) continue;
            x = v; break;
        }
        if (x < 0) break;   // cannot happen for a connected graph (paper's lemma)
        ++step;
        dirty.clear();

        // ---- partition (V, D(C)): merge the components of N[x] ----------------
        rootsH.clear();
        auto addRootH = [&](int u) {
            int h = H.find(u);
            if (seenRoot[h] != 2 * step) { seenRoot[h] = 2 * step; rootsH.push_back(h); }
        };
        addRootH(x);
        for (int u : A[x]) addRootH(u);
        // ---- partition G[C]: merge x with its black neighbours ----------------
        rootsB.clear();
        for (int u : A[x]) if (black[u]) {
            int b = B.find(u);
            if (seenRoot[b] != 2 * step + 1) { seenRoot[b] = 2 * step + 1; rootsB.push_back(b); }
        }
        black[x] = 1; color[x] = BLACK;
        for (int u : A[x]) { mark(u); if (color[u] == WHITE) color[u] = GRAY; }

        // enumerate non-largest H components
        int LH = rootsH[0];
        for (int h : rootsH) if (H.vol[h] > H.vol[LH] || (H.vol[h] == H.vol[LH] && h < LH)) LH = h;
        for (int h : rootsH) if (h != LH)
            for (int s = H.head[h]; s != -1; s = H.next[s]) { mark(s); for (int y : A[s]) mark(y); }
        for (int h : rootsH) if (h != LH) H.absorb(LH, h);
        q -= (long long)rootsH.size() - 1;

        // B: x is a new singleton component of volume deg(x)+1
        B.vol[x] = (long long)A[x].size() + 1;
        int LB = x;
        for (int b : rootsB) if (B.vol[b] > B.vol[LB] || (B.vol[b] == B.vol[LB] && b < LB)) LB = b;
        // y touching >= 2 merged B components touches one that is not LB;
        // x's singleton has members {x}, whose N(x) is already marked.
        for (int b : rootsB) if (b != LB)
            for (int s = B.head[b]; s != -1; s = B.next[s]) for (int y : A[s]) mark(y);
        if (LB != x) B.absorb(LB, x);
        for (int b : rootsB) if (b != LB) B.absorb(LB, b);
        p += 1 - (long long)rootsB.size();

        // ---- exact recomputation of the affected gains ------------------------
        for (int y : dirty) {
            int g = compute_gain(y);
            if (g != gain[y]) { gain[y] = g; heap.emplace(g, -y, ++ver[y]); }
        }
        if (heap.size() > (size_t)4 * n + 1024) {   // compact stale entries
            std::priority_queue<Entry> fresh;
            for (int v = 0; v < n; ++v) if (!black[v]) fresh.emplace(gain[v], -v, ver[v]);
            heap.swap(fresh);
        }
        if (stampCnt > 2000000000) { std::fill(stampB.begin(), stampB.end(), -1); std::fill(stampH.begin(), stampH.end(), -1); stampCnt = 0; }
    }
    for (int v = 0; v < n; ++v) if (color[v] != BLACK) color[v] = GRAY;
    return color;
}
